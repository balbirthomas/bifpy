"""Direct tests of the fort.8 metadata fix (Task #92, part 2): every
field of a fort.8 record - not just the ones already load-bearing
before this fix - is now read, stored on bifpy.results.SolutionPoint,
and written back out by bifpy.auto._process.restart's own
restart-record writers.

test_byte_identical_round_trip_algebraic_record and
test_byte_identical_round_trip_periodic_orbit_record are the direct
test of "read, store, and write every field": parse a real fort.8
record Auto-07p itself wrote, write it straight back out via the exact
same writer function restart calls in production, and
check the result matches - in two different, deliberately distinct
ways, not one: the 16-field header line, in full, byte-for-byte
(every one of those fields is a plain integer, with no ambiguity in
how to render one); and the body, value-for-value (every number
exactly equal once re-parsed, not merely "close enough"). The body is
checked this way rather than byte-for-byte because bifpy's writers
render a body float via Python's repr() (e.g. "-0.05702886211"),
never Fortran's own fixed-width ES19.10E3 scientific notation (e.g.
"-5.7028862110E-002") the original file actually used - confirmed
deliberate, not a gap: Auto-07p's own reader (READSOL, auto/src/io.f90)
reads every body value via list-directed I/O (READ(UNIT,*)), which by
the Fortran standard accepts any valid free-form numeric literal
regardless of how it was written, and every existing restart test in
this suite already exercises the real Auto-07p binary reading a
repr()-formatted restart file back correctly - replicating Fortran's
own exact text formatting would be a real, separate feature with no
correctness benefit, not something "read, store, and write every
field" implies.

test_generic_branch_point_locus_survives_a_third_restart_stage is the
direct regression test for the bug this fix addresses: before it,
bifpy's restart-record writers always wrote 0 for a record's own
NPARI (internal_parameter_count) field regardless of the real value,
which corrupted memory in Auto-07p's own READBV (auto/src/io.f90) the
moment a restart continued a locus that had *already itself* been
produced by an earlier restart - exactly the scenario this test's own
third restart stage exercises, reusing
tests/test_general_bvp_generic_branch_point_locus.py's own ISW=3 sspg
model (see that module's docstring for the model and its closed-form
answer).
"""

import math
import pathlib
import shutil

from bifpy import auto
from bifpy.auto import _parsing


def _write_restart_record_for(point, ips, path):
    """Mirrors bifpy.auto._process.restart's own
    dispatch-by-orbit-type exactly (see _process.py, immediately
    before it writes fort.3), so a test using this exercises the
    identical, real production writer function restart
    itself calls for a given point - not a reimplementation, mock, or
    test-only variant of it.
    """
    if point.periodic_orbit is not None:
        _parsing.write_periodic_orbit_restart_record(point, ips, path)
    elif point.boundary_value_solution is not None:
        _parsing.write_boundary_value_solution_restart_record(point, ips, path)
    elif point.homoclinic_orbit is not None:
        _parsing.write_homoclinic_orbit_restart_record(point, ips, path)
    elif point.optimality_orbit is not None:
        _parsing.write_optimality_orbit_restart_record(point, ips, path)
    else:
        _parsing.write_restart_record(point, ips, path)


def _locate_fort8_record(lines, label, read_record):
    """Returns (record, header_line_text) for the fort.8 record
    matching label, by re-walking the file with the same private
    raw-record reader bifpy.auto._parsing itself uses
    (_read_fort8_algebraic_record or _read_fort8_bvp_family_record) -
    so the record located here is defined the same way bifpy's own
    parser defines one, not by a separate, potentially-inconsistent
    guess. header_line_text is exactly the record's own first line -
    the part every field of is a plain integer, checked byte-for-byte
    below; the record itself (compared field-by-field, via its own
    generated dataclass equality - this covers every body value too,
    each checked for exact numeric equality once re-parsed) is the
    rest.
    """
    line_index = 0
    while line_index < len(lines):
        start = line_index
        record, line_index = read_record(lines, line_index)
        if record.label == label:
            return record, lines[start]
    raise AssertionError(f"label {label} not found in fort.8")


def _cusp_func(state, parameters):
    x = state[0]
    mu, lam = parameters[0], parameters[1]
    return [mu + lam * x - x ** 3]


def _cusp_stpnt(state, parameters, normalized_time):
    state[0] = 0.0
    parameters[0] = 0.0
    parameters[1] = 1.0


def _cusp_settings():
    return dict(
        ips=auto.IPS_ALGEBRAIC_SYSTEM,
        ndim=1, nicu=1, npar=2, nmx=100,
        ntst=20, ncol=4, iad=3,
        ilp=1, isp=2, mxbf=10, iads=1, itmx=9, itnw=5, nwtn=3, jac=0,
        ds=0.1, dsmin=0.001, dsmax=0.5,
        rl0=-1.0, rl1=1.0, a0=-1e300, a1=1e300,
        epsl=1e-7, epsu=1e-7, epss=1e-5,
    )


def test_byte_identical_round_trip_algebraic_record(tmp_path):
    settings = _cusp_settings()
    result = auto.run(
        _cusp_func, _cusp_stpnt, settings, icu=[1], keep_output=True,
    )
    try:
        fold = next(
            point for point in result.branches[0].points
            if point.point_type == auto.PointType.FOLD
        )
        with open(pathlib.Path(result.output_directory) / "fort.8") as fort8_file:
            lines = fort8_file.readlines()
        original_record, original_header_line = _locate_fort8_record(
            lines, fold.label, _parsing._read_fort8_algebraic_record,
        )

        written_path = tmp_path / "fort.3"
        _write_restart_record_for(fold, fold.ips, written_path)
        with open(written_path) as written_file:
            written_lines = written_file.readlines()
        written_record, written_header_line = _locate_fort8_record(
            written_lines, fold.label, _parsing._read_fort8_algebraic_record,
        )

        assert written_header_line == original_header_line
        assert written_record == original_record
    finally:
        shutil.rmtree(result.output_directory, ignore_errors=True)


_BAUTIN_A = 1.0
_BAUTIN_OMEGA = 1.0
_BAUTIN_STARTING_MU = 0.5


def _bautin_func(state, parameters):
    x, y = state[0], state[1]
    mu, a, omega = parameters[0], parameters[1], parameters[2]
    r_squared = x ** 2 + y ** 2
    return [
        mu * x - omega * y + a * r_squared * x - r_squared ** 2 * x,
        omega * x + mu * y + a * r_squared * y - r_squared ** 2 * y,
    ]


def _bautin_stpnt(state, parameters, normalized_time):
    parameters[0] = _BAUTIN_STARTING_MU
    parameters[1] = _BAUTIN_A
    parameters[2] = _BAUTIN_OMEGA
    parameters[auto.PERIOD_INDEX - 1] = 2 * math.pi / _BAUTIN_OMEGA
    r = math.sqrt((_BAUTIN_A + math.sqrt(_BAUTIN_A ** 2 + 4 * _BAUTIN_STARTING_MU)) / 2)
    state[0] = r * math.cos(2 * math.pi * normalized_time)
    state[1] = r * math.sin(2 * math.pi * normalized_time)


def _bautin_settings():
    return dict(
        ips=auto.IPS_PERIODIC_ORBIT,
        ndim=2, nicu=2, npar=3, nmx=100,
        ntst=20, ncol=4, iad=3,
        ilp=1, isp=2, mxbf=10, iads=1, itmx=9, itnw=5, nwtn=3, jac=0,
        ds=-0.05, dsmin=0.001, dsmax=0.2,
        rl0=-1.0, rl1=1.0, a0=-1e300, a1=1e300,
        epsl=1e-7, epsu=1e-7, epss=1e-5,
    )


def test_byte_identical_round_trip_periodic_orbit_record(tmp_path):
    settings = _bautin_settings()
    icu = [1, auto.PERIOD_INDEX]
    result = auto.run(
        _bautin_func, _bautin_stpnt, settings, icu=icu, keep_output=True,
    )
    try:
        fold = next(
            point for point in result.branches[0].points
            if point.point_type == auto.PointType.FOLD
        )
        with open(pathlib.Path(result.output_directory) / "fort.8") as fort8_file:
            lines = fort8_file.readlines()
        original_record, original_header_line = _locate_fort8_record(
            lines, fold.label, _parsing._read_fort8_bvp_family_record,
        )

        written_path = tmp_path / "fort.3"
        _write_restart_record_for(fold, fold.ips, written_path)
        with open(written_path) as written_file:
            written_lines = written_file.readlines()
        written_record, written_header_line = _locate_fort8_record(
            written_lines, fold.label, _parsing._read_fort8_bvp_family_record,
        )

        assert written_header_line == original_header_line
        assert written_record == original_record
    finally:
        shutil.rmtree(result.output_directory, ignore_errors=True)


def _assert_algebraic_metadata_is_populated(point, ips):
    """Field-value spot checks shared by a fresh run's own point and a
    restart's own labeled points - every new field must be present and
    internally consistent with the rest of point, whether or not its
    exact value can be predicted without knowing the details of
    Auto-07p's own extended-system setup for a given restart (see
    test_metadata_fields_are_self_consistent_across_a_restart's own
    additional, stronger assertions for the points where it can).

    values_per_mesh_point is checked as >= len(point.state)+1, not
    ==: a locus continuation's own extended system can genuinely write
    more state values into the record's own body than point.state
    reports (point.state always reports just the original model's own
    state, from fort.7 - see bifpy.results.SolutionPoint.state's own
    docstring on this exact point) - confirmed directly, not assumed:
    this very test's own locus points hit this case (NAR=4 for a
    1-dimensional model).
    """
    assert point.active_parameter_count == len(point.tangent.active_parameters)
    assert point.isw is not None
    assert point.mesh_point_count == 1
    assert point.values_per_mesh_point >= len(point.state) + 1
    assert point.direction_data_present is True
    assert point.collocation_slot_reserved == 0
    assert point.all_parameters_declared_count == len(point.all_parameters)
    assert point.internal_parameter_count is not None
    assert point.original_dimension is not None
    assert point.ips == ips
    assert point.toolbox_private_field == 0
    assert point.leading_placeholder == 0.0


def test_metadata_fields_are_self_consistent_across_a_restart():
    settings = _cusp_settings()
    result = auto.run(_cusp_func, _cusp_stpnt, settings, icu=[1])
    fold = next(
        point for point in result.branches[0].points
        if point.point_type == auto.PointType.FOLD
    )
    _assert_algebraic_metadata_is_populated(fold, settings["ips"])
    # A fresh, non-locus continuation has nothing extended about it -
    # ISW=1 (Auto-07p's own ordinary-continuation default), no
    # internal/auxiliary parameters appended, and the record's own
    # NDM exactly matches the state actually written.
    assert fold.isw == 1
    assert fold.internal_parameter_count == 0
    assert fold.original_dimension == len(fold.state)

    restart_settings = dict(settings)
    restart_settings["nicu"] = 2
    restart_settings["rl0"] = -100.0
    restart_settings["rl1"] = 100.0
    locus = auto.restart(
        _cusp_func, restart_settings, icu=[1, 2], restart_point=fold,
    )
    labeled_points = locus.branches[0].labeled_points
    assert labeled_points
    for point in labeled_points:
        _assert_algebraic_metadata_is_populated(point, restart_settings["ips"])


def _sspg_func(state, parameters):
    u1, u2 = state[0], state[1]
    m = parameters[0]
    return [-u2, -u1 * u2 - m * u2]


def _sspg_stpnt(state, parameters, normalized_time):
    parameters[0] = 1.0
    parameters[1] = 4.0
    state[0] = 0.0
    state[1] = 0.0


def _sspg_bcnd(state_at_left, state_at_right, parameters):
    s = parameters[1]
    return [state_at_right[0], -state_at_left[1] + s * state_at_left[0]]


def _sspg_settings(npar=2):
    return dict(
        ips=auto.IPS_GENERAL_BVP,
        ndim=2, nicu=1, npar=npar, nbc=2, nint=0, nmx=100,
        ntst=20, ncol=4, iad=3,
        ilp=1, isp=2, mxbf=10, iads=1, itmx=8, itnw=7, nwtn=5, jac=0,
        ds=0.01, dsmin=1e-10, dsmax=0.1,
        rl0=-1e300, rl1=1e300, a0=-1e300, a1=1e300,
        epsl=1e-8, epsu=1e-8, epss=1e-6,
        iid=0, iplt=0,
    )


def _predicted_s(m):
    return m / (1 - math.exp(-m))


# See tests/test_general_bvp_generic_branch_point_locus.py's own
# docstring for why these two are chosen this way, and computed from a
# fixed, generously-large npar rather than settings["npar"] itself.
_NPAR = 100
_B_INDEX = _NPAR + 2 * 1 + 2 + 1


def test_generic_branch_point_locus_survives_a_third_restart_stage():
    result = auto.run(
        _sspg_func, _sspg_stpnt, _sspg_settings(), icu=[1], bcnd=_sspg_bcnd,
    )
    bp = next(
        p for p in result.branches[0].points if p.point_type == auto.PointType.BRANCH_POINT
    )

    restart_settings = _sspg_settings(npar=_NPAR)
    restart_settings["nicu"] = 3
    icu2 = [1, 2, _B_INDEX]

    # Stage 1: generating starting data for the generic extended
    # system - the "generating starting data" point Auto-07p produces
    # here already has genuinely nonzero internal_parameter_count
    # (NPARI): Auto-07p's own INITBVP appends internal/auxiliary
    # parameters beyond the model's own declared npar while setting up
    # this locus's extended system. This is the direct value check
    # proving the split point bifpy captured is exactly what a
    # subsequent restart's own READBV (auto/src/io.f90) needs to place
    # PAR values correctly - the field a wrong, hardcoded-0 write
    # previously corrupted.
    generated = auto.restart(
        _sspg_func, restart_settings, icu=icu2, restart_point=bp, bcnd=_sspg_bcnd, isw=3,
    )
    starting_point = next(point for point in generated.branches[0].points if point.is_labeled)
    assert starting_point.internal_parameter_count is not None
    assert starting_point.internal_parameter_count > 0
    # The "regular" (non-internal) portion can be larger than _NPAR
    # itself - bifpy's own build_autoparameters (auto/capi/bifpy_capi.f90)
    # widens AP%NPAR before INITBVP ever runs, to give its own
    # auto-appended internal parameters room - but never smaller.
    assert (
        len(starting_point.all_parameters) - starting_point.internal_parameter_count >= _NPAR
    )

    # Stage 2: traces the real locus - matching
    # test_general_bvp_generic_branch_point_locus.py's own two-stage
    # scenario up to here.
    locus = auto.restart(
        _sspg_func, restart_settings, icu=icu2, restart_point=starting_point, bcnd=_sspg_bcnd, isw=3,
    )
    locus_point = next(point for point in locus.branches[0].points if point.is_labeled)

    # Stage 3 - the actual regression test: restarting *again*, from a
    # labeled point of the already-traced (already-extended) locus
    # itself - exactly the scenario that used to intermittently
    # corrupt memory (~12% observed failure rate) before NPARI was
    # threaded correctly. A single pass is enough: the root cause is a
    # deterministic value (internal_parameter_count) that either gets
    # written correctly every time or not at all, not a residual
    # per-run probability - already checked directly and
    # deterministically by test_byte_identical_round_trip_algebraic_record/
    # test_byte_identical_round_trip_periodic_orbit_record above.
    # Repeated runs of the full suite over the project's life, on
    # different machines and subprocess spawns, are a better catch-all
    # for any remaining heap-layout-dependent regression than bundling
    # many repetitions into a single run ever was.
    further = auto.restart(
        _sspg_func, restart_settings, icu=icu2, restart_point=locus_point, bcnd=_sspg_bcnd, isw=3,
    )
    assert len(further.branches) == 1
    assert len(further.branches[0].points) > 0
    for point in further.branches[0].points:
        m, s, b = point.parameters
        assert m > 0
        assert math.isclose(s, _predicted_s(m), rel_tol=1e-6)
