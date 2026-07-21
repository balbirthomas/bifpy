"""End-to-end test of Auto-07p's own UZR AUTO-constant (see the
manual's "Description of AUTO-Constants", section "UZR") - bifpy's
own uzr argument to run_continuation/restart_continuation. Also
covers UZSTOP (docs/TODO.md's own "Task #89"), Auto-07p's own separate
always-stop AUTO-constant - added here, not in its own file, since it
needed no new Fortran/trampoline plumbing at all: confirmed directly
from auto/src/support.f90's INIT3 that UZSTOP's own effect is built by
appending to the exact same internal IUZ/VUZ arrays UZR's own negative-
index convention already produces, so bifpy._worker._flatten_uzr
simply concatenates uzstop's own entries (index negated) with uzr's
own before ever building the ctypes arrays below - see its own
docstring for the full reasoning. uzstop exists as its own bifpy
parameter (rather than leaving this purely as a documented uzr trick)
for direct 1:1 naming compatibility with real Auto-07p demos that use
UZSTOP - so a real demo's own UZSTOP={...} translates directly.

Confirmed empirically (not assumed), correcting an initial wrong
assumption written into this feature's own docstrings: a UZR-labeled
point always gets point_type == bifpy.results.PointType.USER_SPECIFIED_VALUE,
whether or not it also stopped the run (a negative parameter index,
the manual's own "preceded by a minus sign" convention) - Auto-07p
reports both cases identically; only whether the run continues past
the point differs.

This needed a real Fortran change (bifpy_run/bifpy_restart gained
three new arguments to carry the flattened uzr dict through to
Auto-07p's own AUTO_CONSTANTS::IVUZR - auto/capi/bifpy_capi.f90's own
populate_ac_uzr has the full reasoning), and along the way surfaced a
real, general workflow gap worth remembering: rebuilding
auto/lib/libbifpy.so alone does not update the copy Python actually
loads (src/bifpy/_lib/libbifpy.so) - the two must be kept in sync by
hand (or via the real build step, setup.py's own BuildFortranLibrary)
after every Fortran change, not just this one.

The model is the same sqrt-branch already used and verified in
tests/test_algebraic_continuation.py: f(u, p) = u**2 - p = 0, whose
solution branch is u = sqrt(p) for p >= 0.
"""

import math

from bifpy import _capi, _process, results


def _func(state, parameters):
    return [state[0] ** 2 - parameters[0]]


def _stpnt(state, parameters, normalized_time):
    state[0] = 1.0
    parameters[0] = 1.0


def _settings(nmx=100):
    return dict(
        ips=_capi.IPS_ALGEBRAIC_SYSTEM,
        ndim=1, nicu=1, npar=1, nmx=nmx,
        ntst=20, ncol=4, iad=3,
        ilp=0, isp=0, iads=1, itmx=8, itnw=7, nwtn=3, jac=0,
        ds=0.2, dsmin=0.001, dsmax=0.5,
        rl0=-1e300, rl1=1e300, a0=-1e300, a1=1e300,
        epsl=1e-7, epsu=1e-7, epss=1e-5,
        iid=0, iplt=0,
    )


def test_uzr_labels_points_without_stopping_the_run():
    result = _process.run_continuation(
        _func, _stpnt, _settings(), icu=[1], uzr={1: [2.0, 5.0]},
    )
    branch = result.branches[0]

    # the run reaches its own nmx/rl1 bound well past both uzr
    # targets, confirming a positive parameter index only labels, it
    # does not stop the run
    end_point = branch.points[-1]
    assert end_point.point_type == results.PointType.END_POINT
    assert end_point.parameters[0] > 5.0

    labeled = [p for p in branch.points if p.is_labeled and p.point_type == results.PointType.USER_SPECIFIED_VALUE]
    assert len(labeled) == 2
    p_values = sorted(p.parameters[0] for p in labeled)
    assert math.isclose(p_values[0], 2.0, rel_tol=1e-6)
    assert math.isclose(p_values[1], 5.0, rel_tol=1e-6)
    for point in labeled:
        assert math.isclose(point.state[0], math.sqrt(point.parameters[0]), rel_tol=1e-6)


def test_negative_uzr_index_stops_the_run_there():
    result = _process.run_continuation(
        _func, _stpnt, _settings(), icu=[1], uzr={-1: 5.0},
    )
    branch = result.branches[0]

    final_point = branch.points[-1]
    assert final_point.point_type == results.PointType.USER_SPECIFIED_VALUE
    assert math.isclose(final_point.parameters[0], 5.0, rel_tol=1e-6)
    assert math.isclose(final_point.state[0], math.sqrt(5.0), rel_tol=1e-6)


def test_restart_continuation_also_supports_uzr():
    result = _process.run_continuation(_func, _stpnt, _settings(nmx=5), icu=[1])
    restart_point = result.branches[0].points[-1]

    restarted = _process.restart_continuation(
        _func, _settings(nmx=50), icu=[1], restart_point=restart_point, isw=1,
        uzr={-1: 20.0},
    )
    branch = restarted.branches[0]

    final_point = branch.points[-1]
    assert final_point.point_type == results.PointType.USER_SPECIFIED_VALUE
    assert math.isclose(final_point.parameters[0], 20.0, rel_tol=1e-6)
    assert math.isclose(final_point.state[0], math.sqrt(20.0), rel_tol=1e-6)


def test_uzstop_stops_the_run_exactly_like_a_negative_uzr_index():
    via_uzstop = _process.run_continuation(_func, _stpnt, _settings(), icu=[1], uzstop={1: 5.0})
    via_negative_uzr = _process.run_continuation(_func, _stpnt, _settings(), icu=[1], uzr={-1: 5.0})

    for result in (via_uzstop, via_negative_uzr):
        final_point = result.branches[0].points[-1]
        assert final_point.point_type == results.PointType.USER_SPECIFIED_VALUE
        assert math.isclose(final_point.parameters[0], 5.0, rel_tol=1e-6)
        assert math.isclose(final_point.state[0], math.sqrt(5.0), rel_tol=1e-6)

    # not just "both stop at the same value" - byte-for-byte the same
    # run, confirming uzstop={1: 5.0} and uzr={-1: 5.0} are mechanically
    # identical, not just equivalent in effect.
    assert len(via_uzstop.branches[0].points) == len(via_negative_uzr.branches[0].points)
    for a, b in zip(via_uzstop.branches[0].points, via_negative_uzr.branches[0].points):
        assert a.parameters[0] == b.parameters[0]
        assert a.state[0] == b.state[0]


def test_uzr_and_uzstop_combine_rather_than_override():
    """uzr's own labeling and uzstop's own stopping, on the same
    parameter but different target values, must both take effect -
    confirming _flatten_uzr concatenates rather than merges by
    dict key (which would silently lose one if both ended up at the
    same effective, possibly-negated index)."""
    result = _process.run_continuation(
        _func, _stpnt, _settings(), icu=[1], uzr={1: 2.0}, uzstop={1: 6.0},
    )
    branch = result.branches[0]

    labeled = [p for p in branch.points if p.is_labeled and p.point_type == results.PointType.USER_SPECIFIED_VALUE]
    assert len(labeled) == 2
    p_values = sorted(p.parameters[0] for p in labeled)
    assert math.isclose(p_values[0], 2.0, rel_tol=1e-6)
    assert math.isclose(p_values[1], 6.0, rel_tol=1e-6)

    # the run stopped at uzstop's own 6.0, not merely labeled and
    # continued past it (unlike uzr's own 2.0 above, which is passed
    # through without stopping).
    final_point = branch.points[-1]
    assert final_point.point_type == results.PointType.USER_SPECIFIED_VALUE
    assert math.isclose(final_point.parameters[0], 6.0, rel_tol=1e-6)


def test_restart_continuation_also_supports_uzstop():
    result = _process.run_continuation(_func, _stpnt, _settings(nmx=5), icu=[1])
    restart_point = result.branches[0].points[-1]

    restarted = _process.restart_continuation(
        _func, _settings(nmx=50), icu=[1], restart_point=restart_point, isw=1,
        uzstop={1: 20.0},
    )
    branch = restarted.branches[0]

    final_point = branch.points[-1]
    assert final_point.point_type == results.PointType.USER_SPECIFIED_VALUE
    assert math.isclose(final_point.parameters[0], 20.0, rel_tol=1e-6)
    assert math.isclose(final_point.state[0], math.sqrt(20.0), rel_tol=1e-6)
