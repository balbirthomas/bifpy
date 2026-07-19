"""Runs an Auto-07p continuation in a dedicated subprocess.

Two entry points are provided: run_continuation, a cold start from a
model's own stpnt callback, and restart_continuation, which resumes
from a point run_continuation (or restart_continuation itself) already
found - see restart_continuation's own docstring.

Auto-07p can terminate its host process outright on certain
unrecoverable errors (see auto/patches/support.f90.patch), which
would be unacceptable if libbifpy.so were loaded directly into a
user's own Python session: one mistake in a model definition could
silently end their interactive session, with no Python exception to
catch. Every continuation bifpy runs therefore happens in a
short-lived child process instead - if Auto-07p aborts, only that
child dies, and the caller gets an ordinary, catchable AutoError.

This relies on Python's "fork" multiprocessing start method, which
gives the child a copy-on-write copy of the parent's entire memory
(including any Python model functions) without pickling anything.
"fork" is only available on Unix-like systems, which matches this
project's target platform (Debian).
"""

import multiprocessing
import os
import pathlib
import shutil
import sys
import tempfile

from bifpy import _capi, _parsing, _worker

# The problem types bifpy's Fortran shim (auto/capi/bifpy_capi.f90)
# actually implements. Checked against settings["ips"] before ever
# starting a subprocess, so a typo or an unimplemented problem type is
# reported immediately and clearly, rather than as a less obvious
# failure once a subprocess is already running.
_SUPPORTED_IPS_VALUES = (
    _capi.IPS_ALGEBRAIC_SYSTEM, _capi.IPS_EQUILIBRIUM, _capi.IPS_PERIODIC_ORBIT,
)

# The problem types restart_continuation supports - the same three
# problem types run_continuation supports, but split into two
# unrelated restart-file formats (see bifpy._parsing.write_restart_record
# and write_periodic_orbit_restart_record, and bifpy_capi.f90's
# bifpy_restart, which dispatches on this same split).
_RESTART_SUPPORTED_IPS_VALUES = (
    _capi.IPS_ALGEBRAIC_SYSTEM, _capi.IPS_EQUILIBRIUM, _capi.IPS_PERIODIC_ORBIT,
)


class AutoError(Exception):
    """Raised when an Auto-07p continuation run does not complete
    successfully. str(error) includes whatever Auto-07p printed
    before it stopped, and the path to a directory holding its raw
    output files, left in place for inspection.
    """


def run_continuation(func, stpnt, settings, icu, pvls=None):
    """Runs one Auto-07p continuation in a dedicated subprocess and
    returns a bifpy.results.ContinuationResult holding its parsed
    results.

    func, stpnt and pvls are plain Python functions following the
    conventions documented in bifpy._worker. settings is a dict with
    exactly the fields of bifpy._capi.BifpySettings (settings["ips"]
    selects which kind of problem this is - see bifpy._capi.IPS_*).
    icu is the list of 1-based parameter indices to continue in.

    Auto-07p's own raw output files are written to a fresh temporary
    directory for the duration of the run. If the run succeeds, that
    directory is deleted once its results have been read into the
    ContinuationResult this function returns - by that point, nothing
    of value is left in it. If the run fails, that directory is left
    in place instead, since it (and the run's captured output) is
    useful evidence for figuring out what went wrong; its path is
    included in the AutoError raised.

    Raises ValueError immediately, without starting a subprocess, if
    settings["ips"] is not a problem type bifpy currently implements.
    Raises AutoError if the run does not complete successfully.
    """
    if settings["ips"] not in _SUPPORTED_IPS_VALUES:
        raise ValueError(
            f'settings["ips"]={settings["ips"]!r} is not a problem type '
            f"bifpy currently implements (one of {_SUPPORTED_IPS_VALUES})."
        )

    output_dir = tempfile.mkdtemp(prefix="bifpy-")
    stdout_path = pathlib.Path(output_dir) / "stdout.txt"

    ctx = multiprocessing.get_context("fork")
    process = ctx.Process(
        target=_run_in_subprocess,
        args=(func, stpnt, settings, icu, pvls, output_dir, str(stdout_path)),
    )
    process.start()
    process.join()

    if process.exitcode != 0:
        message = stdout_path.read_text() if stdout_path.exists() else ""
        raise AutoError(
            f"Auto-07p exited with status {process.exitcode}.\n"
            f"Its raw output files were left in {output_dir} for inspection.\n"
            f"{message}"
        )

    result = _parsing.parse_fort7(pathlib.Path(output_dir) / "fort.7")
    if settings["ips"] == _capi.IPS_PERIODIC_ORBIT:
        orbits_by_label, all_parameters_by_label = _parsing.parse_fort8_periodic_orbits(
            pathlib.Path(output_dir) / "fort.8"
        )
        result = _parsing.attach_periodic_orbits(result, orbits_by_label, all_parameters_by_label)
    elif settings["ips"] in (_capi.IPS_ALGEBRAIC_SYSTEM, _capi.IPS_EQUILIBRIUM):
        tangents_by_label, all_parameters_by_label = _parsing.parse_fort8_algebraic_data(
            pathlib.Path(output_dir) / "fort.8"
        )
        result = _parsing.attach_algebraic_data(result, tangents_by_label, all_parameters_by_label)

    shutil.rmtree(output_dir)
    return result


def restart_continuation(func, settings, icu, restart_point, isw=_capi.ISW_SPECIAL_POINT_LOCUS, pvls=None):
    """Restarts an Auto-07p continuation from a point a previous
    run_continuation (or restart_continuation) call already found,
    rather than starting cold from a stpnt callback - Auto-07p's own
    "IRS" restart mechanism. Returns a bifpy.results.ContinuationResult
    holding the restarted run's parsed results, exactly like
    run_continuation.

    The most common use is continuing the *locus* of a special point
    (for example, a FOLD) in two parameters, rather than a plain
    solution branch in one - a genuinely different, higher-codimension
    object (see the Auto-07p manual's "Free Parameters" chapter,
    "Folds and Hopf bifurcations" section). The classic example:
    continue an algebraic system in one parameter, note the label of a
    fold Auto-07p finds along the way, then restart from that fold
    with a second parameter freed, to trace out the curve of folds
    itself.

    func follows the same convention as run_continuation's. Unlike
    run_continuation, there is no stpnt argument: Auto-07p reads the
    starting point back from restart_point directly and never calls a
    stpnt callback for this kind of run (see bifpy._worker.restart).

    settings follows the same convention as run_continuation's;
    settings["ips"] must match the problem type restart_point itself
    belongs to (IPS_ALGEBRAIC_SYSTEM, IPS_EQUILIBRIUM or
    IPS_PERIODIC_ORBIT). icu is the new, typically larger, set of free
    parameters for this restart (see the Auto-07p manual's "Free
    Parameters" chapter for how many are needed for each kind of
    restart - continuing a locus for the first two problem types needs
    one more entry in icu than restart_point's own run used; a
    periodic-orbit locus needs the model's own period parameter
    (bifpy._capi.PERIOD_PARAMETER_INDEX_1_BASED) included explicitly
    as a third entry, not left to be added automatically).

    restart_point must be a labeled bifpy.results.SolutionPoint (see
    its is_labeled property) from a previous algebraic, equilibrium or
    periodic-orbit continuation, with its tangent field populated (or,
    for a periodic orbit, its periodic_orbit.tangent field) - true for
    every labeled point bifpy itself produces for these problem types,
    so in practice this is simply a point taken from an earlier
    run_continuation or restart_continuation result.

    isw selects what kind of restart Auto-07p performs - see
    bifpy._capi.ISW_SPECIAL_POINT_LOCUS (the default, and the only
    value bifpy has verified end-to-end) for what it means.

    Example: given a fold found while continuing an algebraic system
    in one parameter,

        result = run_continuation(func, stpnt, settings, icu=[1])
        fold = next(
            point
            for branch in result.branches
            for point in branch.points
            if point.point_type == results.PointType.FOLD
        )
        fold_locus = restart_continuation(
            func, settings, icu=[1, 2], restart_point=fold,
        )

    A PERIODIC-ORBIT-SPECIFIC WRINKLE: for IPS_ALGEBRAIC_SYSTEM and
    IPS_EQUILIBRIUM, one call to this function, from the original
    special point, is enough to trace the whole locus. For
    IPS_PERIODIC_ORBIT restarting fresh from a plain, just-found
    special point (rather than continuing an already-extended locus
    further), Auto-07p's own extended-system setup (INITPS,
    auto/src/periodic.f90) instead produces only a short "generating
    starting data" sub-run - a handful of points ending in one new
    labeled point - not the locus itself. Tracing the actual locus
    needs a *second* call to this function, from that new point:

        result = run_continuation(func, stpnt, settings, icu=[1, 11])
        fold = next(
            point
            for branch in result.branches
            for point in branch.points
            if point.point_type == results.PointType.FOLD
        )
        generated = restart_continuation(
            func, settings, icu=[1, 2, 11], restart_point=fold,
        )
        starting_point = next(
            point for point in generated.branches[0].points if point.is_labeled
        )
        locus = restart_continuation(
            func, settings, icu=[1, 2, 11], restart_point=starting_point,
        )

    This is not a limitation bifpy adds - it is Auto-07p's own
    behaviour (confirmed against the real demos/plp demo, which uses
    exactly this two-run pattern) - restart_continuation deliberately
    does not hide it behind automatic chaining, so both of Auto-07p's
    own runs (including the intermediate one) stay visible and
    inspectable rather than one being silently thrown away.

    Raises ValueError immediately, without starting a subprocess, if
    settings["ips"] is not a problem type restart_continuation
    currently supports, or if restart_point is missing the tangent
    data this needs (see bifpy._parsing.write_restart_record and
    write_periodic_orbit_restart_record).
    Raises AutoError if the run does not complete successfully -
    including if restart_point's label cannot be found in the restart
    file this function writes, which should not normally happen, since
    that file is always written from restart_point itself immediately
    before the run starts.
    """
    if settings["ips"] not in _RESTART_SUPPORTED_IPS_VALUES:
        raise ValueError(
            f'settings["ips"]={settings["ips"]!r} is not a problem type '
            f"restart_continuation currently supports (one of "
            f"{_RESTART_SUPPORTED_IPS_VALUES})."
        )

    output_dir = tempfile.mkdtemp(prefix="bifpy-")
    stdout_path = pathlib.Path(output_dir) / "stdout.txt"
    restart_file_path = pathlib.Path(output_dir) / "fort.3"
    if settings["ips"] == _capi.IPS_PERIODIC_ORBIT:
        _parsing.write_periodic_orbit_restart_record(restart_point, settings["ips"], restart_file_path)
    else:
        _parsing.write_restart_record(restart_point, settings["ips"], restart_file_path)

    ctx = multiprocessing.get_context("fork")
    process = ctx.Process(
        target=_run_restart_in_subprocess,
        args=(func, settings, icu, restart_point.label, isw, pvls, output_dir, str(stdout_path)),
    )
    process.start()
    process.join()

    if process.exitcode != 0:
        message = stdout_path.read_text() if stdout_path.exists() else ""
        raise AutoError(
            f"Auto-07p exited with status {process.exitcode}.\n"
            f"Its raw output files were left in {output_dir} for inspection.\n"
            f"{message}"
        )

    result = _parsing.parse_fort7(pathlib.Path(output_dir) / "fort.7")
    if settings["ips"] == _capi.IPS_PERIODIC_ORBIT:
        orbits_by_label, all_parameters_by_label = _parsing.parse_fort8_periodic_orbits(
            pathlib.Path(output_dir) / "fort.8"
        )
        result = _parsing.attach_periodic_orbits(result, orbits_by_label, all_parameters_by_label)
    else:
        tangents_by_label, all_parameters_by_label = _parsing.parse_fort8_algebraic_data(
            pathlib.Path(output_dir) / "fort.8"
        )
        result = _parsing.attach_algebraic_data(result, tangents_by_label, all_parameters_by_label)

    shutil.rmtree(output_dir)
    return result


def _run_in_subprocess(func, stpnt, settings, icu, pvls, output_dir, stdout_path):
    # Runs inside the child process only. Auto-07p writes its
    # diagnostic and progress text directly to Fortran unit 6 (the
    # process's real standard output, file descriptor 1) - not
    # through anything the parent could intercept as ordinary Python
    # output - so redirect file descriptors 1 and 2 to a file before
    # doing anything else.
    sys.stdout.flush()
    sys.stderr.flush()
    with open(stdout_path, "w") as captured:
        os.dup2(captured.fileno(), 1)
        os.dup2(captured.fileno(), 2)
        os.chdir(output_dir)
        _worker.run(func, stpnt, settings, icu, pvls=pvls)


def _run_restart_in_subprocess(func, settings, icu, irs, isw, pvls, output_dir, stdout_path):
    # See _run_in_subprocess above - identical reasoning, just driving
    # bifpy._worker.restart instead of bifpy._worker.run.
    sys.stdout.flush()
    sys.stderr.flush()
    with open(stdout_path, "w") as captured:
        os.dup2(captured.fileno(), 1)
        os.dup2(captured.fileno(), 2)
        os.chdir(output_dir)
        _worker.restart(func, settings, icu, irs, isw, pvls=pvls)
