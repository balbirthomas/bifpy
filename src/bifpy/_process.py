"""Runs an Auto-07p continuation in a dedicated subprocess.

Auto-07p can terminate its host process outright on certain
unrecoverable errors (see fortran/patches/support.f90.patch), which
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

# The problem types bifpy's Fortran shim (fortran/capi/bifpy_capi.f90)
# actually implements. Checked against settings["ips"] before ever
# starting a subprocess, so a typo or an unimplemented problem type is
# reported immediately and clearly, rather than as a less obvious
# failure once a subprocess is already running.
_SUPPORTED_IPS_VALUES = (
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
        orbits_by_label = _parsing.parse_fort8(pathlib.Path(output_dir) / "fort.8")
        result = _parsing.attach_periodic_orbits(result, orbits_by_label)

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
