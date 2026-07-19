"""The code that actually drives Auto-07p, run only inside the
subprocess started by bifpy._process.run_continuation or
bifpy._process.restart_continuation - never in the process bifpy's
caller is running in (see bifpy._capi for why).

Two entry points are provided, mirroring bifpy._process's own two
functions and bifpy_capi.f90's two bind(c) subroutines: run(), a cold
start, and restart(), which resumes from a point a previous run
already found (see restart()'s own docstring - in particular, no
stpnt callback is used for this).

The Python callbacks this module wires up follow plain, Scipy-like
conventions and meaningful, spelled-out names, rather than Auto-07p's
own terse Fortran argument lists (e.g. "U" and "PAR"):

    func(state, parameters) -> equations
        state and parameters are numpy arrays (parameters always has
        length bifpy._capi.NPARX, regardless of how many of them the
        model actually uses). Returns (or is any sequence convertible
        to) the values of the model's equations, evaluated at state
        and parameters - one value per state variable.

    stpnt(state, parameters, normalized_time)
        Sets the starting point in place: assign into state[:] and
        parameters[:] rather than returning them. For an algebraic
        system, this is called once, and normalized_time is always 0
        (there is no notion of time for an algebraic system - ignore
        this argument). For a periodic orbit, this is called once per
        point of the mesh Auto-07p is about to use, with
        normalized_time sweeping from 0 to 1 across one full period -
        state should be set to a guess of the orbit's shape at that
        point in its cycle, and parameters[10] (Auto-07p's reserved
        slot for the period - see bifpy._capi.PERIOD_PARAMETER_INDEX_1_BASED)
        should be set to a guess of the period itself.

    pvls(state, parameters)
        Optional. Same arguments as stpnt (aside from
        normalized_time); used to record derived quantities into
        unused parameter slots. Assign into parameters[:] in place.
        Defaults to doing nothing.
"""

import ctypes

import numpy as np

from bifpy import _capi


def _as_array(pointer, length):
    """Wraps a raw ctypes pointer to `length` doubles as a numpy array
    backed by that same memory (no copy) - so a callback's writes are
    immediately visible to the Fortran caller.
    """
    return np.ctypeslib.as_array(pointer, shape=(length,))


def _make_func_trampoline(func):
    def trampoline(ndim, state_ptr, icp_ptr, parameters_ptr, ijac, equations_ptr,
                    d_equations_d_state_ptr, d_equations_d_parameters_ptr):
        state = _as_array(state_ptr, ndim)
        parameters = _as_array(parameters_ptr, _capi.NPARX)
        equations = _as_array(equations_ptr, ndim)
        equations[:] = func(state, parameters)

    return _capi.FUNC_C(trampoline)


def _make_stpnt_trampoline(stpnt):
    def trampoline(ndim, normalized_time, state_ptr, parameters_ptr):
        state = _as_array(state_ptr, ndim)
        parameters = _as_array(parameters_ptr, _capi.NPARX)
        stpnt(state, parameters, normalized_time)

    return _capi.STPNT_C(trampoline)


def _make_pvls_trampoline(pvls):
    def trampoline(ndim, state_ptr, parameters_ptr):
        state = _as_array(state_ptr, ndim)
        parameters = _as_array(parameters_ptr, _capi.NPARX)
        pvls(state, parameters)

    return _capi.PVLS_C(trampoline)


def run(func, stpnt, settings, icu, pvls=None):
    """Runs one Auto-07p continuation in the current process and
    current working directory, using Auto-07p's normal output files
    (fort.7, fort.8, fort.9). Must only be called inside a subprocess
    dedicated to this one run - see bifpy._process.run_continuation.

    func and stpnt are required and follow the conventions documented
    in this module's docstring. settings is a dict with exactly the
    fields of bifpy._capi.BifpySettings (in particular, settings["ips"]
    selects which kind of problem this is - see bifpy._capi.IPS_*).
    icu is the list of 1-based parameter indices to continue in, the
    first being the active (primary) continuation parameter.

    Raises RuntimeError if libbifpy.so itself reports that it could
    not perform the run - in practice, this should not happen, since
    bifpy._process.run_continuation validates settings["ips"] before
    ever starting the subprocess that calls this function.
    """
    lib = _capi.load_library()

    # These trampolines must stay alive (referenced by a live Python
    # variable) for as long as Fortran might call them, i.e. for the
    # duration of the lib.bifpy_run() call below - a garbage collected
    # CFUNCTYPE instance leaves a dangling function pointer behind.
    func_cb = _make_func_trampoline(func)
    stpnt_cb = _make_stpnt_trampoline(stpnt)
    pvls_cb = _make_pvls_trampoline(pvls or (lambda state, parameters: None))

    user = _capi.UserFunctionList.in_dll(lib, "user")
    user.func = ctypes.cast(func_cb, ctypes.c_void_p)
    user.stpnt = ctypes.cast(stpnt_cb, ctypes.c_void_p)
    user.pvls = ctypes.cast(pvls_cb, ctypes.c_void_p)
    # Not used by either problem type bifpy currently supports (an
    # algebraic system, or a periodic orbit started cold - Auto-07p
    # supplies its own periodicity/phase conditions for the latter);
    # left as null pointers rather than trampolines until bifpy
    # supports a problem type that needs them (general boundary value
    # problems).
    user.bcnd = None
    user.icnd = None
    user.fopt = None
    user.uses_fortran = 0

    c_settings = _capi.BifpySettings(**settings)
    c_icu = (ctypes.c_int * len(icu))(*icu)
    status = ctypes.c_int()

    lib.bifpy_run(ctypes.byref(c_settings), c_icu, ctypes.byref(status))

    if status.value != 0:
        raise RuntimeError(
            f"libbifpy.so's bifpy_run reported failure (status={status.value}) "
            f"without going through Auto-07p's own AUTOSTOP error path. This "
            f'most likely means settings["ips"]={settings["ips"]!r} is not a '
            "problem type bifpy's Fortran shim implements yet."
        )


def restart(func, settings, icu, irs, isw, pvls=None):
    """Restarts one Auto-07p continuation in the current process and
    current working directory from a point a previous run already
    found (Auto-07p's own "IRS" restart mechanism), rather than
    starting cold from a stpnt callback - see run() above for that.
    Must only be called inside a subprocess dedicated to this one run
    - see bifpy._process.restart_continuation, the only caller that
    should ever need this function directly.

    func is required and follows the same convention as run()'s. There
    is no stpnt argument: for this kind of run, Auto-07p reads the
    starting point back from a restart file (fort.3 in the current
    working directory, which the caller must already have written -
    see bifpy._parsing.write_restart_record) instead of calling a
    stpnt callback at all, so bifpy does not wire one up.

    settings and icu follow the same convention as run()'s. irs is the
    label to restart from (must match a label already present in
    fort.3). isw selects what kind of restart Auto-07p performs (see
    bifpy._capi.ISW_SPECIAL_POINT_LOCUS for the most common case).

    Raises RuntimeError if libbifpy.so itself reports that it could
    not perform the run for a reason other than Auto-07p's own
    AUTOSTOP error path (in practice, this should not happen, since
    bifpy._process.restart_continuation validates settings["ips"]
    itself before ever starting the subprocess that calls this
    function).
    """
    lib = _capi.load_library()

    func_cb = _make_func_trampoline(func)
    pvls_cb = _make_pvls_trampoline(pvls or (lambda state, parameters: None))

    user = _capi.UserFunctionList.in_dll(lib, "user")
    user.func = ctypes.cast(func_cb, ctypes.c_void_p)
    # Auto-07p never calls stpnt for a restart - the starting point is
    # read back from fort.3 instead - so, like bcnd/icnd/fopt below,
    # this is left as a null pointer rather than a trampoline.
    user.stpnt = None
    user.pvls = ctypes.cast(pvls_cb, ctypes.c_void_p)
    user.bcnd = None
    user.icnd = None
    user.fopt = None
    user.uses_fortran = 0

    c_settings = _capi.BifpySettings(**settings)
    c_icu = (ctypes.c_int * len(icu))(*icu)
    status = ctypes.c_int()

    lib.bifpy_restart(
        ctypes.byref(c_settings), c_icu,
        ctypes.c_int(irs), ctypes.c_int(isw),
        ctypes.byref(status),
    )

    if status.value != 0:
        raise RuntimeError(
            f"libbifpy.so's bifpy_restart reported failure (status={status.value}) "
            f"without going through Auto-07p's own AUTOSTOP error path. This "
            f'most likely means settings["ips"]={settings["ips"]!r} is not a '
            "problem type bifpy's restart path implements yet."
        )
