"""The code that actually drives Auto-07p, run only inside the
subprocess started by bifpy._process.run_continuation - never in the
process bifpy's caller is running in (see bifpy._capi for why).

The Python callbacks this module wires up follow plain, Scipy-like
conventions and meaningful, spelled-out names, rather than Auto-07p's
own terse Fortran argument lists (e.g. "U" and "PAR"):

    func(state, parameters) -> equations
        state and parameters are numpy arrays (parameters always has
        length bifpy._capi.NPARX, regardless of how many of them the
        model actually uses). Returns (or is any sequence convertible
        to) the values of the model's equations, evaluated at state
        and parameters - one value per state variable.

    stpnt(state, parameters)
        Sets the starting point in place: assign into state[:] and
        parameters[:] rather than returning them.

    pvls(state, parameters)
        Optional. Same arguments as stpnt; used to record derived
        quantities into unused parameter slots. Assign into
        parameters[:] in place. Defaults to doing nothing.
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
    def trampoline(ndim, time, state_ptr, parameters_ptr):
        state = _as_array(state_ptr, ndim)
        parameters = _as_array(parameters_ptr, _capi.NPARX)
        stpnt(state, parameters)

    return _capi.STPNT_C(trampoline)


def _make_pvls_trampoline(pvls):
    def trampoline(ndim, state_ptr, parameters_ptr):
        state = _as_array(state_ptr, ndim)
        parameters = _as_array(parameters_ptr, _capi.NPARX)
        pvls(state, parameters)

    return _capi.PVLS_C(trampoline)


def run(func, stpnt, settings, icu, pvls=None):
    """Runs one Auto-07p continuation of an algebraic system in the
    current process and current working directory, using Auto-07p's
    normal output files (fort.7, fort.8, fort.9). Must only be called
    inside a subprocess dedicated to this one run - see
    bifpy._process.run_continuation.

    func and stpnt are required and follow the conventions documented
    in this module's docstring. settings is a dict with exactly the
    fields of bifpy._capi.BifpySettings. icu is the list of 1-based
    parameter indices to continue in, the first being the active
    (primary) continuation parameter.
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
    # Not used for algebraic systems (Auto-07p's IPS=0); left as null
    # pointers rather than trampolines until bifpy supports the
    # problem types that need them.
    user.bcnd = None
    user.icnd = None
    user.fopt = None
    user.uses_fortran = 0

    c_settings = _capi.BifpySettings(**settings)
    c_icu = (ctypes.c_int * len(icu))(*icu)
    status = ctypes.c_int()

    lib.bifpy_run(ctypes.byref(c_settings), c_icu, ctypes.byref(status))
