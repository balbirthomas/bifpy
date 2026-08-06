"""The code that actually drives Auto-07p, run only inside the
subprocess started by bifpy.auto._process.run or
bifpy.auto._process.restart - never in the process bifpy's
caller is running in (see bifpy.auto._capi for why).

Two entry points are provided, mirroring bifpy.auto._process's own two
functions and bifpy_capi.f90's two bind(c) subroutines: run(), a cold
start, and restart(), which resumes from a point a previous run
already found (see restart()'s own docstring - in particular, no
stpnt callback is used for this).

The Python callbacks this module wires up follow plain, Scipy-like
conventions and meaningful, spelled-out names, rather than Auto-07p's
own terse Fortran argument lists (e.g. "U" and "PAR"):

    func(state, parameters) -> equations
        state and parameters are numpy arrays (parameters always has
        length bifpy.auto._capi.NPARX, regardless of how many of them the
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
        slot for the period - see bifpy.auto._capi.PERIOD_INDEX)
        should be set to a guess of the period itself. For a
        parabolic-wave problem (bifpy.auto._capi.IPS_PARABOLIC_WAVES),
        state is twice the length func's own is: Auto-07p internally
        builds the travelling-wave ODE associated with the model
        (state, and its own derivative with respect to the wave's own
        travelling coordinate) - the first half of state is a guess of
        the model's own state, the second half a guess of its
        derivative; func continues to see, and only ever needs to
        return equations for, the model's own true (undoubled) state.

    pvls(state, parameters, extras)
        Optional. Used to record derived quantities into unused
        parameter slots (typically so uzstop/stop can then bound one).
        Assign into parameters[:] in place. Defaults to doing nothing.

        state's own shape depends on the problem type, matching
        real Auto-07p's own PVLSI/GETP (auto/src/interfaces.f90,
        support.f90) exactly: for an algebraic system or equilibrium
        (and every other problem type whose own driver call passes
        Auto-07p's own AUTOAE a single point - see
        bifpy.auto._worker._MESH_BASED_IPS's own docstring for the
        complete, directly-verified list of which problem types are
        which), state is a single length-ndim array, the same as
        stpnt's own. For a periodic orbit, general BVP, HomCont,
        or a mesh-based parabolic-PDE sub-mode, Auto-07p's own PVLS
        instead receives the *entire* mesh - state here is a 2-D
        array, shape (mesh_point_count, ndim), one row per mesh
        point (mesh_point_count == settings["ntst"] * settings["ncol"] + 1)
        - the same shape convention bifpy.results.PeriodicOrbit.state
        already uses for a finished orbit, so a pvls callback written
        mid-run and code written to inspect a result afterwards look
        the same.

        extras (bifpy.auto._worker.PvlsExtras) gives access to
        Auto-07p's own real GETP function (auto/src/support.f90) -
        the same one a real Auto-07p PVLS routine calls directly, e.g.
        the real "pp3" demo's own "GETP('NRM',1,U)" becomes
        extras.getp('NRM', 1) here. Always a real object, for every
        problem type (never None) - GETP's own SELECT CASE already
        handles the single-point-vs-whole-mesh distinction internally,
        the same way it does for a real Fortran PVLS, so bifpy does
        not need to gate this separately. See PvlsExtras.getp's own
        docstring for the most useful codes (the whole-mesh
        norm/integral/max/min a model needs to reproduce Auto-07p's
        own weighted-quadrature measures exactly, not just
        approximately) and bifpy.auto._capi.GETP_CODES for every code
        it recognizes.

    bcnd(state_at_left, state_at_right, parameters) -> boundary_residuals
        Only used for a general boundary value problem
        (bifpy.auto._capi.IPS_GENERAL_BVP). state_at_left/state_at_right
        are the state at the two ends of the domain (t=0 and t=1);
        return one residual per boundary condition (settings["nbc"]
        of them), each driven to zero the same way func's own
        equations are. Optional - omit for a model with no boundary
        conditions to speak of (settings["nbc"] == 0).

    icnd(state, state_at_previous_step, tangent, tangent_at_previous_step, parameters) -> integrand_values
        Only used for a general boundary value problem with integral
        constraints (settings["nint"] > 0). Called once per point of
        Auto-07p's own mesh, the same way func is - state is this
        model's state at that one point, not the whole domain at
        once. Return one value per integral constraint (settings["nint"]
        of them); Auto-07p integrates each across the whole domain
        itself (via its own collocation quadrature) and drives the
        result to zero, the same way func's own equations are driven
        to zero pointwise. Optional - omit for a model with no
        integral constraints (settings["nint"] == 0).

        state_at_previous_step/tangent/tangent_at_previous_step (all
        arrays the same length as state - Auto-07p's own UOLD/UDOT/
        UPOLD) exist specifically to let a model build a genuine
        integral phase condition, the way Auto-07p's own native
        IPS_PERIODIC_ORBIT does internally for an autonomous periodic
        orbit (translation invariance in time otherwise makes a
        general-BVP recast's own linearization singular - see
        tests/test_general_bvp_floquet.py's own docstring, which
        worked around this with a boundary-only phase anchor instead,
        before this signature exposed what a genuine one needs):
        integral of (state - state_at_previous_step) . tangent_at_previous_step,
        summed over state's own components and integrated over the
        whole domain by Auto-07p itself, the same way any other icnd
        return value is - state_at_previous_step and
        tangent_at_previous_step are Auto-07p's own reference orbit and
        its own rate of change from the previous point on the branch,
        updated automatically as the continuation proceeds (nothing
        bifpy itself needs to track). tangent (this point's own, not
        the previous point's, rate of change) is exposed for
        symmetry/completeness - Auto-07p's own native phase condition
        does not use it, only tangent_at_previous_step.

    fopt(state, parameters) -> objective_value
        Only used for an optimization problem (bifpy.auto._capi.IPS_OPTIMIZATION).
        Returns a single number, the objective function's own value at
        state and parameters - Auto-07p continues this value itself
        (in parameters[9], its own reserved slot - see
        bifpy.auto._capi.OBJECTIVE_FUNCTION_INDEX) and
        reports a fold in it as an extremum of the objective. state
        here has the same length func's own state does (the model's
        true, undecorated state) - a real asymmetry worth knowing
        about: for this one problem type, stpnt is called with a
        state one entry longer than func/fopt's own (an extra slot
        Auto-07p overwrites itself immediately afterwards, holding a
        Lagrange-multiplier-style internal quantity) - stpnt does not
        need to set that extra entry itself; whatever it leaves there
        is simply discarded.

Four further callbacks, one per routine above that can produce
equations/residuals/integrands/an objective value, let a model supply
Auto-07p's own analytic derivatives directly instead of relying on its
default finite-differencing - Auto-07p's own JAC AUTO-constant
(settings["jac"]), 0 by default, meaning none of these are ever called.
Setting settings["jac"] to 1 (or -1 - see each callback's own docstring
for how they differ) makes Auto-07p call FUNC/BCND/ICND/FOPT with a
nonzero IJAC value whenever it actually wants derivatives for that
call - each callback below is only ever invoked when that happens,
never on every plain equations/residuals/integrand/objective call.
Kept as separate callbacks (mirroring scipy.integrate.solve_ivp's own
fun=/jac= split) rather than an extra return value from
func/bcnd/icnd/fopt themselves, so those four keep returning exactly
one type of thing each, always.

Each derivative callback only ever needs to supply parameter
derivatives for the parameters actually being continued in (icu, in
the same order run()/restart() were themselves given it): Auto-07p
itself only ever reads DFDP/DBC/DINT's own parameter-derivative
columns for those parameters (auto/src/solvebv.f90's SBVFUN, BCNI and
ICNI, and auto/src/optimization.f90's FOPI, never read any other
column), even though the underlying Fortran buffer is sized for every
parameter up to settings["npar"]. This is also why, unlike every other
callback in this module, these compute derivatives with respect to a
handful of *chosen* parameters rather than always seeing every one of
them:

    jac(state, parameters) -> (d_equations_d_state, d_equations_d_icu)
        Pairs with func. d_equations_d_state is (or is any nested
        sequence convertible to) an (ndim, ndim) array - row i, column
        j is the partial derivative of equation i with respect to
        state variable j. d_equations_d_icu is an (ndim, len(icu))
        array - column k is the partial derivative of every equation
        with respect to parameter icu[k].

    bcnd_jac(state_at_left, state_at_right, parameters) -> (d_residuals_d_state_at_left, d_residuals_d_state_at_right, d_residuals_d_icu)
        Pairs with bcnd. Each of the first two is an (nbc, ndim) array
        (row i, column j is the partial derivative of boundary residual
        i with respect to state_at_left[j]/state_at_right[j]
        respectively); d_residuals_d_icu is (nbc, len(icu)), the same
        convention as jac's own d_equations_d_icu.

    icnd_jac(state, state_at_previous_step, tangent, tangent_at_previous_step, parameters) -> (d_integrand_d_state, d_integrand_d_icu)
        Pairs with icnd. Only state is ever differentiated against -
        state_at_previous_step/tangent/tangent_at_previous_step are
        Auto-07p's own fixed reference data for that call, the same way
        icnd's own docstring already explains for the plain integrand
        value. d_integrand_d_state is (nint, ndim); d_integrand_d_icu is
        (nint, len(icu)), the same convention as above.

    fopt_jac(state, parameters) -> (d_objective_d_state, d_objective_d_icu)
        Pairs with fopt. Unlike the three above, both outputs are plain
        vectors, not matrices (fopt itself only ever returns one
        number, not one per equation/residual/integrand): d_objective_d_state
        is ndim long, d_objective_d_icu is len(icu) long.

settings["jac"]=1 requires every one of these that its problem type
actually uses (jac always; bcnd_jac/icnd_jac/fopt_jac only when
settings["nbc"]/settings["nint"] are positive, or the problem type is
IPS_OPTIMIZATION, respectively) - bifpy.auto._process.run and
restart check this before ever starting a subprocess (see
their own docstrings), so a missing one is reported immediately and
clearly rather than as uninitialized derivative data silently reaching
Auto-07p's own Newton corrector. settings["jac"]=-1 relaxes this:
Auto-07p finite-differences the parameter-derivative part itself in
that case, so d_equations_d_icu (and bcnd_jac/icnd_jac/fopt_jac's own
equivalents) may be anything at all - even so, still supply jac/etc.
themselves whenever the state-derivative part is needed, since
Auto-07p only skips *parameter* differencing under JAC=-1, not state
differencing - see the manual's own JAC section, "parameter
derivatives may be omitted in FUNC".

jac/bcnd_jac/icnd_jac (not fopt_jac - see fopt_jac's own docstring
above) always return both halves unconditionally, every time bifpy
calls them - a callback author never needs to look at why bifpy is
asking. Internally, though, Auto-07p sometimes calls FUNI/BCNI/ICNI
(auto/src/interfaces.f90) with IJAC==1 rather than 2: state
derivatives only, with no guarantee the parameter-derivative buffer
(DFDP/DBC's-and-DINT's-own-parameter-columns) is even real storage -
periodic.f90's own FNTR (torus continuation) calls FUNI this way
through a one-element placeholder purely to finite-difference state
derivatives, and toolboxbv.f90 does the same to ICNI at least once
(its own non-generic branch-point-locus finite-differencing). This
module's own trampolines already handle the distinction - the
icu-derivative half a callback returns is simply discarded whenever
Auto-07p only asked for IJAC==1 - so a callback itself never needs to
branch on ijac. Writing that half into the buffer regardless of ijac
was a real, previously-shipped bug (a genuine SIGSEGV from writing
past a real one-element buffer, not the silently-swallowed-exception
pitfall these callbacks are otherwise prone to per this module's own
docstring above) - see
examples/auto/torus_bifurcation_electronic_oscillator.py's own module
docstring for the demo that exposed it.
"""

import ctypes
import gc

import numpy as np

from bifpy.auto import _capi


def _as_array(address, length):
    """Wraps a raw memory address to `length` doubles as a numpy array
    backed by that same memory (no copy) - so a callback's writes are
    immediately visible to the Fortran caller.

    address is a plain int (every FUNC_C/STPNT_C/PVLS_C/BCND_C/ICND_C/
    FOPT_C pointer argument is declared ctypes.c_void_p precisely so
    ctypes delivers one of these here, rather than a ctypes.POINTER
    instance) - built via ctypes.Array.from_address, never via
    np.ctypeslib.as_array(pointer, shape=...) on a POINTER instance
    (what this function used to do): that path calls
    ctypes.cast(pointer, derived_type).contents internally, which sets
    up a ctypes-internal keep-alive reference cycle between the new
    derived array and the source pointer object whenever the source
    pointer was itself received as a callback argument - confirmed
    directly via gc.garbage inspection (see bifpy.auto._capi's own
    FUNC_C-and-friends comment for the full explanation, and
    docs/TODO_HISTORY.md for the investigation that found it). With
    this subprocess's cyclic GC permanently disabled (see this
    module's own gc.disable() call below), such a cycle is never
    reclaimed - harmless at the call volumes every other demo needs,
    but a real, confirmed leak that exhausted memory and swap for
    examples/auto/plant_bursting_nerve_cell_continuation.py's own
    ~100 million calls. Building the array from a raw address instead
    has nothing to keep alive in the first place - confirmed leak-free
    over 8 million calls in isolation, with identical zero-copy
    semantics.
    """
    return np.ctypeslib.as_array((ctypes.c_double * length).from_address(address))


def _as_fortran_matrix(address, nrows, ncols):
    """Wraps a raw memory address to nrows*ncols doubles as a numpy
    (nrows, ncols) array backed by that same memory (no copy), laid out
    the way Fortran itself lays out a DOUBLE PRECISION X(nrows,ncols)
    array (column-major: element (i,j) at flat offset (j-1)*nrows+(i-1))
    - so X[i, j] here reads/writes the exact same memory the Fortran
    side means by X(i+1,j+1). Reshaping a 1-D view this way is always a
    view, never a copy (a 1-D array is trivially contiguous in either
    order), so writes remain immediately visible to the Fortran caller,
    the same guarantee _as_array's own plain-vector view gives.

    address is a plain int, built via ctypes.Array.from_address - see
    _as_array's own docstring for why (the same reference-cycle
    concern applies identically here; confirmed separately for this
    function too).
    """
    return np.ctypeslib.as_array(
        (ctypes.c_double * (nrows * ncols)).from_address(address)
    ).reshape((nrows, ncols), order="F")


def _icu_derivative_columns(icu, offset=0):
    """Returns (fortran_columns, source_positions): where a
    derivative callback's own icu-derivative return value (one column
    per icu entry, in icu's own order, always - see this module's own
    docstring) actually belongs in a Fortran derivative buffer, and
    which of that return value's own columns each one comes from.

    fortran_columns never includes an entry for a *negative* icu
    entry - Auto-07p's own "activate an internally-generated extra
    optimality integral" convention (auto/src/optimization.f90's own
    AUTOOP, "IC=ICU(I); ...IF(IC<0...)"), not a genuine PAR(*)/U(*)
    index at all, so there is no real Fortran buffer column
    corresponding to it to write into - unlike a positive entry,
    (index - 1) is itself already negative for one, which is not an
    error in Python/numpy: it silently wraps around to index from the
    *end* of the buffer instead (icu entry -22 computes column -23,
    reading/writing buf[-23], i.e. buf[buffer_width-23] - an
    unrelated, real Fortran column, quietly corrupting whatever
    number already belonged there). Confirmed directly: a genuine
    bug, not hypothetical, first exposed by
    optimization_of_periodic_solutions_continuation.py's own Run 5 -
    the first analytic-derivative callback anywhere in this project
    to be given a negative icu entry at all.

    offset shifts every returned fortran_columns entry by a constant
    (needed by _make_bcnd_trampoline/_make_icnd_trampoline, whose own
    derivative buffers place their icu-derivative columns after a
    fixed block of state-derivative ones, rather than at column 0)
    - applied only to genuine, positive-icu-entry columns, never
    changing which icu entries are skipped.

    source_positions is icu's own entries' positions (0-based) in icu
    itself, in the same filtered order as fortran_columns - use it to
    pull the matching columns back out of a per-icu-entry derivative
    return value before scattering, e.g.
    matrix[:, fortran_columns] = [[row[p] for p in source_positions] for row in per_row_values].
    """
    fortran_columns = []
    source_positions = []
    for position, index in enumerate(icu):
        if index > 0:
            fortran_columns.append(offset + index - 1)
            source_positions.append(position)
    return fortran_columns, source_positions


def _make_func_trampoline(func, icu, npar, jac=None):
    icu_columns, icu_positions = _icu_derivative_columns(icu)
    # max(npar, NPARX), not npar alone: mirrors Auto-07p's own real
    # allocation of the PAR/DFDP-family buffers this pointer refers to
    # exactly (auto/src/ae.f90/bvp.f90's own identical
    # "ALLOCATE(PAR(MAX(AP%NPAR,NPARX)),...)") - AP%NPAR only ever gets
    # *raised* from a caller's own settings["npar"] (Auto-07p's own
    # INIT2/bifpy_capi.f90's own build_autoparameters, for example to
    # at least 11 for a periodic orbit so PAR(11)'s own reserved period
    # slot fits), never lowered, and NPARX (auto/include/auto.h's own
    # PARAMETER (NPARX=36)) is the floor under that regardless.
    # Reshaping with npar alone is wrong whenever an icu entry's own
    # real index exceeds it but not NPARX - for example
    # auto.PERIOD_INDEX (11) together with a model whose own
    # settings["npar"] is smaller, as several already-ported demos have
    # (this one included) - producing an IndexError ctypes then
    # silently swallows (see this module's own module docstring)
    # instead of a crash or a wrong scatter.
    buffer_width = max(npar, _capi.NPARX)

    def trampoline(ndim, state_ptr, icp_ptr, parameters_ptr, ijac, equations_ptr,
                    d_equations_d_state_ptr, d_equations_d_parameters_ptr):
        state = _as_array(state_ptr, ndim)
        parameters = _as_array(parameters_ptr, _capi.NPARX)
        equations = _as_array(equations_ptr, ndim)
        equations[:] = func(state, parameters)

        if ijac != 0:
            d_equations_d_state, d_equations_d_icu = jac(state, parameters)
            _as_fortran_matrix(d_equations_d_state_ptr, ndim, ndim)[:, :] = d_equations_d_state
            # Only when ijac==2, never merely ijac!=0 - matches
            # Auto-07p's own real FUNI exactly ("IF(JAC==1.OR.IJAC/=2)
            # RETURN" right after calling the user's own FUNC,
            # auto/src/interfaces.f90): ijac==1 asks for
            # d_equations_d_state alone, and the caller's own
            # d_equations_d_parameters_ptr buffer is then not
            # guaranteed to be real storage at all - periodic.f90's own
            # FNTR (torus continuation) calls FUNI with ijac==1 through
            # a one-element DUMDP(1) placeholder purely to finite-
            # difference state derivatives; writing this callback's own
            # (ndim, len(icu)) icu-derivative there regardless of ijac
            # was a real, previously-shipped bug - a genuine SIGSEGV,
            # not a silently-swallowed exception like this module's own
            # docstring's other ctypes-callback pitfall (see
            # examples/auto/torus_bifurcation_electronic_oscillator.py's
            # own module docstring).
            if ijac == 2:
                _as_fortran_matrix(d_equations_d_parameters_ptr, ndim, buffer_width)[:, icu_columns] = [
                    [row[position] for position in icu_positions] for row in d_equations_d_icu
                ]

    return _capi.FUNC_C(trampoline)


def _make_stpnt_trampoline(stpnt):
    def trampoline(ndim, normalized_time, state_ptr, parameters_ptr):
        state = _as_array(state_ptr, ndim)
        parameters = _as_array(parameters_ptr, _capi.NPARX)
        stpnt(state, parameters, normalized_time)

    return _capi.STPNT_C(trampoline)


# The problem types whose own real Auto-07p driver call site passes
# PVLS the *entire* mesh (Auto-07p's own UPS(NDIM, 0:NTST*NCOL)) rather
# than a single ndim-length point - verified by checking every call
# site of PVLSI directly (auto/src/toolboxbv.f90, periodic.f90,
# homcont.f90, optimization.f90, parabolic.f90), not inferred from the
# manual's own prose or from which top-level problem types "sound"
# mesh-based (the same mistake already made once for MXBF - see
# AGENTS.md's own Recipe, step 7). The dividing line is which of
# Auto-07p's own two top-level drivers a problem type reaches: AUTOAE
# (a single point; toolboxae.f90/equilibrium.f90/maps.f90/timeint.f90,
# and IPS_OPTIMIZATION's/IPS_PARABOLIC_WAVES's own algebraic-family
# sub-cases) always passes PVLS a single point; AUTOBV (the whole
# mesh; periodic.f90/toolboxbv.f90/homcont.f90, and
# IPS_OPTIMIZATION_OF_PERIODIC_SOLUTIONS's/parabolic wave-train/
# time-evolution/stationary-state's own sub-cases) always passes the
# whole mesh.
_MESH_BASED_IPS = frozenset((
    _capi.IPS_PERIODIC_ORBIT,
    _capi.IPS_GENERAL_BVP,
    _capi.IPS_GENERAL_BVP_WITH_FLOQUET_MULTIPLIERS,
    _capi.IPS_HOMCONT,
    _capi.IPS_OPTIMIZATION_OF_PERIODIC_SOLUTIONS,
    _capi.IPS_PARABOLIC_WAVE_TRAIN,
    _capi.IPS_PARABOLIC_TIME_EVOLUTION_PERIODIC,
    _capi.IPS_PARABOLIC_TIME_EVOLUTION,
    _capi.IPS_PARABOLIC_STATIONARY_STATE,
))


class PvlsExtras:
    """Passed to pvls as its third argument, giving it access to
    Auto-07p's own GETP function (auto/src/support.f90) - the same
    function a real Auto-07p PVLS routine calls directly, e.g. the
    real "pp3" demo's own "GETP('NRM',1,U)". Not constructed directly -
    bifpy.auto._worker builds a fresh one for each pvls call.
    """

    def __init__(self, lib, state_address):
        self._lib = lib
        self._state_address = state_address

    def getp(self, code, ic):
        """Returns Auto-07p's own GETP(code, ic, state) - see
        bifpy.auto._capi.GETP_CODES for every code it recognizes.
        Matches real Auto-07p's own call convention almost exactly
        (GETP('NRM',1,U) becomes extras.getp('NRM', 1)) - state itself
        is never passed explicitly here, since GETP always operates on
        the exact same state pvls itself was just called with.

        A handful of the most useful codes, all needing a mesh (see
        pvls's own docstring for which problem types have one) to mean
        anything other than a single point's own raw value:

        'NRM'/'MAX'/'MIN'/'INT' - the L2-norm/maximum/minimum/integral
            of state's own ic'th component (1-based, matching icu's
            own convention), over the *entire* mesh - a properly
            weighted quadrature over Auto-07p's own (possibly
            non-uniform, adaptively remeshed) intervals, not a naive
            discrete approximation. For a single-point problem type,
            each of these instead just returns that one point's own
            ic'th value directly (Auto-07p's real GETP already handles
            this distinction internally - bifpy does not need to).
        'DTM' - the width of mesh interval ic (1-based) - what the
            quadrature above actually weights each mesh point by.

        Raises ValueError immediately, before ever calling into
        Fortran, for a code that is not exactly 3 characters or is not
        one of GETP_CODES - GETP's own dummy argument is a fixed
        CHARACTER(3); a shorter caller-supplied code would make
        Fortran read past the end of it, a real memory-safety issue,
        not just an unhelpful answer.
        """
        if len(code) != 3 or code.upper() not in _capi.GETP_CODES:
            raise ValueError(
                f"getp code {code!r} is not one of Auto-07p's own recognized "
                f"GETP codes (bifpy.auto._capi.GETP_CODES) - must be exactly 3 "
                f"characters, one of {', '.join(sorted(_capi.GETP_CODES))}."
            )
        # getp_c.argtypes (bifpy.auto._capi.load_library) declares its
        # third parameter ctypes.POINTER(ctypes.c_double) - a real,
        # separate ctypes function call, unlike the FUNC_C-and-friends
        # callback arguments this state address itself came from, so
        # ctypes does not accept a plain int here directly (unlike a
        # c_void_p argtype). Casting a raw address to build an
        # *outgoing* call argument this way does not create the
        # reference cycle bifpy.auto._capi's own FUNC_C comment
        # describes - confirmed separately - since there is no
        # already-existing pointer *instance* here for ctypes to set up
        # a keep-alive back-reference against.
        state_ptr = ctypes.cast(self._state_address, ctypes.POINTER(ctypes.c_double))
        return self._lib.getp_c(code.encode("ascii"), ic, state_ptr)


def _make_pvls_trampoline(pvls, ips, ntst, ncol, lib):
    # Auto-07p's own mesh has ntst*ncol+1 points (auto/src/toolboxbv.f90's
    # own STPNUB: "DO J=0,NTST*NCOL"), each ndim values - matching
    # bifpy.results.PeriodicOrbit.state's own already-established
    # "ntst*ncol+1 points, each a length-ndim tuple" convention exactly
    # (see parse_fort8_periodic_orbits's own mesh_point_count field).
    mesh_point_count = ntst * ncol + 1 if ips in _MESH_BASED_IPS else None

    def trampoline(ndim, state_ptr, parameters_ptr):
        if mesh_point_count is None:
            state = _as_array(state_ptr, ndim)
        else:
            # _as_fortran_matrix(state_ptr, ndim, mesh_point_count) is
            # a variables-by-points view (matching Auto-07p's own
            # column-major UPS(NDIM, 0:NTST*NCOL) layout exactly); .T
            # gives the points-by-variables shape PeriodicOrbit.state
            # already uses - still a zero-copy view, since transposing
            # an F-contiguous array is itself just a C-contiguous view
            # of the same memory, not a copy.
            state = _as_fortran_matrix(state_ptr, ndim, mesh_point_count).T
        parameters = _as_array(parameters_ptr, _capi.NPARX)
        extras = PvlsExtras(lib, state_ptr)
        pvls(state, parameters, extras)

    return _capi.PVLS_C(trampoline)


def _make_bcnd_trampoline(bcnd, icu, npar, bcnd_jac=None):
    icu_columns, icu_positions = _icu_derivative_columns(icu)
    # max(npar, NPARX) - see _make_func_trampoline's own comment on its
    # identical buffer_width for why.
    buffer_width = max(npar, _capi.NPARX)

    def trampoline(ndim, parameters_ptr, icp_ptr, nbc, state_at_left_ptr,
                    state_at_right_ptr, ijac, boundary_residuals_ptr, d_boundary_residuals_ptr):
        parameters = _as_array(parameters_ptr, _capi.NPARX)
        state_at_left = _as_array(state_at_left_ptr, ndim)
        state_at_right = _as_array(state_at_right_ptr, ndim)
        boundary_residuals = _as_array(boundary_residuals_ptr, nbc)
        boundary_residuals[:] = bcnd(state_at_left, state_at_right, parameters)

        if ijac != 0:
            d_state_at_left, d_state_at_right, d_icu = bcnd_jac(state_at_left, state_at_right, parameters)
            # Width depends on ijac itself, not just ndim/buffer_width -
            # see _make_func_trampoline's own comment on the identical
            # ijac==1-vs-2 distinction (Auto-07p's own real BCNI,
            # auto/src/interfaces.f90, mirrors FUNI's "IF(JAC==1.OR.
            # IJAC/=2)RETURN" exactly) - claiming the full
            # 2*ndim+buffer_width shape for an ijac==1 call risks
            # writing past a real, previously-shipped-bug-causing
            # undersized buffer.
            if ijac == 2:
                d_boundary_residuals = _as_fortran_matrix(d_boundary_residuals_ptr, nbc, 2 * ndim + buffer_width)
                d_boundary_residuals[:, :ndim] = d_state_at_left
                d_boundary_residuals[:, ndim:2 * ndim] = d_state_at_right
                d_boundary_residuals[:, [2 * ndim + column for column in icu_columns]] = [
                    [row[position] for position in icu_positions] for row in d_icu
                ]
            else:
                d_boundary_residuals = _as_fortran_matrix(d_boundary_residuals_ptr, nbc, 2 * ndim)
                d_boundary_residuals[:, :ndim] = d_state_at_left
                d_boundary_residuals[:, ndim:2 * ndim] = d_state_at_right

    return _capi.BCND_C(trampoline)


def _make_icnd_trampoline(icnd, icu, npar, icnd_jac=None):
    icu_columns, icu_positions = _icu_derivative_columns(icu)
    # max(npar, NPARX) - see _make_func_trampoline's own comment on its
    # identical buffer_width for why.
    buffer_width = max(npar, _capi.NPARX)

    def trampoline(ndim, parameters_ptr, icp_ptr, nint, state_ptr, state_at_previous_step_ptr,
                    tangent_ptr, tangent_at_previous_step_ptr, ijac, integrand_values_ptr, d_integrand_values_ptr):
        state = _as_array(state_ptr, ndim)
        state_at_previous_step = _as_array(state_at_previous_step_ptr, ndim)
        tangent = _as_array(tangent_ptr, ndim)
        tangent_at_previous_step = _as_array(tangent_at_previous_step_ptr, ndim)
        parameters = _as_array(parameters_ptr, _capi.NPARX)
        integrand_values = _as_array(integrand_values_ptr, nint)
        integrand_values[:] = icnd(
            state, state_at_previous_step, tangent, tangent_at_previous_step, parameters,
        )

        if ijac != 0:
            d_state, d_icu = icnd_jac(
                state, state_at_previous_step, tangent, tangent_at_previous_step, parameters,
            )
            # Width depends on ijac itself - see _make_bcnd_trampoline's
            # own identical comment (Auto-07p's own real ICNI mirrors
            # FUNI/BCNI's "IF(JAC==1.OR.IJAC/=2)RETURN" exactly;
            # auto/src/toolboxbv.f90 genuinely calls ICNI with ijac==1
            # at least once, e.g. its own non-generic branch-point-locus
            # finite-differencing).
            if ijac == 2:
                d_integrand_values = _as_fortran_matrix(d_integrand_values_ptr, nint, ndim + buffer_width)
                d_integrand_values[:, :ndim] = d_state
                d_integrand_values[:, [ndim + column for column in icu_columns]] = [
                    [row[position] for position in icu_positions] for row in d_icu
                ]
            else:
                d_integrand_values = _as_fortran_matrix(d_integrand_values_ptr, nint, ndim)
                d_integrand_values[:, :ndim] = d_state

    return _capi.ICND_C(trampoline)


def _make_fopt_trampoline(fopt, icu, npar, fopt_jac=None):
    icu_columns, icu_positions = _icu_derivative_columns(icu)
    # max(npar, NPARX) - see _make_func_trampoline's own comment on its
    # identical buffer_width for why.
    buffer_width = max(npar, _capi.NPARX)

    def trampoline(ndim, state_ptr, icp_ptr, parameters_ptr, ijac, objective_ptr,
                    d_objective_d_state_ptr, d_objective_d_parameters_ptr):
        state = _as_array(state_ptr, ndim)
        parameters = _as_array(parameters_ptr, _capi.NPARX)
        objective = _as_array(objective_ptr, 1)
        objective[0] = fopt(state, parameters)

        if ijac != 0:
            d_objective_d_state, d_objective_d_icu = fopt_jac(state, parameters)
            _as_array(d_objective_d_state_ptr, ndim)[:] = d_objective_d_state
            # Only when ijac==2, never merely ijac!=0 - see
            # _make_func_trampoline's own identical comment (Auto-07p's
            # own FOPI, like FUNI/BCNI/ICNI, only guarantees real
            # storage behind d_objective_d_parameters_ptr when
            # ijac==2; auto/src/optimization.f90's own FFPO calls FOPI
            # with ijac==1 through a genuine one-element DUMDP(1)
            # placeholder - writing this callback's own icu-derivative
            # there regardless of ijac was a real, previously-unfixed
            # instance of the exact same bug class the FUNC_C
            # trampoline was already fixed for (see
            # examples/auto/torus_bifurcation_electronic_oscillator.py's
            # own module docstring) - a genuine SIGSEGV, first exposed
            # by optimization_of_periodic_solutions_continuation.py's
            # own Run 3 (the first use of fopt_jac together with
            # IPS_OPTIMIZATION_OF_PERIODIC_SOLUTIONS).
            if ijac == 2:
                _as_array(d_objective_d_parameters_ptr, buffer_width)[icu_columns] = [
                    d_objective_d_icu[position] for position in icu_positions
                ]

    return _capi.FOPT_C(trampoline)


def _text_entry(value, width=13):
    """Converts one icu/uzr/uzstop/thl/thu index entry - an int,
    matching Auto-07p's own PAR(*)/U(*) numbering, or a str name
    already registered via parnames/unames (or Auto-07p's own special
    "PERIOD" fallback - see NAMEIDX, auto/src/support.f90) - into a
    left-justified, space-padded (not NUL-padded - matching Fortran's
    own blank-padded CHARACTER comparison/assignment semantics NAMEIDX
    relies on) fixed-width bytes object: the shape bifpy_capi.f90's own
    char13 helper expects (see that module's own docstring section on
    the parnames/unames feature).
    """
    text = value if isinstance(value, str) else str(value)
    if len(text) > width:
        raise ValueError(
            f"{value!r} is longer than {width} characters - Auto-07p's own "
            f"name tables (auto/src/auto_constants.f90's INDEXSTR) store "
            f"each entry in a fixed CHARACTER({width}) slot."
        )
    return text.ljust(width).encode("ascii")


def _pack_text_entries(entries, width=13):
    """Packs a list of icu-style entries (int or str - see
    _text_entry) into one flat ctypes.c_char buffer, the shape every
    (13, count) character(c_char) dummy argument in bifpy_capi.f90
    expects - column-major, entry i's own `width` bytes at
    buffer[i*width:(i+1)*width]. Always holds at least one entry's
    worth of bytes, even when entries is empty - see _flatten_uzr's
    own docstring for why a genuinely zero-length ctypes array crashes
    on return from Fortran across this bind(c) boundary.
    """
    entries = list(entries)
    count = max(len(entries), 1)
    buffer = (ctypes.c_char * (width * count))()
    for i, entry in enumerate(entries):
        buffer[i * width:(i + 1) * width] = _text_entry(entry, width)
    return buffer


def _negate_entry(index):
    """Negates one uzr/uzstop index entry - Auto-07p's own "stop here"
    convention (a leading "-" - see NAMEIDX, auto/src/support.f90). An
    int index is negated numerically (formatted to text afterwards by
    _text_entry, matching this function's pre-existing behavior); a
    str name has "-" prepended directly (the same convention a real
    Auto-07p c.* file's own UZSTOP entry uses for a name, e.g.
    UZSTOP={'-alpha': 6.0}) - do not include a leading "-" in a
    caller-supplied uzstop key yourself, the same "don't already negate
    it yourself" assumption this function's int case has always made.
    """
    if isinstance(index, str):
        return index if index.startswith("-") else f"-{index}"
    return -index


def _flatten_uzr(uzr, uzstop=None):
    """Converts a uzr dict, and optionally a uzstop dict (see run()'s
    own docstring for both conventions), into the flat (count,
    indices_text, values) shape bifpy_capi.f90's own bifpy_run/
    bifpy_restart take - one entry per value, regardless of how many
    parameters or values-per-parameter the original dict(s) had.
    Each dict's own keys may be an int (Auto-07p's own PAR(*) numbering)
    or a str name already registered via parnames - see _text_entry.

    uzstop's own entries are appended after uzr's own, each with its
    index negated - exactly mirroring how Auto-07p's own INIT3
    (auto/src/support.f90) builds its internal IUZ/VUZ arrays: one loop
    over IVUZR (keeping whatever sign the user wrote), then a second
    loop over IVUZSTOP appending more entries with the index always
    negated (the manual's own "always terminate" semantics for
    UZSTOP - Auto-07p's own negative-index convention, the same one
    uzr's own negative indices already use directly). bifpy has no
    separate populate_ac_uzstop of its own - doing this same
    concatenation in Python before ever building the ctypes arrays
    below reaches the identical result Auto-07p's own two-constant
    file format does, without needing a second Fortran-side array or
    bind(c) parameter at all. A duplicate (index, value) pair - e.g.
    uzr={-4: 6.0} and uzstop={4: 6.0} together - is harmless, not
    validated against: Auto-07p's own driver checks each IUZ/VUZ entry
    independently in a loop, so checking the same stop condition twice
    has no effect beyond the redundant check itself.

    The returned arrays always hold at least one element, even when
    count is 0 (no uzr/uzstop given): a genuinely zero-length ctypes
    array crashes on return from Fortran across this bind(c) boundary,
    even though the run's own computation completes correctly
    beforehand; Fortran's own "DO I=1,uzr_count" loops
    (auto/capi/bifpy_capi.f90's populate_ac_uzr) already do nothing
    when uzr_count is 0 regardless of how large the backing array
    actually is, so padding here is free of any behavioural effect - it
    exists purely to avoid the zero-length array itself.
    """
    entries = []
    values = []
    for index, value_or_values in (uzr or {}).items():
        target_values = value_or_values if isinstance(value_or_values, (list, tuple)) else [value_or_values]
        for value in target_values:
            entries.append(index)
            values.append(value)
    for index, value_or_values in (uzstop or {}).items():
        target_values = value_or_values if isinstance(value_or_values, (list, tuple)) else [value_or_values]
        for value in target_values:
            entries.append(_negate_entry(index))
            values.append(value)

    count = len(entries)
    c_indices_text = _pack_text_entries(entries)
    c_values = (ctypes.c_double * max(count, 1))(*values)
    return count, c_indices_text, c_values


def _flatten_int_list(values):
    """Converts a plain list of ints (HomCont's own ifixed/ipsi - see
    run()'s own docstring) into the (count, values) shape
    bifpy_capi.f90's own bifpy_run/bifpy_restart take, padded to at
    least one element the same way _flatten_uzr's own return is (see
    its own docstring for why - the same zero-length-array crash
    applies here)."""
    values = list(values or [])
    count = len(values)
    c_values = (ctypes.c_int * max(count, 1))(*values)
    return count, c_values


def _flatten_index_value_dict(mapping):
    """Converts a {index: weight} dict (THL's own or THU's own
    convention - see run()'s own docstring) into the (count,
    indices_text, values) shape bifpy_capi.f90's own bifpy_run/
    bifpy_restart take, padded to at least one element the same way
    _flatten_uzr's own return is (see its own docstring for why - the
    same zero-length-array crash applies here). Unlike UZR, THL/THU
    allow only one weight per index (auto/src/auto_constants.f90's own
    IVTHL/IVTHU are INDEXVAR, a single scalar VAR - not INDEXMVAR, an
    array, the way IVUZR's own VAR is) - a plain dict already captures
    this correctly (no list-of-values case to flatten), unlike
    _flatten_uzr's own dict-of-lists handling. Each key may be an int
    (Auto-07p's own PAR(*)/U(*) numbering) or a str name already
    registered via parnames/unames - see _text_entry."""
    entries = list((mapping or {}).keys())
    values = list((mapping or {}).values())
    count = len(entries)
    c_indices_text = _pack_text_entries(entries)
    c_values = (ctypes.c_double * max(count, 1))(*values)
    return count, c_indices_text, c_values


def _flatten_names(names):
    """Converts a parnames/unames dict ({index: name}, 1-based,
    matching Auto-07p's own PAR(*)/U(*) numbering directly - see run()'s
    own docstring) into the (count, indices, text) shape
    bifpy_capi.f90's own populate_ac_parnames/populate_ac_unames take.
    Padded to at least one element the same way _flatten_uzr's own
    return is (see its own docstring for why - the same zero-length-
    array crash applies here)."""
    items = list((names or {}).items())
    count = len(items)
    c_indices = (ctypes.c_int * max(count, 1))(*(index for index, _ in items))
    c_text = _pack_text_entries((name for _, name in items))
    return count, c_indices, c_text


def _resolve_icu(lib, icu, parnames_count, c_parnames_indices, c_parnames_text):
    """Resolves icu (a list of int PAR indices and/or str names already
    registered via parnames) into a plain list of real, 1-based int PAR
    indices, via libbifpy.so's own bifpy_resolve_icu (auto/capi/bifpy_capi.f90)
    - a thin bind(c) wrapper around Auto-07p's own real NAMEIDX, reused
    rather than reimplemented in Python (see that module's own
    docstring section on the parnames/unames feature).

    Needed *before* run()/restart() build any trampoline (see
    _make_func_trampoline's own icu_columns) - those need every icu
    entry's real integer index immediately, to know which column of
    the (ndim, npar) derivative buffer an analytic-derivative
    callback's own (ndim, len(icu)) return value scatters into. This
    is always called, even when icu is already all-int (and even when
    no analytic-derivative callback is in use at all) - resolving an
    already-numeric entry through NAMEIDX's own numeric fallback
    returns the exact same int back unchanged, so this has no
    behavioural effect in that case beyond the (negligible) cost of
    one extra call, and keeps icu_columns correct unconditionally
    rather than only for the names-free case.
    """
    c_icu_text = _pack_text_entries(icu)
    c_resolved = (ctypes.c_int * len(icu))()
    lib.bifpy_resolve_icu(
        c_icu_text, ctypes.c_int(len(icu)),
        ctypes.c_int(parnames_count), c_parnames_indices, c_parnames_text,
        c_resolved,
    )
    return list(c_resolved)


RESOLVED_ICU_FILENAME = "bifpy_resolved_icu.txt"
"""Where run()/restart() write icu's own resolved, real integer PAR
indices (see _write_resolved_icu) - bifpy.auto._process reads this
back after the subprocess exits, to build name-based access on the
returned ContinuationResult (see bifpy.auto._process._apply_names).
Resolving a name against parnames can only safely happen inside this
module's own dedicated subprocess (see this module's own docstring for
why Auto-07p can terminate its whole host process on an unrecoverable
NAMEIDX failure) - this file is how that already-computed result
crosses back out to the parent process, the same way every other
result already does (fort.7/8/9, not a return value or pipe)."""


def _write_resolved_icu(resolved_icu):
    """Writes resolved_icu (see _resolve_icu) to RESOLVED_ICU_FILENAME
    in the current working directory - already the run's own dedicated
    output directory by the time run()/restart() call this (see
    bifpy.auto._process._run_in_subprocess/_run_restart_in_subprocess,
    both os.chdir(output_dir) before calling into this module)."""
    with open(RESOLVED_ICU_FILENAME, "w") as handle:
        handle.write(",".join(str(index) for index in resolved_icu))


def _flatten_stop(stop):
    """Converts stop (a list of Auto-07p's own STOP-format strings,
    e.g. ["HB3", "UZ3"] - already validated by
    bifpy.auto._process._check_stop_entries, so not re-validated here)
    into the (count, indices, values) shape bifpy_capi.f90's own
    bifpy_run/bifpy_restart take, padded to at least one element the
    same way _flatten_uzr's own return is (see its own docstring for
    why - the same zero-length-array crash applies here). Unlike every
    other flattener above, values here are int, not double - a stop
    entry's own trailing number is always a whole occurrence count,
    never a real value.

    indices are not the entry's own type-code string (raw strings are
    not marshalled across this boundary at all - see
    bifpy.auto._capi.STOP_TYPE_INDICES's own docstring for why) but the
    matching ATYPES index/indices bifpy_capi.f90's own populate_ac_stop
    uses to look the string back up on the Fortran side. A "BP"/"LP"
    entry expands into two (index, value) pairs, one per index
    STOP_TYPE_INDICES maps it to - see that constant's own docstring
    for why (Auto-07p's own INITSTOPCNTS, auto/src/support.f90, does
    the same thing).
    """
    indices = []
    values = []
    for entry in stop or ():
        code, count_text = _capi.STOP_ENTRY_PATTERN.match(entry).groups()
        count = int(count_text)
        for nty_index in _capi.STOP_TYPE_INDICES[code]:
            indices.append(nty_index)
            values.append(count)

    count = len(indices)
    c_indices = (ctypes.c_int * max(count, 1))(*indices)
    c_values = (ctypes.c_int * max(count, 1))(*values)
    return count, c_indices, c_values


def _flatten_sp(sp):
    """Converts sp (a list of Auto-07p's own SP-format strings, e.g.
    ["LP0", "HB3"] or ["LP"] - already validated by
    bifpy.auto._process._check_sp_entries, so not re-validated here)
    into the same (count, indices, values) shape _flatten_stop's own
    return is, with one difference: an entry whose own trailing count
    was omitted entirely (e.g. "LP", meaning "turn detection on, no
    stop condition") is flattened to bifpy.auto._capi.SP_NO_COUNT
    rather than a real count - see that constant's own docstring for
    why -1 can never collide with a real, explicit count (0 or a
    positive n) and how auto/capi/bifpy_capi.f90's own populate_ac_sp
    tells the two apart.

    See _flatten_stop's own docstring for why indices are ATYPES
    index/indices rather than raw strings, and why a "BP"/"LP" entry
    expands into two (index, value) pairs.
    """
    indices = []
    values = []
    for entry in sp or ():
        code, count_text = _capi.SP_ENTRY_PATTERN.match(entry).groups()
        count = _capi.SP_NO_COUNT if count_text is None else int(count_text)
        for nty_index in _capi.STOP_TYPE_INDICES[code]:
            indices.append(nty_index)
            values.append(count)

    count = len(indices)
    c_indices = (ctypes.c_int * max(count, 1))(*indices)
    c_values = (ctypes.c_int * max(count, 1))(*values)
    return count, c_indices, c_values


def run(func, stpnt, settings, icu, pvls=None, bcnd=None, icnd=None, fopt=None, uzr=None,
        ifixed=None, ipsi=None, irev=None, use_dat=False, jac=None, bcnd_jac=None, icnd_jac=None, fopt_jac=None,
        thl=None, thu=None, uzstop=None, stop=None, sp=None, parnames=None, unames=None):
    """Runs one Auto-07p continuation in the current process and
    current working directory, using Auto-07p's normal output files
    (fort.7, fort.8, fort.9). Must only be called inside a subprocess
    dedicated to this one run - see bifpy.auto._process.run.

    func and stpnt are required and follow the conventions documented
    in this module's docstring. settings is a dict with exactly the
    fields of bifpy.auto._capi.BifpySettings (in particular, settings["ips"]
    selects which kind of problem this is - see bifpy.auto._capi.IPS_*) -
    always complete by the time it reaches this function, since
    bifpy.auto._process.run (the only real caller - see above) has
    already merged in Auto-07p's own default for any field the
    original caller omitted before ever calling this one.
    icu is the list of parameter indices to continue in, the first
    being the active (primary) continuation parameter. Always
    1-based, matching Auto-07p's own PAR/ICP numbering directly (not
    an index into any 0-based, model-relative list of just this
    model's own parameters) - see the CONVENTION comment at the top
    of bifpy.auto._capi's reserved-index constants for why, and subtract 1
    from any entry to index parameters/state/all_parameters with it
    directly. Each entry may also be a str name already registered via
    parnames below (or Auto-07p's own special "PERIOD" fallback - see
    NAMEIDX, auto/src/support.f90) in place of an int - resolved via
    Auto-07p's own real NAMEIDX (auto/capi/bifpy_capi.f90's
    bifpy_resolve_icu), never a separate bifpy-side implementation.

    parnames/unames are Auto-07p's own parnames/unames AUTO-constants
    (see the manual's "Parameter Names" section): optional dicts of
    {index: name}, 1-based, matching Auto-07p's own PAR(*)/U(*)
    numbering directly (parnames indexes PAR, unames indexes U - the
    same convention thu's own state_index already uses, below). Once
    given, that name may be used in place of the matching number
    anywhere else here that accepts an index - icu, uzr, uzstop, thl,
    thu - exactly as in a real Auto-07p c.* file. None (the default,
    for both) means no names are registered, matching Auto-07p's own
    parnames={}/unames={} defaults - every index must then be a plain
    int, as before these parameters existed.

    bcnd/icnd are only meaningful for a general boundary value problem
    (settings["ips"] == bifpy.auto._capi.IPS_GENERAL_BVP) with
    settings["nbc"]/settings["nint"] greater than 0 respectively - see
    this module's own docstring for their conventions. fopt is only
    meaningful for an optimization problem (settings["ips"] ==
    bifpy.auto._capi.IPS_OPTIMIZATION) - also see this module's own
    docstring. Any of the three left as None (Auto-07p never calls it)
    otherwise.

    uzr is Auto-07p's own UZR AUTO-constant (see the manual's
    "Description of AUTO-Constants", section "UZR"): an optional dict
    of {parameter_index: target_value} or {parameter_index:
    [target_value, ...]}, causing Auto-07p to write a labeled point
    (bifpy.results.PointType.USER_SPECIFIED_VALUE) whenever that
    parameter crosses one of the given values during the run. A
    negative parameter_index additionally stops the run at that point
    (still the same PointType - Auto-07p reports both cases
    identically; only whether the run actually continues past it
    differs) - the manual's own "preceded
    by a minus sign" convention. parameter_index may also be a str
    name already registered via parnames above (see icu's own
    docstring above for how names resolve) - prepend "-" to the name
    itself for the same "stop here" effect a negative int gives (e.g.
    {"-alpha": 6.0}). None (the default) means no such
    points are looked for at all, matching Auto-07p's own UZR={}
    default.

    uzstop is Auto-07p's own separate UZSTOP AUTO-constant (see the
    manual's "Description of AUTO-Constants", section "UZSTOP"): the
    same {parameter_index: target_value_or_values} convention as uzr's
    own (including str names), but every entry always stops the run
    when reached - the
    manual's own words, "specifies parameter values in the same way as
    UZR... but the computation will always terminate." Mechanically
    identical to writing the same entries into uzr with a negative
    parameter_index (or a "-"-prefixed name):
    auto/src/support.f90's INIT3 builds UZSTOP's
    effect by appending to the exact same internal IUZ/VUZ arrays UZR
    uses, with the index forced negative - uzstop exists as its own
    parameter purely so a real Auto-07p demo's own UZSTOP={...}
    translates directly, with no sign-convention translation needed
    (do not prepend "-" to a name given via uzstop yourself - this
    function always does that for you, the same way it always negates
    a plain int). None (the default) means no such
    points are looked for at all, matching Auto-07p's own UZSTOP={}
    default; uzr and uzstop may both be given at once (their entries
    are simply combined, uzstop's own always negated - see
    _flatten_uzr's own docstring).

    ifixed/ipsi/irev are only meaningful for HomCont (settings["ips"] ==
    bifpy.auto._capi.IPS_HOMCONT) - Auto-07p's own IFIXED/IPSI/IREV
    AUTO-constants (see the manual's HomCont chapter): optional lists
    of integers. ifixed names extra test-function indices
    (auto/src/homcont.f90's own PSIHO test functions) to hold fixed
    during the continuation (e.g. ifixed=[15] fixes psi_15=0); ipsi
    activates the corresponding test functions for monitoring/
    detection without fixing them. irev is different in kind from the
    other two - not a list of test-function indices but one entry per
    *state variable* (so len(irev) must equal settings["ndim"] whenever
    it is given at all), each 0 or nonzero, marking that component's
    own parity under the model's own reversor symmetry R (a real
    demo's own IREV AUTO-constant, e.g. IREV=[0,1,0,1] for a fourth-
    order reversible ODE whose own even-indexed state components are
    the ones R negates) - giving it at all also sets Auto-07p's own
    NREV to 1 (auto/src/homcont.f90's own INSTRHO does this
    automatically the same way supplying ifixed/ipsi at all implies a
    nonzero NFIXED/NPSI), enabling the reduced, symmetric boundary
    conditions HomCont's own reversible-system continuation uses
    instead of the ordinary ones. None (the default, for all three)
    means none of them are used, matching Auto-07p's own
    IFIXED=[]/IPSI=[]/IREV=[] defaults (an omitted IREV in a real c.*
    file leaves NREV at its own default of 0, ordinary, non-reversible
    HomCont).

    jac/bcnd_jac/icnd_jac/fopt_jac supply analytic derivatives for
    func/bcnd/icnd/fopt respectively, following the conventions
    documented in this module's own docstring - only meaningful (and
    only ever called) when settings["jac"] is 1 or -1, matching
    Auto-07p's own JAC AUTO-constant (0, the default, uses finite
    differencing throughout, as every run before this parameter existed
    did). None (the default, for all four) means no analytic
    derivatives are available, matching settings["jac"]=0.

    thl/thu are Auto-07p's own THL/THU AUTO-constants (see the
    manual's "Description of AUTO-Constants", sections "THL"/"THU"):
    optional dicts overriding the weight given to individual
    parameters/state variables respectively in the pseudo-arclength
    stepsize metric (every entry defaults to a weight of 1.0; an entry
    here overrides just that one). thl is {parameter_index: weight} -
    for example, thl={bifpy.auto._capi.PERIOD_INDEX: 0.0}, the manual's own
    recommended setting for periodic-orbit continuation, to keep a
    periodic orbit's own period from dominating the stepsize metric
    and limiting how large a step can be taken near an orbit of
    infinite period. thu is {state_index: weight}, 1-based, matching
    Auto-07p's own U(*) numbering directly (auto/src/support.f90's own
    INIT3 resolves a THU entry via NAMEIDX against unames and uses the
    result to index THU(1:NDIM) directly - the same 1-based convention
    unames itself already uses above, not the 0-based convention every
    other bifpy.results state-indexed field uses). Either dict's own
    key may also be a str name already registered via parnames/unames
    respectively above (see icu's own docstring above for how names
    resolve). None (the default, for
    both) means every weight stays at Auto-07p's own default of 1.0,
    matching Auto-07p's own THL={}/THU={} defaults - unlike the real
    Auto-07p Python CLUI, which silently applies thl={11: 0.0} of its
    own accord for periodic-orbit continuation unless overridden, this
    module never applies a default a caller did not ask for (matching
    every other AUTO-constant here) - pass it explicitly for the same
    effect.

    stop is Auto-07p's own STOP AUTO-constant (see the manual's
    "Diagram Limits" chapter, "STOP" section): a list of strings, each
    a fixed type code immediately followed by a whole number, e.g.
    stop=["HB3", "UZ3"] - stop as soon as the 3rd Hopf bifurcation or
    3rd user-defined point (whichever comes first) is reached, exactly
    matching a real c.* file's own STOP syntax verbatim. Already
    validated by bifpy.auto._process._check_stop_entries by the time it
    reaches this function - see its own docstring for the checks
    applied and bifpy.auto._capi.STOP_TYPE_INDICES for the valid type
    codes. None (the default) means no stopping conditions beyond
    whatever nmx/rl0/rl1/a0/a1 already provide, matching Auto-07p's own
    STOP=[] default.

    sp is Auto-07p's own SP AUTO-constant (see the manual's
    "Computation Constants" chapter, "SP" section) - a list of
    strings, each a fixed type code, optionally followed by a whole
    number, e.g. sp=["LP0", "HB3"]: turn off detection of folds, and
    turn on detection of Hopf bifurcations while stopping at the 3rd
    one found. Unlike stop above, a bare type code with no trailing
    number (e.g. sp=["LP"]) is meaningful on its own - it turns
    detection of that type on, with no stop condition attached (the
    manual's own wording: "if this number is missing then the
    detection is turned on"); an explicit trailing 0 (e.g. "LP0")
    turns detection off instead, overriding whatever ilp/isp would
    otherwise select for that type. SP predates STOP in Auto-07p's own
    history and is kept only for backwards compatibility (see
    auto/src/support.f90's own INITSTOPCNTS, whose comment says so
    directly) - STOP is the preferred way to add a pure stop condition
    that leaves detection itself alone. Already validated by
    bifpy.auto._process._check_sp_entries by the time it reaches this
    function - see its own docstring for the checks applied and
    bifpy.auto._capi.STOP_TYPE_INDICES for the valid type codes. None
    (the default) means no SP entries at all, matching Auto-07p's own
    SP=[] default (detection then follows ilp/isp alone).

    use_dat is only meaningful for IPS_GENERAL_BVP or IPS_HOMCONT (the
    only two problem types whose own cold-start routine reads Auto-07p's
    "dat" AUTO-constant - see bifpy_run's own comment in
    auto/capi/bifpy_capi.f90). If True, the caller must already have
    written a starting-orbit data file named "bifpy.dat" into the
    current working directory (see bifpy.auto._parsing.write_dat_file) -
    stpnt is still called as usual (for parameter values; whatever
    state it computes is discarded in favor of the file's own data,
    Auto-07p's own real behavior, not bifpy's). False (the default)
    means stpnt alone supplies the whole starting orbit, as for every
    problem type before this one. bifpy.auto._process.run is
    the only caller that should ever need this directly - it decides
    use_dat and writes the file itself from its own dat= parameter,
    in the parent process, before this function's own subprocess ever
    starts (see its docstring).

    Raises RuntimeError if libbifpy.so itself reports that it could
    not perform the run - in practice, this should not happen, since
    bifpy.auto._process.run validates settings["ips"] before
    ever starting the subprocess that calls this function.
    """
    # Auto-07p's own general boundary value problem machinery can call
    # a Python callback (func, via FUNI's own jac=0 finite-difference
    # fallback) extremely deeply nested and extremely often -
    # branch-point-of-BVP locus continuation (auto/src/toolboxbv.f90's
    # FIBBP/ICBBP, Dercole's own BPCONT algorithm) is dense enough to
    # trigger a real CPython bug: its own cyclic garbage collector,
    # invoked opportunistically mid-bytecode (_Py_HandlePending) while
    # a ctypes callback is executing many stack frames deep inside
    # Fortran, corrupts the Python heap and crashes (SIGSEGV, inside
    # the GC's own object graph traversal - unrelated to any Auto-07p
    # or bifpy numerical bug). Disabling the GC for this process's own
    # lifetime is a safe fix, not a workaround with a downside: this
    # function is only ever called inside a short-lived subprocess
    # dedicated to exactly one Auto-07p run (see this module's own
    # docstring) - whatever circular references would have been
    # collected are freed when that process exits regardless.
    gc.disable()

    lib = _capi.load_library()

    parnames_count, c_parnames_indices, c_parnames_text = _flatten_names(parnames)
    unames_count, c_unames_indices, c_unames_text = _flatten_names(unames)
    # Resolved before any trampoline is built - see _resolve_icu's own
    # docstring for why this must happen this early, and always (not
    # only when icu actually contains a name).
    resolved_icu = _resolve_icu(lib, icu, parnames_count, c_parnames_indices, c_parnames_text)
    _write_resolved_icu(resolved_icu)

    # These trampolines must stay alive (referenced by a live Python
    # variable) for as long as Fortran might call them, i.e. for the
    # duration of the lib.bifpy_run() call below - a garbage collected
    # CFUNCTYPE instance leaves a dangling function pointer behind.
    func_cb = _make_func_trampoline(func, resolved_icu, settings["npar"], jac=jac)
    stpnt_cb = _make_stpnt_trampoline(stpnt)
    pvls_cb = _make_pvls_trampoline(
        pvls or (lambda state, parameters, extras: None),
        settings["ips"], settings["ntst"], settings["ncol"], lib,
    )
    bcnd_cb = _make_bcnd_trampoline(bcnd, resolved_icu, settings["npar"], bcnd_jac=bcnd_jac) if bcnd is not None else None
    icnd_cb = _make_icnd_trampoline(icnd, resolved_icu, settings["npar"], icnd_jac=icnd_jac) if icnd is not None else None
    fopt_cb = _make_fopt_trampoline(fopt, resolved_icu, settings["npar"], fopt_jac=fopt_jac) if fopt is not None else None

    user = _capi.UserFunctionList.in_dll(lib, "user")
    user.func = ctypes.cast(func_cb, ctypes.c_void_p)
    user.stpnt = ctypes.cast(stpnt_cb, ctypes.c_void_p)
    user.pvls = ctypes.cast(pvls_cb, ctypes.c_void_p)
    user.bcnd = ctypes.cast(bcnd_cb, ctypes.c_void_p) if bcnd_cb is not None else None
    user.icnd = ctypes.cast(icnd_cb, ctypes.c_void_p) if icnd_cb is not None else None
    user.fopt = ctypes.cast(fopt_cb, ctypes.c_void_p) if fopt_cb is not None else None
    user.uses_fortran = 0

    # nicu is never taken from settings - matching Auto-07p's own real
    # driver exactly (auto/src/main.f90's own "AP%NICP=SIZE(ICU)"),
    # which has no user-settable NICP AUTO-constant at all. A
    # caller-supplied settings["nicu"] that disagreed with icu's own
    # length used to reach Fortran as-is (bifpy_capi.f90's own
    # icu_text(13, settings%nicu) then reads too few/many entries) -
    # a real, previously-shipped bug (see
    # examples/auto/torus_bifurcation_electronic_oscillator.py's own
    # module docstring), not a hypothetical one.
    c_settings = _capi.BifpySettings(**settings, nicu=len(icu), use_dat=1 if use_dat else 0)
    c_icu_text = _pack_text_entries(icu)
    uzr_count, c_uzr_indices_text, c_uzr_values = _flatten_uzr(uzr, uzstop)
    ifixed_count, c_ifixed_values = _flatten_int_list(ifixed)
    ipsi_count, c_ipsi_values = _flatten_int_list(ipsi)
    irev_count, c_irev_values = _flatten_int_list(irev)
    thl_count, c_thl_indices_text, c_thl_values = _flatten_index_value_dict(thl)
    thu_count, c_thu_indices_text, c_thu_values = _flatten_index_value_dict(thu)
    stop_count, c_stop_indices, c_stop_values = _flatten_stop(stop)
    sp_count, c_sp_indices, c_sp_values = _flatten_sp(sp)
    status = ctypes.c_int()

    lib.bifpy_run(
        ctypes.byref(c_settings), c_icu_text,
        ctypes.c_int(uzr_count), c_uzr_indices_text, c_uzr_values,
        ctypes.c_int(ifixed_count), c_ifixed_values,
        ctypes.c_int(ipsi_count), c_ipsi_values,
        ctypes.c_int(irev_count), c_irev_values,
        ctypes.c_int(thl_count), c_thl_indices_text, c_thl_values,
        ctypes.c_int(thu_count), c_thu_indices_text, c_thu_values,
        ctypes.c_int(stop_count), c_stop_indices, c_stop_values,
        ctypes.c_int(sp_count), c_sp_indices, c_sp_values,
        ctypes.c_int(parnames_count), c_parnames_indices, c_parnames_text,
        ctypes.c_int(unames_count), c_unames_indices, c_unames_text,
        ctypes.byref(status),
    )

    if status.value != 0:
        raise RuntimeError(
            f"libbifpy.so's bifpy_run reported failure (status={status.value}) "
            f"without going through Auto-07p's own AUTOSTOP error path. This "
            f'most likely means settings["ips"]={settings["ips"]!r} is not a '
            "problem type bifpy's Fortran shim implements yet."
        )


def restart(func, settings, icu, irs, isw, stpnt=None, pvls=None, bcnd=None, icnd=None, fopt=None,
            uzr=None, ifixed=None, ipsi=None, irev=None, jac=None, bcnd_jac=None, icnd_jac=None, fopt_jac=None,
            thl=None, thu=None, uzstop=None, stop=None, sp=None, parnames=None, unames=None, ty=None):
    """Restarts one Auto-07p continuation in the current process and
    current working directory from a point a previous run already
    found (Auto-07p's own "IRS" restart mechanism), rather than
    starting cold from a stpnt callback - see run() above for that.
    Must only be called inside a subprocess dedicated to this one run
    - see bifpy.auto._process.restart, the only caller that
    should ever need this function directly.

    func is required and follows the same convention as run()'s.

    stpnt is optional and, for most restarts, genuinely never called:
    Auto-07p reads the starting point back from a restart file (fort.3
    in the current working directory, which the caller must already
    have written - see bifpy.auto._parsing.write_restart_record) instead.
    But there is one real exception (auto/src/io.f90's own READLB:
    "IF(NDM>NDMRD) THEN ! system is extended; call STPNT for
    extension"): when a restart's own target system has a genuinely
    larger state dimension than the point being restarted from (for
    example, IPS_PARABOLIC_WAVE_TRAIN's own doubled (u, du/dxi) wave-
    ODE state, restarting from an IPS_PARABOLIC_WAVES equilibrium's
    plain, undoubled one via ISW_HOPF_TO_PERIODIC_ORBIT), Auto-07p
    calls STPNT itself to fill in exactly the new, extra state
    components: it zero-fills the extension first
    (UX(NDMRD+1:NDM)=0.d0), calls STPNT(NDM, UX, P, 0d0), then keeps
    only U(NDMRD+1:NDM)=UX(NDMRD+1:NDM) - any changes STPNT makes to
    parameters (P) are silently discarded (P is a local copy,
    deallocated right after, never copied back into the real PAR
    array), and even components of U that STPNT is passed are only
    read back for the newly-extended range. This means an ordinary
    cold-start stpnt callback (the exact same one run() uses,
    including whatever it sets for state/parameters as a whole, not
    written with restart-extension in mind at all) is always safe to
    pass here too - real Auto-07p's own convention already protects
    the restart's own genuine data from being clobbered, the same way
    a real demo's own STPNT routine (e.g. auto-07p's own "wav" demo)
    needs no special-casing for this. Only omit it when READLB's own
    condition above genuinely does not apply - passing None when it
    does apply crashes with a SIGSEGV on a NULL stpnt pointer, since
    Auto-07p's own dispatch calls it regardless of what bifpy passed.

    settings and icu follow the same convention as run()'s. irs is the
    label to restart from (must match a label already present in
    fort.3). isw selects what kind of restart Auto-07p performs (see
    bifpy.auto._capi.ISW_SPECIAL_POINT_LOCUS for the most common case).

    uzr/uzstop/ifixed/ipsi/irev follow the same conventions as run()'s own.

    parnames/unames follow the same convention as run()'s own.

    jac/bcnd_jac/icnd_jac/fopt_jac follow the same convention as run()'s
    own.

    thl/thu follow the same convention as run()'s own.

    stop/sp follow the same conventions as run()'s own.

    ty, when given, is Auto-07p's own real "TY" AUTO-constant string
    (e.g. "HB5") - see bifpy.auto._process.restart's own docstring for
    what it does and when it matters.

    Raises RuntimeError if libbifpy.so itself reports that it could
    not perform the run for a reason other than Auto-07p's own
    AUTOSTOP error path (in practice, this should not happen, since
    bifpy.auto._process.restart validates settings["ips"]
    itself before ever starting the subprocess that calls this
    function).
    """
    # See run()'s own identical call for why - fixes a real CPython
    # GC-reentrancy crash triggered by branch-point-of-BVP locus
    # continuation's own very high callback volume, safe here for the
    # same reason (a short-lived, single-run subprocess).
    gc.disable()

    lib = _capi.load_library()

    parnames_count, c_parnames_indices, c_parnames_text = _flatten_names(parnames)
    unames_count, c_unames_indices, c_unames_text = _flatten_names(unames)
    # Resolved before any trampoline is built - see _resolve_icu's own
    # docstring for why this must happen this early, and always (not
    # only when icu actually contains a name).
    resolved_icu = _resolve_icu(lib, icu, parnames_count, c_parnames_indices, c_parnames_text)
    _write_resolved_icu(resolved_icu)

    func_cb = _make_func_trampoline(func, resolved_icu, settings["npar"], jac=jac)
    pvls_cb = _make_pvls_trampoline(
        pvls or (lambda state, parameters, extras: None),
        settings["ips"], settings["ntst"], settings["ncol"], lib,
    )
    bcnd_cb = _make_bcnd_trampoline(bcnd, resolved_icu, settings["npar"], bcnd_jac=bcnd_jac) if bcnd is not None else None
    icnd_cb = _make_icnd_trampoline(icnd, resolved_icu, settings["npar"], icnd_jac=icnd_jac) if icnd is not None else None
    fopt_cb = _make_fopt_trampoline(fopt, resolved_icu, settings["npar"], fopt_jac=fopt_jac) if fopt is not None else None

    stpnt_cb = _make_stpnt_trampoline(stpnt) if stpnt is not None else None

    user = _capi.UserFunctionList.in_dll(lib, "user")
    user.func = ctypes.cast(func_cb, ctypes.c_void_p)
    # See this function's own docstring: null unless the caller passed
    # one, needed only for a restart whose own target system extends
    # the state dimension beyond what's in the restart file.
    user.stpnt = ctypes.cast(stpnt_cb, ctypes.c_void_p) if stpnt_cb is not None else None
    user.pvls = ctypes.cast(pvls_cb, ctypes.c_void_p)
    user.bcnd = ctypes.cast(bcnd_cb, ctypes.c_void_p) if bcnd_cb is not None else None
    user.icnd = ctypes.cast(icnd_cb, ctypes.c_void_p) if icnd_cb is not None else None
    user.fopt = ctypes.cast(fopt_cb, ctypes.c_void_p) if fopt_cb is not None else None
    user.uses_fortran = 0

    # nicu is never taken from settings - see run's own identical comment.
    c_settings = _capi.BifpySettings(**settings, nicu=len(icu))
    c_icu_text = _pack_text_entries(icu)
    has_ty = ty is not None
    c_ty_text = _pack_text_entries([ty] if has_ty else [])
    uzr_count, c_uzr_indices_text, c_uzr_values = _flatten_uzr(uzr, uzstop)
    ifixed_count, c_ifixed_values = _flatten_int_list(ifixed)
    ipsi_count, c_ipsi_values = _flatten_int_list(ipsi)
    irev_count, c_irev_values = _flatten_int_list(irev)
    thl_count, c_thl_indices_text, c_thl_values = _flatten_index_value_dict(thl)
    thu_count, c_thu_indices_text, c_thu_values = _flatten_index_value_dict(thu)
    stop_count, c_stop_indices, c_stop_values = _flatten_stop(stop)
    sp_count, c_sp_indices, c_sp_values = _flatten_sp(sp)
    status = ctypes.c_int()

    lib.bifpy_restart(
        ctypes.byref(c_settings), c_icu_text,
        ctypes.c_int(irs), ctypes.c_int(isw),
        ctypes.c_int(int(has_ty)), c_ty_text,
        ctypes.c_int(uzr_count), c_uzr_indices_text, c_uzr_values,
        ctypes.c_int(ifixed_count), c_ifixed_values,
        ctypes.c_int(ipsi_count), c_ipsi_values,
        ctypes.c_int(irev_count), c_irev_values,
        ctypes.c_int(thl_count), c_thl_indices_text, c_thl_values,
        ctypes.c_int(thu_count), c_thu_indices_text, c_thu_values,
        ctypes.c_int(stop_count), c_stop_indices, c_stop_values,
        ctypes.c_int(sp_count), c_sp_indices, c_sp_values,
        ctypes.c_int(parnames_count), c_parnames_indices, c_parnames_text,
        ctypes.c_int(unames_count), c_unames_indices, c_unames_text,
        ctypes.byref(status),
    )

    if status.value != 0:
        raise RuntimeError(
            f"libbifpy.so's bifpy_restart reported failure (status={status.value}) "
            f"without going through Auto-07p's own AUTOSTOP error path. This "
            f'most likely means settings["ips"]={settings["ips"]!r} is not a '
            "problem type bifpy's restart path implements yet."
        )
