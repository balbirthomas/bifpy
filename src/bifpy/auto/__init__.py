"""bifpy's Auto API: full access to Auto-07p's continuation and
bifurcation analysis capabilities from Python, intended for a user who
already knows Auto-07p (or wants to) and wants direct, unabridged
access to what it can do.

This bifpy.auto namespace mirrors Auto-07p's own settings, conventions
and terminology closely (its docstrings cross-reference Auto-07p's own
manual throughout) - meant for a user who already thinks in terms of
Auto-07p's own AUTO-constants (`NDIM`, `ICP`, `ISW`, ...).

Two entry points drive every continuation:

    run(func, stpnt, settings, icu, pvls=None)
        A cold start: continues a family of solutions starting from a
        user-supplied initial guess (stpnt).

    restart(func, settings, icu, restart_point, isw=..., pvls=None, source_ips=None)
        Resumes from a point a previous run already found (Auto-07p's
        own "IRS" restart mechanism) - for example, continuing the
        *locus* of a fold in two parameters, or branch-switching from
        a Hopf bifurcation onto the periodic orbits bifurcating from
        it.

Both return a ContinuationResult: a tuple of SolutionBranch objects,
each holding the SolutionPoints Auto-07p computed. See each class's
own docstring for the full data model.

Both also accept transpile=True: compiles func/stpnt/bcnd/icnd/fopt
(and jac/bcnd_jac/icnd_jac/fopt_jac) straight to a real, standalone
Auto-07p executable via symbolic tracing, instead of interpreting them
through the ctypes callback path used by default - typically far
faster for a model whose own residual evaluation dominates run time.
AUTO_JACOBIAN, this same native-execution path's own way to get an
exact analytic Jacobian with no jac/bcnd_jac/icnd_jac/fopt_jac
callback of your own to write, is a capability unique to it (the
interpreted path always requires an explicit callable there). See
run's own docstring for the full detail - what transpile=True
requires, what it does and does not support, and AUTO_JACOBIAN's own
docstring for the Jacobian feature specifically.

A convention worth knowing up front: icu (and every ``*_INDEX``
constant this module exports, e.g. PERIOD_INDEX, OBJECTIVE_FUNCTION_INDEX) is
always a 1-based index into Auto-07p's own PAR array, matching the
Auto-07p manual's own numbering directly - unlike parameters/state/
all_parameters themselves, which are plain, 0-based Python lists (so
parameters[PERIOD_INDEX - 1], not parameters[PERIOD_INDEX]). See the
CONVENTION comment atop bifpy.auto._capi's reserved-index constants
for why this is deliberate rather than an inconsistency.

Example: continuing the algebraic equation f(u, p) = u**2 - p = 0 in p::

    from bifpy import auto

    def equation(state, parameters):
        return [state[0] ** 2 - parameters[0]]

    def starting_point(state, parameters, normalized_time):
        state[0] = 1.0
        parameters[0] = 1.0

    settings = dict(
        ips=auto.IPS_ALGEBRAIC_SYSTEM,
        ndim=1, npar=1, nmx=100,
        ntst=20, ncol=4, iad=3,
        ilp=1, isp=2, iads=1, itmx=9, itnw=5, nwtn=3, jac=0,
        ds=0.1, dsmin=0.001, dsmax=0.5,
        rl0=0.0, rl1=10.0, a0=-1e300, a1=1e300,
        epsl=1e-7, epsu=1e-7, epss=1e-5,
    )
    result = auto.run(equation, starting_point, settings, icu=[1])
    for point in result.branches[0].points:
        print(point.parameters[0], point.state[0])

See examples/auto/ for a complete, richly-documented example for every
kind of continuation bifpy supports - one Python example per Auto-07p
demo, by design (see examples/auto/README.md for the correspondence).
"""

from bifpy.auto._capi import (
    HOMCONT_EQUILIBRIUM_STATE_INDEX,
    HOMCONT_ORBIT_LENGTH_INDEX,
    IPS_ALGEBRAIC_SYSTEM,
    IPS_EQUILIBRIUM,
    IPS_GENERAL_BVP,
    IPS_GENERAL_BVP_WITH_FLOQUET_MULTIPLIERS,
    IPS_HOMCONT,
    IPS_MAP,
    IPS_OPTIMIZATION,
    IPS_OPTIMIZATION_OF_PERIODIC_SOLUTIONS,
    IPS_PARABOLIC_STATIONARY_STATE,
    IPS_PARABOLIC_TIME_EVOLUTION,
    IPS_PARABOLIC_TIME_EVOLUTION_PERIODIC,
    IPS_PARABOLIC_WAVE_TRAIN,
    IPS_PARABOLIC_WAVES,
    IPS_PERIODIC_ORBIT,
    IPS_TIME_INTEGRATION,
    ISW_HOPF_TO_PERIODIC_ORBIT,
    ISW_SPECIAL_POINT_LOCUS,
    MAP_ITERATION_COUNT_INDEX,
    OBJECTIVE_FUNCTION_INDEX,
    PARABOLIC_DOMAIN_LENGTH_INDEX,
    PARABOLIC_PREVIOUS_TIME_INDEX,
    PERIOD_INDEX,
    TIME_INDEX,
    WAVE_DIFFUSION_COEFFICIENT_INDEX,
    WAVE_SPEED_INDEX,
    WAVE_TRAIN_WAVELENGTH_INDEX,
)
from bifpy.auto._process import AutoError, restart, run
from bifpy.auto._transpile import AUTO_JACOBIAN, TranspileError
from bifpy.auto._worker import PvlsExtras
from bifpy.results import (
    BoundaryValueSolution,
    BoundaryValueSolutionTangent,
    ContinuationResult,
    HomoclinicOrbit,
    HomoclinicOrbitTangent,
    NamedValues,
    OptimalityOrbit,
    OptimalityOrbitTangent,
    PeriodicOrbit,
    PeriodicOrbitTangent,
    PointType,
    SolutionBranch,
    SolutionPoint,
    Stability,
    Tangent,
)

__all__ = [
    "AutoError",
    "run",
    "restart",
    "TranspileError",
    "AUTO_JACOBIAN",
    "IPS_ALGEBRAIC_SYSTEM",
    "IPS_EQUILIBRIUM",
    "IPS_MAP",
    "IPS_PERIODIC_ORBIT",
    "IPS_GENERAL_BVP",
    "IPS_GENERAL_BVP_WITH_FLOQUET_MULTIPLIERS",
    "IPS_TIME_INTEGRATION",
    "IPS_HOMCONT",
    "IPS_OPTIMIZATION",
    "IPS_OPTIMIZATION_OF_PERIODIC_SOLUTIONS",
    "IPS_PARABOLIC_WAVES",
    "IPS_PARABOLIC_WAVE_TRAIN",
    "IPS_PARABOLIC_TIME_EVOLUTION_PERIODIC",
    "IPS_PARABOLIC_TIME_EVOLUTION",
    "IPS_PARABOLIC_STATIONARY_STATE",
    "ISW_SPECIAL_POINT_LOCUS",
    "ISW_HOPF_TO_PERIODIC_ORBIT",
    "PERIOD_INDEX",
    "MAP_ITERATION_COUNT_INDEX",
    "TIME_INDEX",
    "HOMCONT_ORBIT_LENGTH_INDEX",
    "HOMCONT_EQUILIBRIUM_STATE_INDEX",
    "OBJECTIVE_FUNCTION_INDEX",
    "WAVE_SPEED_INDEX",
    "WAVE_DIFFUSION_COEFFICIENT_INDEX",
    "WAVE_TRAIN_WAVELENGTH_INDEX",
    "PARABOLIC_DOMAIN_LENGTH_INDEX",
    "PARABOLIC_PREVIOUS_TIME_INDEX",
    "PointType",
    "Stability",
    "NamedValues",
    "Tangent",
    "PeriodicOrbitTangent",
    "PeriodicOrbit",
    "HomoclinicOrbitTangent",
    "HomoclinicOrbit",
    "OptimalityOrbitTangent",
    "OptimalityOrbit",
    "BoundaryValueSolutionTangent",
    "BoundaryValueSolution",
    "SolutionPoint",
    "SolutionBranch",
    "ContinuationResult",
    "PvlsExtras",
]
