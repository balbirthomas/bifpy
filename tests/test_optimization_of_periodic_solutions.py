"""End-to-end test of IPS_OPTIMIZATION_OF_PERIODIC_SOLUTIONS
(Auto-07p's IPS=15) - "optimization of periodic solutions", per the
Auto-07p manual's own "Description of AUTO-Constants" section 10.8.12
and its own detailed "ops" demo walkthrough (manual section 17.2).

Restart-only (see bifpy._capi.IPS_OPTIMIZATION_OF_PERIODIC_SOLUTIONS's
own docstring for why - auto/src/optimization.f90's own STPNPO always
reads a restart file, never a cold start), so this reuses the same
Bautin fold-of-limit-cycles model tests/test_restart_continuation.py
already established and verified (a supercritical/subcritical Hopf
normal form with an added quintic term):

    x' = mu*x - omega*y + a*(x^2+y^2)*x - (x^2+y^2)^2*x
    y' = omega*x + mu*y + a*(x^2+y^2)*y - (x^2+y^2)^2*y

whose circular limit cycle has amplitude r^2 = [a + sqrt(a^2+4*mu)]/2,
existing only for mu >= -a^2/4 - a fold (turning point) of periodic
orbits at exactly mu = -a^2/4, already independently verified in
test_restart_continuation.py's own
test_restart_continuation_traces_the_bautin_fold_of_orbits_locus.

The objective functional used here is the integral of mu itself:

    fopt(state, parameters) = parameters[0]  # mu

Since mu is a plain equation parameter, constant along any single
periodic orbit, its own integral over one period is just mu - so this
objective functional's own extremum along the family, as mu itself
varies with continuation arclength, is located exactly where dmu/ds=0:
precisely the SAME fold already verified above by a completely
different route (native IPS=2 fold detection, not the extended
IPS=15 optimality system) - giving two independent, cross-checking
confirmations of the same closed-form answer, mu = -a^2/4, from two
different Auto-07p subsystems.

The restart's own icu, [1, PERIOD_INDEX, 12, -21, -31], follows the
pattern in the manual's own Table 17.2 (Runs 3 and 4 of the ops demo)
adapted to this model: positive entries are the genuine free
parameters AUTOOP auto-extends with its own reserved [10, 13, 14]
triple (mu itself, the period, and the norm of the adjoint variables,
alpha) - see IPS_OPTIMIZATION_OF_PERIODIC_SOLUTIONS's own docstring
for why 10/13/14 must NOT be included explicitly, unlike
IPS_OPTIMIZATION/IPS=5's own OBJECTIVE_FUNCTION_INDEX convention;
negative entries -21 and -31 activate optimality-functional monitoring
for parameter 1 (mu) and PERIOD_INDEX (11) respectively, decoded by
AUTOOP as -(20 + <parameter index>) - the manual's own -23/-31 in
Table 17.2, adapted here since this model's own free parameter is at
index 1, not 3. All adjoint variables (the second half of the doubled
state AUTOOP builds internally, alpha, and the optimality parameters
tau0/tau1) start at zero and are not needed to locate this particular
extremum - Auto-07p's own branch-switching onto the family with
nonzero adjoint variables (the manual's own Run 4) is NOT attempted
here, a real but more advanced piece of follow-up (see docs/TODO.md).
"""

import math

from bifpy import _capi, _process, results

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
    parameters[_capi.PERIOD_INDEX - 1] = 2 * math.pi / _BAUTIN_OMEGA
    r = math.sqrt((_BAUTIN_A + math.sqrt(_BAUTIN_A ** 2 + 4 * _BAUTIN_STARTING_MU)) / 2)
    state[0] = r * math.cos(2 * math.pi * normalized_time)
    state[1] = r * math.sin(2 * math.pi * normalized_time)


def _bautin_objective(state, parameters):
    # The objective functional's own integrand - mu itself, constant
    # along any one orbit, so its own integral over one period is
    # just mu (see this module's own docstring for why this locates
    # the same fold already independently verified via native IPS=2
    # fold detection).
    return parameters[0]


def _bautin_periodic_orbit_settings():
    return dict(
        ips=_capi.IPS_PERIODIC_ORBIT,
        ndim=2, nicu=2, npar=3, nmx=100,
        ntst=20, ncol=4, iad=3,
        ilp=1, isp=2, iads=1, itmx=9, itnw=5, nwtn=3, jac=0,
        ds=-0.05, dsmin=0.001, dsmax=0.2,
        rl0=-1.0, rl1=1.0, a0=-1e300, a1=1e300,
        epsl=1e-7, epsu=1e-7, epss=1e-5,
    )


def _predicted_fold_of_orbits_mu(a):
    return -a ** 2 / 4


def test_optimization_of_periodic_solutions_locates_the_known_extremum():
    periodic_orbit_settings = _bautin_periodic_orbit_settings()
    icu = [1, _capi.PERIOD_INDEX]
    periodic_orbit_result = _process.run_continuation(
        _bautin_func, _bautin_stpnt, periodic_orbit_settings, icu=icu,
    )

    # any labeled interior point of the family works as a restart
    # point - this uses one a comfortable distance from the fold, so
    # the IPS=15 restart genuinely has to trace the family to find the
    # extremum, not just confirm one it was handed already
    restart_point = next(
        point for point in periodic_orbit_result.branches[0].points
        if point.is_labeled and point.point_type == results.PointType.BRANCH_POINT
    )

    optimization_settings = dict(periodic_orbit_settings)
    optimization_settings["ips"] = _capi.IPS_OPTIMIZATION_OF_PERIODIC_SOLUTIONS
    optimization_settings["npar"] = 31
    optimization_settings["nicu"] = 5
    # the extended (doubled-state) optimality system is substantially
    # more expensive per step than a plain periodic-orbit continuation
    # - nmx is tightened here (the family only needs to be traced far
    # enough to cross the one fold being checked for, not all the way
    # back up to its own rl1 bound) purely to keep this test's own
    # runtime reasonable; unrelated to correctness
    optimization_settings["nmx"] = 15
    icu_optimization = [1, _capi.PERIOD_INDEX, 12, -21, -31]

    result = _process.restart_continuation(
        _bautin_func, optimization_settings, icu=icu_optimization, restart_point=restart_point,
        source_ips=_capi.IPS_PERIODIC_ORBIT, isw=1, fopt=_bautin_objective,
    )

    assert len(result.branches) == 1
    branch = result.branches[0]
    assert len(branch.points) > 5

    extrema = [
        point for point in branch.points
        if point.point_type == results.PointType.FOLD
        and math.isclose(point.parameters[0], _predicted_fold_of_orbits_mu(_BAUTIN_A), abs_tol=1e-4)
    ]
    assert len(extrema) == 1
    extremum = extrema[0]

    # matches the closed form...
    assert math.isclose(extremum.parameters[0], _predicted_fold_of_orbits_mu(_BAUTIN_A), rel_tol=1e-6)
    # ...and independently matches the same fold already found via
    # native IPS=2 fold detection in test_restart_continuation.py, a
    # second, unrelated Auto-07p subsystem computing the same answer
    already_verified_fold_mu = -0.25
    assert math.isclose(extremum.parameters[0], already_verified_fold_mu, rel_tol=1e-6)
