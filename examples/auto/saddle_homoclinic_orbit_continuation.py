"""Continuing a homoclinic orbit with bifpy's Auto Python API
(bifpy.auto).

This is a supplementary example - not a port of a specific Auto-07p
demo (see examples/auto/README.md for the full demo correspondence
table), though it exercises the same starting technique
(settings["istart"]=2, an explicit orbit guess supplied via stpnt,
with settings["iequib"]=0, the equilibrium held fixed) as the real
kdv demo's own first run - the first bifpy example for IPS_HOMCONT,
Auto-07p's problem type for continuing homoclinic and heteroclinic
orbits.

A homoclinic orbit leaves a saddle equilibrium along its unstable
manifold and returns to the very same equilibrium along its stable
manifold, in the infinite-time limit in both directions - a trajectory
that takes infinitely long to leave and infinitely long to come back,
tracing out a single loop through phase space rather than a repeating
cycle (contrast with periodic_orbit_continuation.py, which does
repeat). Since a numerical mesh cannot span infinite time, Auto-07p
represents this by truncating to a long, finite interval - see
bifpy.results.HomoclinicOrbit's own docstring for exactly what that
means, and why it is not called a "period" the way
periodic_orbit_continuation.py's own orbit shape is.

The model is q1'' = mu*q1 - q1**2 (a classic textbook example - the
same energy-conserving "particle in a cubic potential well" structure
behind, for example, the Korteweg-de Vries equation's own solitary-
wave solutions), written below as a first-order system:

    q1' = q2
    q2' = mu*q1 - q1**2

The origin (q1, q2) = (0, 0) is a saddle equilibrium for any mu > 0
(its linearization has eigenvalues +sqrt(mu) and -sqrt(mu) - real, one
positive and one negative, the defining property of a saddle). Solving
this system's own energy integral, (1/2)*q2**2 = (mu/2)*q1**2 -
(1/3)*q1**3 (obtained by multiplying the equation of motion by q2 and
integrating, then fixing the constant of integration using the
boundary condition that the orbit approaches the origin as t goes to
both plus and minus infinity), with a sech**2 ansatz gives this
system's own homoclinic orbit in exact closed form:

    q1(t) = (3*mu/2) * sech(sqrt(mu)*t/2)**2

bifpy is never told this formula - only the equation of motion itself
- so recovering it, both as a good enough starting guess to converge
from and as the answer the converged orbit matches almost exactly
(bifpy is only ever given the model's own equations, not this
solution), is a genuine check that the whole system is working
correctly, matching the closed-form eigenvalues of the Hopf normal
form in equilibrium_continuation.py or the logistic map's exact
period-doubling threshold in logistic_map_period_doubling.py.

Run this example with:

    source .venv/bin/activate
    python examples/auto/saddle_homoclinic_orbit_continuation.py
"""

import math

from bifpy import auto

_MU = 1.0
_HALF_TRUNCATION_LENGTH = 10.0


def equation(state, parameters):
    """The right-hand side of the model's two equations, evaluated at
    the given state (containing q1 and q2) and parameters (containing
    mu, the truncated orbit's own length in time, and the fixed
    equilibrium's own coordinates - see starting_point below for why
    the latter two are here at all).
    """
    q1, q2 = state[0], state[1]
    mu = parameters[0]
    return [q2, mu * q1 - q1 ** 2]


def exact_orbit(mu, t):
    """This model's own closed-form homoclinic orbit (derived in this
    module's own docstring), evaluated at time t for growth rate mu -
    used both to seed bifpy's starting guess below and, in main(), to
    check the converged orbit against.
    """
    k = math.sqrt(mu) / 2
    sech_squared = 1.0 / math.cosh(k * t) ** 2
    q1 = 1.5 * mu * sech_squared
    q2 = -3 * mu * k * sech_squared * math.tanh(k * t)
    return q1, q2


def starting_point(state, parameters, normalized_time):
    """Sets bifpy's starting guess for the truncated orbit: the exact
    closed-form solution itself (see exact_orbit above), sampled at
    normalized_time's own point along the truncated interval
    [-_HALF_TRUNCATION_LENGTH, +_HALF_TRUNCATION_LENGTH] - called once
    per point of the mesh Auto-07p uses to represent the orbit, not
    just once (the same convention periodic_orbit_continuation.py's
    own starting_point uses).

    Also sets two things unique to HomCont: parameters[10] (Auto-07p's
    reserved slot for the truncated orbit's own length in time - see
    bifpy.auto.HOMCONT_ORBIT_LENGTH_PARAMETER_INDEX_1_BASED) to a
    guess of 2 * _HALF_TRUNCATION_LENGTH, and parameters[11:13]
    (Auto-07p's reserved slots for the fixed equilibrium's own
    coordinates - see
    bifpy.auto.HOMCONT_EQUILIBRIUM_STATE_PARAMETER_INDEX_1_BASED) to
    the origin, this model's own saddle equilibrium.
    """
    parameters[0] = _MU
    parameters[auto.HOMCONT_ORBIT_LENGTH_PARAMETER_INDEX_1_BASED - 1] = 2 * _HALF_TRUNCATION_LENGTH
    equilibrium_index = auto.HOMCONT_EQUILIBRIUM_STATE_PARAMETER_INDEX_1_BASED - 1
    parameters[equilibrium_index] = 0.0
    parameters[equilibrium_index + 1] = 0.0
    t = _HALF_TRUNCATION_LENGTH * (2 * normalized_time - 1)
    state[0], state[1] = exact_orbit(_MU, t)


def main():
    settings = dict(
        ips=auto.IPS_HOMCONT,      # continuing a homoclinic orbit
        ndim=2,                    # two state variables: q1 and q2
        nicu=2,                    # continuing in two parameters: mu and the truncated orbit's own length
        npar=auto.HOMCONT_EQUILIBRIUM_STATE_PARAMETER_INDEX_1_BASED + 1,  # must fit the equilibrium's own 2 coordinates
        nbc=0, nint=0,             # Auto-07p works these out itself for a HomCont run - see setup_and_call_autoho
        nmx=1,                     # this example only converges one orbit; see docs/TODO.md for continuing a family
        ntst=20, ncol=4, iad=3,    # mesh: 20 intervals, 4 collocation points each, re-adapted every 3 steps
        ilp=0,                     # folds are not exercised by this example
        isp=0,                     # nor other special points
        iads=1,                    # let Auto-07p adapt its step size automatically
        itmx=8, itnw=7, nwtn=3,    # Auto-07p's own Newton-iteration tuning constants
        jac=0,                     # let Auto-07p compute the equations' Jacobian itself
        ds=0.1,                    # initial step size
        dsmin=0.001, dsmax=0.5,    # allowed range for the (adapted) step size
        rl0=-1e300, rl1=1e300,     # no bound on either free parameter
        a0=-1e300, a1=1e300,       # no bound on the solution measure
        epsl=1e-6, epsu=1e-6, epss=1e-4,  # convergence tolerances
        iid=0,                     # no fort.9 diagnostic output needed for this example
        iplt=0,                    # report the L2-norm as the solution measure (Auto-07p's own default)
        nunstab=-1, nstab=-1,      # detect the saddle's stable/unstable manifold dimensions automatically
        iequib=0,                  # the equilibrium is fixed (at the origin, set in starting_point above), not itself continued
        itwist=0,                  # not a twisted homoclinic orbit
        istart=2,                  # an explicit orbit guess is supplied via starting_point
    )

    # Continue in mu (parameter 1) and in the truncated orbit's own
    # length in time (Auto-07p's reserved parameter 11 - see
    # bifpy.auto.HOMCONT_ORBIT_LENGTH_PARAMETER_INDEX_1_BASED)
    # together - HomCont generically needs two free parameters, the
    # same way a fold-of-periodic-orbits or Hopf locus continuation
    # elsewhere in this project's examples does.
    icu = [1, auto.HOMCONT_ORBIT_LENGTH_PARAMETER_INDEX_1_BASED]

    result = auto.run_continuation(equation, starting_point, settings, icu=icu)

    labeled_point = next(p for p in result.branches[0].points if p.homoclinic_orbit is not None)
    orbit = labeled_point.homoclinic_orbit
    mu = labeled_point.parameters[0]
    half_length = orbit.truncation_length / 2

    print(
        f"Converged to a homoclinic orbit at mu={mu:.6f}, "
        f"truncated to length {orbit.truncation_length:.4f} "
        f"({len(orbit.state)} sampled points):"
    )
    print()
    print(f"{'t':>10}  {'q1 (bifpy)':>12}  {'q1 (exact)':>12}  {'q2 (bifpy)':>12}  {'q2 (exact)':>12}")
    for normalized_time, state in list(zip(orbit.normalized_time, orbit.state))[::10]:
        t = half_length * (2 * normalized_time - 1)
        exact_q1, exact_q2 = exact_orbit(mu, t)
        print(f"{t:10.4f}  {state[0]:12.6f}  {exact_q1:12.6f}  {state[1]:12.6f}  {exact_q2:12.6f}")

    print()
    left_end, right_end = orbit.state[0], orbit.state[-1]
    print(
        f"Both ends of the truncated interval are close to the saddle "
        f"equilibrium (the origin), as a genuine homoclinic orbit "
        f"requires: |state| = {math.hypot(*left_end):.2e} at the left "
        f"end, {math.hypot(*right_end):.2e} at the right end."
    )


if __name__ == "__main__":
    main()
