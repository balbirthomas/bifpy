"""Continuing a homoclinic orbit - the most advanced problem type in
this manual, and the capstone example.

Builds on periodic_orbit_continuation.py (bifpy.results.PeriodicOrbit,
and a mesh-based orbit's own normalized_time/state fields, both of
which bifpy.results.HomoclinicOrbit - introduced here - shares) - read
that one first. This is the first bifpy example for IPS_HOMCONT,
Auto-07p's problem type for continuing homoclinic and heteroclinic
orbits, and exercises the same starting technique
(settings["istart"]=2, an explicit orbit guess supplied via stpnt, with
settings["iequib"]=0, the equilibrium held fixed) as Auto-07p's own
real "kdv" demo's own first run.

WHAT A HOMOCLINIC ORBIT IS
============================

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
periodic_orbit_continuation.py's own orbit shape is (its own field is
called truncation_length instead, and normalized_time spans that
truncated interval, not one true cycle - both fields are used below).

THE MODEL
=========

    q1' = q2
    q2' = mu*q1 - q1**2

(q1'' = mu*q1 - q1**2, a classic textbook example - the same energy-
conserving "particle in a cubic potential well" structure behind, for
example, the Korteweg-de Vries equation's own solitary-wave solutions,
written here as a first-order system). The origin (q1, q2) = (0, 0) is
a saddle equilibrium for any mu > 0 (its linearization has eigenvalues
+sqrt(mu) and -sqrt(mu) - real, one positive and one negative, the
defining property of a saddle). Solving this system's own energy
integral with a sech**2 ansatz gives this system's own homoclinic orbit
in exact closed form:

    q1(t) = (3*mu/2) * sech(sqrt(mu)*t/2)**2

bifpy is never told this formula - only the equation of motion itself -
so recovering it, both as a good enough starting guess to converge from
and as the answer the converged orbit matches almost exactly, is this
example's own check that everything is working correctly.

Run this example with:

    source .venv/bin/activate
    python examples/manual/homoclinic_orbit_continuation.py
"""

import math

import matplotlib.pyplot as plt

from bifpy import auto, diagrams

MU = 1.0
HALF_TRUNCATION_LENGTH = 10.0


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
    [-HALF_TRUNCATION_LENGTH, +HALF_TRUNCATION_LENGTH] - called once
    per point of the mesh Auto-07p uses to represent the orbit, not
    just once (the same convention periodic_orbit_continuation.py's own
    starting_point uses).

    Also sets two things unique to HomCont: parameters[10] (Auto-07p's
    reserved slot for the truncated orbit's own length in time - see
    auto.HOMCONT_ORBIT_LENGTH_INDEX) to a guess of
    2 * HALF_TRUNCATION_LENGTH, and parameters[11:13] (Auto-07p's
    reserved slots for the fixed equilibrium's own coordinates - see
    auto.HOMCONT_EQUILIBRIUM_STATE_INDEX) to the origin, this model's
    own saddle equilibrium.
    """
    parameters[0] = MU
    parameters[auto.HOMCONT_ORBIT_LENGTH_INDEX - 1] = 2 * HALF_TRUNCATION_LENGTH
    equilibrium_index = auto.HOMCONT_EQUILIBRIUM_STATE_INDEX - 1
    parameters[equilibrium_index] = 0.0
    parameters[equilibrium_index + 1] = 0.0
    t = HALF_TRUNCATION_LENGTH * (2 * normalized_time - 1)
    state[0], state[1] = exact_orbit(MU, t)


def main():
    settings = dict(
        ips=auto.IPS_HOMCONT,      # continuing a homoclinic orbit
        ndim=2,                    # two state variables: q1 and q2
        npar=auto.HOMCONT_EQUILIBRIUM_STATE_INDEX + 1,  # must fit the equilibrium's own 2 coordinates
        nbc=0, nint=0,             # Auto-07p works these out itself for a HomCont run
        nmx=1,                     # this example only converges one orbit, not a family
        ntst=20, ncol=4, iad=3,    # mesh: 20 intervals, 4 collocation points each, re-adapted every 3 steps
        ilp=0,                     # folds are not exercised by this example
        isp=0,                     # nor other special points
        mxbf=10,                   # max branch points to auto-trace from a branch point; not reached here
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
    # length in time (auto.HOMCONT_ORBIT_LENGTH_INDEX) together -
    # HomCont generically needs two free parameters, the same way
    # cusp_catastrophe_continuation.py's own fold-locus restart does.
    icu = [1, auto.HOMCONT_ORBIT_LENGTH_INDEX]

    result = auto.run(equation, starting_point, settings, icu=icu, unames={1: "q1", 2: "q2"})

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
        print(f"{t:10.4f}  {state['q1']:12.6f}  {exact_q1:12.6f}  {state['q2']:12.6f}  {exact_q2:12.6f}")

    print()
    left_end, right_end = orbit.state[0], orbit.state[-1]
    print(
        f"Both ends of the truncated interval are close to the saddle "
        f"equilibrium (the origin), as a genuine homoclinic orbit "
        f"requires: |state| = {math.hypot(*left_end):.2e} at the left "
        f"end, {math.hypot(*right_end):.2e} at the right end."
    )

    # Two views of the same orbit: its own loop in the (q1, q2) phase
    # plane, leaving and returning to the saddle at the origin (marked
    # explicitly, since Auto-07p never labels the fixed equilibrium
    # itself as a point on this branch), and q1 against real time
    # (unlike solution_diagram's own default "t", Auto-07p's
    # normalized-to-[0, 1] independent variable - see
    # periodic_orbit_continuation.py - real time is reconstructed here
    # by hand from normalized_time and the orbit's own truncation_length,
    # since only that combination, not normalized_time alone, is
    # meaningful as "time" for a homoclinic orbit).
    fig, (phase_axes, time_axes) = plt.subplots(1, 2, figsize=(10, 4))

    diagrams.solution_diagram(labeled_point, x="q1", y="q2", ax=phase_axes)
    phase_axes.plot(0, 0, marker="*", color="black", markersize=12, label="saddle equilibrium")
    phase_axes.legend()
    phase_axes.set_title("Homoclinic loop in the (q1, q2) phase plane")

    times = [half_length * (2 * s - 1) for s in orbit.normalized_time]
    q1_values = [row["q1"] for row in orbit.state]
    time_axes.plot(times, q1_values, color="tab:blue")
    time_axes.set_xlabel("t (real time, reconstructed from normalized_time and truncation_length)")
    time_axes.set_ylabel("q1")
    time_axes.set_title("q1(t): a single solitary pulse")

    fig.tight_layout()
    plt.show()


if __name__ == "__main__":
    main()
