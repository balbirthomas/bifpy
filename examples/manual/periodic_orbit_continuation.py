"""Continuing a periodic orbit (a stable limit cycle): the first
example in this manual where a single labeled point is not just one
value, but an entire orbit's worth of shape.

Builds on understanding_the_results_data_structures.py - read that one
first for the shared object model this example now extends with one
new piece: bifpy.results.PeriodicOrbit. This example uses a "cold
start": bifpy is given a rough guess of the orbit's own shape and
period directly, rather than being handed one Auto-07p already found
automatically at a Hopf bifurcation - see periodic_orbit_from_hopf.py
for that other way of starting a periodic-orbit continuation, starting
from hopf_bifurcation.py's own Hopf point instead of a guess.

THE MODEL
=========

Written in a rotating frame, a standard textbook example of a stable
limit cycle:

    x' = x - omega*y - x*(x^2 + y^2)
    y' = omega*x + y - y*(x^2 + y^2)

For every value of the parameter omega (the angular frequency), this
system's periodic orbit is exactly the unit circle x^2 + y^2 = 1,
completed once every 2*pi/omega time units. bifpy is never told this
formula - it only ever sees the equations above - so recovering the
exact circle and the exact period formula numerically, orbit by orbit,
is this example's own check that everything is working correctly.

WHY A PERIODIC ORBIT NEEDS A DIFFERENT DATA STRUCTURE
=======================================================

Continuing an equilibrium (hopf_bifurcation.py and earlier), each
computed point is just a handful of numbers: the state variables'
values there, plus the parameter(s). A periodic orbit is a whole closed
loop through phase space, sampled at many points around the cycle -
Auto-07p represents it as a mesh (see ntst/ncol in settings below), and
only keeps the *full* mesh for points it specially saves (labeled
points - see SolutionPoint.label,
understanding_the_results_data_structures.py) rather than for every
single one, to keep output volume manageable. Every point still has an
ordinary summary available too (point.state - see below), whether or
not its full shape was kept.

Run this example with:

    source .venv/bin/activate
    python examples/manual/periodic_orbit_continuation.py
"""

import math

import matplotlib.pyplot as plt

from bifpy import auto, diagrams

STARTING_ANGULAR_FREQUENCY = 1.0


def equation(state, parameters):
    """The right-hand side of the model's two equations, evaluated at
    the given state (containing x and y) and parameters (containing
    the angular frequency omega).
    """
    x, y = state[0], state[1]
    omega = parameters[0]
    return [
        x - omega * y - x * (x ** 2 + y ** 2),
        omega * x + y - y * (x ** 2 + y ** 2),
    ]


def starting_point(state, parameters, normalized_time):
    """Sets bifpy's starting guess for the orbit: a unit circle,
    traversed once as normalized_time sweeps from 0 (the start of the
    cycle) to 1 (one full period later, back where it started) -
    called once per point of the mesh Auto-07p uses to represent the
    orbit, not just once, unlike an equilibrium's starting_point (see
    hopf_bifurcation.py), which is only ever called with
    normalized_time = 0.

    This example's starting guess happens to already be exact (this
    system's orbit really is a unit circle, for any omega) - in
    general a cold-started guess only needs to be roughly the right
    shape for Auto-07p's own solver to refine it into the true orbit.
    """
    parameters[0] = STARTING_ANGULAR_FREQUENCY
    # Auto-07p reserves parameter slot 11 (bifpy.auto.PERIOD_INDEX,
    # 1-based, so index PERIOD_INDEX - 1 here) for a periodic orbit's
    # own period, rather than treating it as an ordinary model
    # parameter - see PERIOD_INDEX's own docstring for why.
    parameters[auto.PERIOD_INDEX - 1] = 2 * math.pi / STARTING_ANGULAR_FREQUENCY
    state[0] = math.cos(2 * math.pi * normalized_time)
    state[1] = math.sin(2 * math.pi * normalized_time)


def main():
    settings = dict(
        ips=auto.IPS_PERIODIC_ORBIT,  # continuing a family of periodic orbits
        ndim=2,                    # two state variables: x and y
        npar=1,                    # the model has one parameter of its own: omega
        nmx=30,                    # stop after at most 30 computed orbits
        ntst=20, ncol=4, iad=3,    # mesh: 20 intervals, 4 collocation points each, re-adapted every 3 steps
        ilp=1,                     # detect folds (turning points)
        isp=2,                     # detect every kind of special point Auto-07p knows about
        mxbf=10,                   # max branch points to auto-trace from a branch point; not reached here
        iads=1,                    # let Auto-07p adapt its step size automatically
        itmx=9, itnw=5, nwtn=3,    # Auto-07p's own Newton-iteration tuning constants
        jac=0,                     # let Auto-07p compute the equations' Jacobian itself
        ds=0.1,                    # initial step size along the branch
        dsmin=0.001, dsmax=0.5,    # allowed range for the (adapted) step size
        rl0=0.1, rl1=5.0,          # stop once omega leaves the range [0.1, 5.0]
        a0=-1e300, a1=1e300,       # no bound on the solution measure
        epsl=1e-7, epsu=1e-7, epss=1e-5,  # convergence tolerances
        iid=2,                     # write regular diagnostic output to fort.9 - this is what populates point.floquet_multipliers below
        iplt=0,                    # report the L2-norm as the solution measure (Auto-07p's own default)
    )

    # Continue in omega (parameter 1) and in the orbit's own period
    # (bifpy.auto.PERIOD_INDEX) together - this is how Auto-07p lets a
    # periodic orbit's period vary along the branch rather than holding
    # it fixed.
    icu = [1, auto.PERIOD_INDEX]

    result = auto.run(
        equation, starting_point, settings, icu=icu,
        unames={1: "x", 2: "y"}, parnames={auto.PERIOD_INDEX: "period"},
    )

    points = result.branches[0].points
    print(f"Computed {len(points)} orbits along the branch:")
    print()
    print(f"{'omega':>10}  {'period (bifpy)':>15}  {'2*pi/omega (exact)':>19}  {'Floquet multipliers':<28}")
    for point in points:
        omega = point.parameters[0]
        # The period is being continued alongside omega (icu includes
        # auto.PERIOD_INDEX), so it is one of this point's tracked
        # parameters, available for every point, not just labeled ones
        # - unlike the orbit's full shape (see below), which is only
        # ever available where point.periodic_orbit is not None.
        period = point.parameters[1]
        exact_period = 2 * math.pi / omega
        # Every periodic orbit has a trivial Floquet multiplier of
        # exactly 1, along its own flow direction - the other
        # multiplier here is well inside the unit circle, since this
        # orbit is stable. (Floquet multipliers are a periodic orbit's
        # own equivalent of an equilibrium's eigenvalues - see
        # hopf_bifurcation.py/understanding_the_results_data_structures.py -
        # both describe how a small perturbation grows or shrinks, one
        # per continuous flow, one per discrete return to a
        # cross-section.)
        multipliers = ", ".join(f"{v.real:+.4f}{v.imag:+.4f}j" for v in point.floquet_multipliers)
        print(f"{omega:10.6f}  {period:15.6f}  {exact_period:19.6f}  {multipliers:<28}")

    # --- bifpy.results.PeriodicOrbit -----------------------------------
    #
    # point.periodic_orbit is None for every point above except the
    # ones Auto-07p specially saved (see SolutionPoint.label) - find
    # one of those and look at its own fields.
    print()
    labeled_point = next(p for p in points if p.periodic_orbit is not None)
    orbit = labeled_point.periodic_orbit
    print(f"orbit.period               = {orbit.period:.6f}  (this orbit's own period - same value as labeled_point.parameters[1] above)")
    print(f"len(orbit.normalized_time) = {len(orbit.normalized_time)}  (how many points sample the cycle - governed by ntst/ncol in settings)")
    print(f"orbit.mesh_interval_count  = {orbit.mesh_interval_count}  (Auto-07p's own NTST at this point - can differ from settings['ntst'] if Auto-07p re-adapted the mesh - see settings['iad'])")
    print(f"orbit.collocation_points_per_interval = {orbit.collocation_points_per_interval}  (Auto-07p's own NCOL)")
    print()

    # orbit.normalized_time is a tuple of phases from 0.0 (the start of
    # the cycle) to 1.0 (back where it started, one period later) -
    # not necessarily evenly spaced, since Auto-07p concentrates more
    # of them where the orbit's shape is changing fastest. orbit.state
    # is a tuple of the same length, one entry per phase - each entry
    # itself a results.NamedValues (x and y here, in the same order as
    # the model's own state).
    print(
        f"Shape of the labeled orbit at omega={labeled_point.parameters[0]:.6f} "
        f"({len(orbit.state)} sampled points around the cycle):"
    )
    print()
    print(f"{'phase':>8}  {'x':>12}  {'y':>12}  {'x^2 + y^2 (exact: 1)':>21}")
    for normalized_time, state in list(zip(orbit.normalized_time, orbit.state))[::10]:
        x, y = state["x"], state["y"]
        print(f"{normalized_time:8.4f}  {x:12.6f}  {y:12.6f}  {x ** 2 + y ** 2:21.6f}")

    # Two diagrams: the orbit's own shape in the (x, y) phase plane
    # (solution_diagram - the first use of it in this manual), and the
    # period growing with 1/omega across the whole branch
    # (bifurcation_diagram, as in every earlier example).
    fig, (orbit_axes, period_axes) = plt.subplots(1, 2, figsize=(10, 4))
    diagrams.solution_diagram(labeled_point, x="x", y="y", ax=orbit_axes)
    orbit_axes.set_aspect("equal")
    orbit_axes.set_title(f"Orbit shape at omega={labeled_point.parameters[0]:.3f} (exact: unit circle)")

    diagrams.bifurcation_diagram(result, x=0, y="period", ax=period_axes)
    period_axes.set_title("Period vs. omega")

    fig.tight_layout()
    plt.show()


if __name__ == "__main__":
    main()
