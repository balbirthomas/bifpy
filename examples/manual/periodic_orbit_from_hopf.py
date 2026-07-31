"""Branch-switching directly from a Hopf bifurcation onto the family
of periodic orbits that bifurcate from it - a second way to start a
periodic-orbit continuation, contrasted with
periodic_orbit_continuation.py's own cold start.

Builds on hopf_bifurcation.py (the equilibrium side of this same
bifurcation) and periodic_orbit_continuation.py (bifpy.results.PeriodicOrbit
itself, and solution_diagram) - read both first. This also demonstrates
the same restart technique as pitchfork_bifurcation.py (auto.restart,
resuming from a point a previous run found), but switching between two
different *problem types* (an equilibrium becoming a periodic orbit)
rather than switching onto a second branch of the same problem type.

This is bifpy's own equivalent of Auto-07p's own "ab" demo (continuing
an equilibrium, then restarting directly onto the periodic orbits
bifurcating from a Hopf point it finds) - see examples/auto/README.md
for a literal, exact-parameter-matching port of that real demo. This
example uses a different, simpler model instead, chosen for its exact
closed-form answer.

THE MODEL
=========

The same textbook supercritical Hopf normal form as hopf_bifurcation.py:

    x' = p*x - y - x*(x^2 + y^2)
    y' = x + p*y - y*(x^2 + y^2)

The origin is an equilibrium for every p, with a Hopf bifurcation at
p = 0 (see hopf_bifurcation.py for why). The family of periodic orbits
bifurcating from it is known exactly in closed form too: a circle of
radius sqrt(p) for p > 0, with period exactly 2*pi, independent of p.
bifpy is never told this - it only ever sees the two equations above -
so recovering this closed form numerically, starting only from the
single Hopf point found during the equilibrium run, is this example's
own check that the branch switch computed the right thing.

Run this example with:

    source .venv/bin/activate
    python examples/manual/periodic_orbit_from_hopf.py
"""

import math

import matplotlib.pyplot as plt

from bifpy import auto, diagrams


def equation(state, parameters):
    """The right-hand side of the Hopf normal form's two equations,
    evaluated at the given state (containing x and y) and parameters
    (containing p).
    """
    x, y = state[0], state[1]
    p = parameters[0]
    return [
        p * x - y - x * (x ** 2 + y ** 2),
        x + p * y - y * (x ** 2 + y ** 2),
    ]


def starting_point(state, parameters, normalized_time):
    """Sets bifpy's starting point for the equilibrium continuation:
    the origin, at p = -1 (where it is stable)."""
    state[0] = 0.0
    state[1] = 0.0
    parameters[0] = -1.0


def main():
    equilibrium_settings = dict(
        ips=auto.IPS_EQUILIBRIUM,  # continuing equilibria of a system of ODEs
        ndim=2,                    # two state variables: x and y
        npar=1,                    # the model has one parameter: p
        nmx=50,                    # stop after at most 50 computed points
        ntst=20, ncol=4, iad=3,    # unused for an equilibrium; Auto-07p's own defaults
        ilp=1,                     # detect folds (this model has none, but it is harmless to ask)
        isp=2,                     # detect every kind of special point Auto-07p knows about, including Hopf bifurcations
        mxbf=10,                   # max branch points to auto-trace from a branch point; not reached here
        iads=1,                    # let Auto-07p adapt its step size automatically
        itmx=9, itnw=5, nwtn=3,    # Auto-07p's own Newton-iteration tuning constants
        jac=0,                     # let Auto-07p compute the equations' Jacobian itself
        ds=0.1,                    # initial step size along the branch
        dsmin=0.001, dsmax=0.3,    # allowed range for the (adapted) step size
        rl0=-1.0, rl1=1.0,         # stop once p leaves the range [-1, 1]
        a0=-1e300, a1=1e300,       # no bound on the solution measure
        epsl=1e-7, epsu=1e-7, epss=1e-5,  # convergence tolerances
    )

    print("Continuing the equilibrium in p to find a Hopf bifurcation...")
    equilibrium = auto.run(equation, starting_point, equilibrium_settings, icu=[1])

    hopf = next(
        point
        for branch in equilibrium.branches
        for point in branch.points
        if point.point_type == auto.PointType.HOPF_BIFURCATION
    )
    print(f"Found a Hopf bifurcation at p = {hopf.parameters[0]:.6f}\n")

    print("Branch-switching onto the periodic orbits bifurcating from it...")
    # Reuses equilibrium_settings for everything except ips itself
    # (auto.IPS_PERIODIC_ORBIT, since the switched-to branch is now a
    # family of periodic orbits, not equilibria) - Auto-07p's own
    # numerical tolerances/step sizes carry over sensibly across the
    # switch, so there is no need to choose a fresh set from scratch.
    periodic_orbit_settings = dict(equilibrium_settings)
    periodic_orbit_settings["ips"] = auto.IPS_PERIODIC_ORBIT
    icu = [1, auto.PERIOD_INDEX]

    # restart_point=hopf resumes exactly from the Hopf point found
    # above, rather than a fresh guess (contrast
    # periodic_orbit_continuation.py's own starting_point, which
    # guesses an entire orbit shape by hand). isw=auto.ISW_HOPF_TO_PERIODIC_ORBIT
    # is the ISW value specifically for this equilibrium-to-periodic-
    # orbit switch - a different value from pitchfork_bifurcation.py's
    # own isw=-1 (which switches between two branches of the *same*
    # problem type) because switching problem type entirely needs its
    # own distinct signal to Auto-07p.
    orbits = auto.restart(
        equation, periodic_orbit_settings, icu=icu,
        restart_point=hopf, isw=auto.ISW_HOPF_TO_PERIODIC_ORBIT,
        unames={1: "x", 2: "y"}, parnames={auto.PERIOD_INDEX: "period"},
    )

    branch = orbits.branches[0]
    points = branch.points
    print(f"Computed {len(points)} points along the bifurcating periodic orbit branch:\n")
    print(f"{'p':>10}  {'radius (bifpy)':>15}  {'sqrt(p) (exact)':>16}  {'period':>10}")
    for point in points:
        p = point.parameters[0]
        # For a periodic orbit, point.state holds each state
        # variable's own largest value anywhere on the mesh (see
        # periodic_orbit_continuation.py) - the largest value x
        # reaches anywhere around a circle of radius sqrt(p) centered
        # on the origin is exactly that radius, so this is a genuine
        # comparison, not a coincidence of this particular model.
        radius = point.state["x"]
        period = point.parameters["period"]
        print(f"{p:10.6f}  {radius:15.6f}  {math.sqrt(max(p, 0.0)):16.6f}  {period:10.6f}")

    # Two diagrams: amplitude (the radius above) growing from zero as
    # p increases past the Hopf point, shown together with the
    # equilibrium branch it bifurcated from (both plotted onto the same
    # Axes, the same way pitchfork_bifurcation.py overlaid its own two
    # branches) - and the shape of one labeled orbit, for comparison
    # with periodic_orbit_continuation.py's own circle.
    fig, (amplitude_axes, orbit_axes) = plt.subplots(1, 2, figsize=(10, 4))

    diagrams.bifurcation_diagram(equilibrium, x=0, ax=amplitude_axes, color_list=["tab:blue"])
    diagrams.bifurcation_diagram(orbits, x=0, y="x", ax=amplitude_axes, color_list=["tab:orange"])
    amplitude_axes.set_ylabel("amplitude (equilibrium: 0; orbit: x's own max, i.e. its radius)")
    amplitude_axes.set_title("Equilibrium (blue) and bifurcating periodic orbits (orange)")

    labeled_point = next(p for p in points if p.periodic_orbit is not None)
    diagrams.solution_diagram(labeled_point, x="x", y="y", ax=orbit_axes)
    orbit_axes.set_aspect("equal")
    orbit_axes.set_title(f"Orbit shape at p={labeled_point.parameters[0]:.3f}")

    fig.tight_layout()
    plt.show()


if __name__ == "__main__":
    main()
