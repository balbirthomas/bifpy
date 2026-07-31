"""The pitchfork bifurcation, and branch switching: making bifpy
follow a *second* family of equilibria that bifurcates from the first,
rather than only ever seeing the one family it was originally asked to
continue.

Builds on transcritical_bifurcation.py - read that one first. This one
introduces bifpy.auto.restart, bifpy's second way (besides auto.run) of
starting a continuation: instead of a fresh guess, it resumes from a
point a previous run already found.

THE MODEL
=========

    x' = p*x - x**3

Like the transcritical bifurcation's own model, x = 0 is an
equilibrium for every value of p (the right-hand side is exactly zero
there). Unlike that model, though, this one has a *symmetry*: the
right-hand side is unchanged if x is replaced with -x everywhere
(p*(-x) - (-x)**3 = -(p*x - x**3)) - so any other equilibrium must come
in a symmetric +/- pair, not a single new branch. Indeed: x**2 = p has
two solutions, x = +sqrt(p) and x = -sqrt(p), whenever p > 0.

So for p < 0, x = 0 is the *only* equilibrium; for p > 0, two new ones
appear symmetrically alongside it - the shape that gives this
bifurcation its name (three branches spreading out from one point,
like a pitchfork's tines). Linearizing (f'(x) = p - 3*x**2) shows x = 0
loses its own stability at p = 0 (f'(0) = p: stable for p < 0, unstable
for p > 0) at exactly the moment the two new branches are born stable
(f'(+/-sqrt(p)) = p - 3p = -2p: stable for p > 0) - this particular
case, where stability transfers from one branch onto two newly-created
ones rather than a lone existing branch, is called a *supercritical*
pitchfork.

HOW BRANCH SWITCHING WORKS
===========================

bifpy is only ever given the equation above - not the closed-form
solutions, and not any hint that a second family exists at all. The
first auto.run call below only ever computes the trivial branch,
x = 0, and (like transcritical_bifurcation.py) finds a
bifpy.results.PointType.BRANCH_POINT there, at p = 0.

To then compute the *other* family (x = +sqrt(p)) as well, this
example calls auto.restart, passing that exact branch point back in as
restart_point, together with isw=-1 (Auto-07p's own ISW=-1: "switch
branches" - see the manual's "ISW" section). This does not repeat the
first run - it resumes computing from that exact point, but now
following the *other* branch crossing through it, using the extra
information Auto-07p's own continuation algorithm already derived
about that other branch's own direction while it was detecting the
branch point in the first place.

Run this example with:

    source .venv/bin/activate
    python examples/manual/pitchfork_bifurcation.py
"""

import matplotlib.pyplot as plt

from bifpy import auto, diagrams, results


def equation(state, parameters):
    """The right-hand side of x' = p*x - x**3."""
    x = state[0]
    p = parameters[0]
    return [p * x - x ** 3]


def starting_point(state, parameters, normalized_time):
    """Starts at the trivial equilibrium x = 0, p = -1 (the only
    equilibrium there - see this module's own docstring)."""
    state[0] = 0.0
    parameters[0] = -1.0


def _settings():
    """The Auto-07p settings shared by both the initial run and the
    branch-switched restart - see auto.run/auto.restart's own keyword
    arguments for what each field means; this dict is unchanged
    between the two calls below, only restart_point/isw differ.
    """
    return dict(
        ips=auto.IPS_EQUILIBRIUM,
        ndim=1, npar=1, nmx=50,
        ntst=20, ncol=4, iad=3,
        ilp=1, isp=2, mxbf=10, iads=1, itmx=9, itnw=5, nwtn=3, jac=0,
        ds=0.05, dsmin=0.001, dsmax=0.2,
        rl0=-1.0, rl1=1.0, a0=-1e300, a1=1e300,
        epsl=1e-7, epsu=1e-7, epss=1e-5,
    )


def main():
    trivial = auto.run(equation, starting_point, _settings(), icu=[1], unames={1: "x"})
    trivial_branch = trivial.branches[0]

    branch_point = next(
        point for point in trivial_branch.points
        if point.point_type == results.PointType.BRANCH_POINT
    )
    print(f"Trivial branch x = 0: branch point found at p = {branch_point.parameters[0]:+.6f} (exact: p = 0)")

    # auto.restart resumes a continuation from a point a previous run
    # already found - branch_point here - rather than starting over
    # from a fresh guess the way auto.run's own starting_point does.
    # isw=-1 asks Auto-07p to switch onto the *other* branch crossing
    # through this exact point, rather than simply continuing the
    # trivial branch past it (isw's own default, 1, would do that
    # instead - see auto.restart's own docstring for every other ISW
    # value it accepts, and what each one means).
    #
    # Note there is no starting_point argument here at all - restart
    # does not need one, since it is resuming from an exact point
    # Auto-07p already computed, not starting fresh.
    #
    # unames={1: "x"} is repeated here even though the first auto.run
    # call above already registered it - naming is per call, not
    # something a restart automatically inherits from whatever
    # produced restart_point, so it needs to be given again to keep
    # calling it "x" (by name) below, rather than falling back to the
    # auto-generated placeholder "U(1)".
    switched = auto.restart(
        equation, _settings(), icu=[1], restart_point=branch_point, isw=-1,
        unames={1: "x"},
    )
    switched_branch = switched.branches[0]
    print(f"Switched onto the bifurcating branch: {len(switched_branch.points)} points computed")

    # Confirm the switched branch really is the closed-form x = +sqrt(p)
    # curve - bifpy was never told this formula, only the equation
    # itself, so this is a genuine check that branch switching computed
    # the right thing, not just *some* other curve through the same
    # point.
    print()
    print(f"{'p':>10}  {'x (bifpy)':>10}  {'sqrt(p) (exact)':>16}  {'stability':<10}")
    for point in switched_branch.points:
        p = point.parameters[0]
        x = point.state[0]
        exact_x = p ** 0.5 if p >= 0 else float("nan")
        print(f"{p:10.6f}  {x:10.6f}  {exact_x:16.6f}  {point.stability.name:<10}")

    # Plot both branches on the same Axes: the first bifurcation_diagram
    # call draws the trivial branch and creates the Axes; passing that
    # same Axes back in via ax= to the second call draws the switched
    # branch onto it too, rather than opening a second figure. Each
    # call only ever sees one branch (trivial and switched are two
    # entirely separate ContinuationResult objects, from two separate
    # auto.run/auto.restart calls) - coloring picks a color *within* a
    # single call's own data, so it cannot by itself make two separate
    # calls' own branches contrast with each other; color_list is given
    # explicitly here instead, one fixed color per call, so the two are
    # visually distinguishable.
    ax = diagrams.bifurcation_diagram(trivial, x=0, y="x", color_list=["tab:blue"])
    diagrams.bifurcation_diagram(switched, x=0, y="x", ax=ax, color_list=["tab:orange"])
    ax.set_title("Pitchfork bifurcation: x' = p*x - x**3")

    plt.show()


if __name__ == "__main__":
    main()
