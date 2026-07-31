"""The transcritical bifurcation: two families of equilibria crossing
and exchanging stability.

Builds on saddle_node_bifurcation.py - read that one first if this is
your first bifpy.auto example. This one introduces continuing
equilibria of an ODE (rather than solutions of a bare algebraic
equation), stability, and a second kind of special point:
bifpy.results.PointType.BRANCH_POINT.

THE MODEL
=========

    x' = p*x - x**2

This has two families of equilibria (points where x' = 0) for every
value of p: x = 0 (always an equilibrium, since the right-hand side is
exactly zero there for every p) and x = p (since p*p - p**2 = 0). These
two families cross at exactly one point, (p, x) = (0, 0) - a
"transcritical" bifurcation.

Linearizing at each equilibrium (f'(x) = p - 2*x) gives its own
stability:

    x = 0:  f'(0) = p        -> stable for p < 0, unstable for p > 0
    x = p:  f'(p) = p - 2p = -p  -> stable for p > 0, unstable for p < 0

So the two families do not just cross - they *exchange stability*
there: whichever family was stable becomes unstable, and vice versa,
exactly at the crossing point. This is the defining feature of a
transcritical bifurcation, and is different from the saddle-node in
the previous example, where the two families met and then ceased to
exist altogether, rather than crossing and continuing.

This example only asks bifpy to continue the x = 0 family (bifpy is
never given the other family at all, or told the formula above) -
recovering the exact stability switch at p = 0 is this example's own
check that everything is working correctly. See pitchfork_bifurcation.py
for how to make bifpy switch onto a second family automatically, once
it has found where one crosses another.

Run this example with:

    source .venv/bin/activate
    python examples/manual/transcritical_bifurcation.py
"""

import matplotlib.pyplot as plt

from bifpy import auto, diagrams, results


def equation(state, parameters):
    """The right-hand side of x' = p*x - x**2."""
    x = state[0]
    p = parameters[0]
    return [p * x - x ** 2]


def starting_point(state, parameters, normalized_time):
    """Starts at the equilibrium x = 0, p = -1 (stable there - see
    this module's own docstring)."""
    state[0] = 0.0
    parameters[0] = -1.0


def main():
    settings = dict(
        ips=auto.IPS_EQUILIBRIUM,  # continuing equilibria of a system of ODEs, not just solutions of a bare algebraic equation - see saddle_node_bifurcation.py for that simpler case
        ndim=1,                    # one state variable: x
        npar=1,                    # the model has one parameter: p
        nmx=50,                    # stop after at most 50 computed points
        ntst=20, ncol=4, iad=3,    # unused for an equilibrium; Auto-07p's own defaults
        ilp=1,                     # detect folds too, though none occur in this example
        isp=2,                     # detect every kind of special point Auto-07p knows about, including branch points
        mxbf=10,                   # max branch points to auto-trace from a branch point - see this example's own print output for why bifpy does not do so here
        iads=1,                    # let Auto-07p adapt its step size automatically
        itmx=9, itnw=5, nwtn=3,    # Auto-07p's own Newton-iteration tuning constants
        jac=0,                     # let Auto-07p compute the Jacobian itself, by finite differences
        ds=0.05,                   # initial step size along the branch
        dsmin=0.001, dsmax=0.2,    # allowed range for the (adapted) step size
        rl0=-1.0, rl1=1.0,         # stop once p leaves the range [-1, 1]
        a0=-1e300, a1=1e300,       # no bound on the solution measure
        epsl=1e-7, epsu=1e-7, epss=1e-5,  # convergence tolerances
        iid=2,                     # write regular diagnostic output, which is what populates point.eigenvalues below
    )

    result = auto.run(equation, starting_point, settings, icu=[1], unames={1: "x"})

    branch = result.branches[0]
    print(f"Computed {len(branch.points)} points along the branch x = 0:")
    print()
    print(f"{'p':>10}  {'x':>10}  {'eigenvalue':>12}  {'stability':<10}  {'point type':<14}")
    for point in branch.points:
        p = point.parameters[0]
        x = point.state[0]
        # point.eigenvalues holds the model's own linearization
        # eigenvalues at this point - one complex number per state
        # variable (just one here). Auto-07p only populates this when
        # asked for diagnostic output (settings["iid"] = 2 above); see
        # point.stability for the STABLE/UNSTABLE classification Auto-07p
        # always reports, derived from these same eigenvalues, whether
        # or not the eigenvalues themselves were requested.
        eigenvalue = point.eigenvalues[0]
        # point.stability is a three-valued bifpy.results.Stability -
        # STABLE, UNSTABLE, or NOT_EVALUATED (used for problem types,
        # such as a bare algebraic equation, with no associated notion
        # of dynamical stability at all - see saddle_node_bifurcation.py,
        # whose printed points are all NOT_EVALUATED, though that
        # example never prints stability at all).
        print(
            f"{p:10.6f}  {x:10.6f}  {eigenvalue.real:+12.6f}  "
            f"{point.stability.name:<10}  {point.point_type.name:<14}"
        )

    # A results.PointType.BRANCH_POINT is where bifpy's own computed
    # branch (x = 0) crosses a *different* family of equilibria (here,
    # x = p) it was never asked to compute - Auto-07p detects the
    # crossing from the numerics alone, without knowing the other
    # family's own equation. Confirm it was found, and exactly where.
    branch_points = [p for p in branch.points if p.point_type == results.PointType.BRANCH_POINT]
    assert len(branch_points) == 1, "expected exactly one branch point"
    print()
    print(f"Branch point found at p = {branch_points[0].parameters[0]:+.6f} (exact: p = 0)")

    # bifurcation_diagram's own coloring="type" colors each special
    # point's own marker by its point type (rather than, say, by which
    # branch it is on - there is only one branch here anyway) - with
    # only one kind of special point present (BRANCH_POINT), this
    # mostly serves to add it to the legend automatically.
    ax = diagrams.bifurcation_diagram(result, x=0, y="x", coloring="type")

    # The x = p family itself was never computed by bifpy - it is
    # added here with plain matplotlib, purely for comparison, to show
    # the full textbook "crossing" picture. Compare
    # pitchfork_bifurcation.py, where bifpy computes the second family
    # itself, by switching onto it at the branch point instead of
    # this being added by hand afterward.
    p_range = [point.parameters[0] for point in branch.points]
    ax.plot(
        p_range, p_range, linestyle=":", color="gray",
        label="x = p (not computed here - see pitchfork_bifurcation.py)",
    )
    ax.legend()
    ax.set_title("Transcritical bifurcation: x' = p*x - x**2")

    plt.show()


if __name__ == "__main__":
    main()
