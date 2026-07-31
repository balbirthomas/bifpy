"""The saddle-node (fold) bifurcation, the simplest example in this
manual - start here.

This introduces the four things every bifpy.auto script needs (a
model, a starting point, a settings dict, and a call to auto.run), the
shape of the ContinuationResult it returns, and the very first use of
bifpy.diagrams in this manual. See examples/manual/README.md for how
this fits into the manual as a whole, and what to read next.

THE MODEL
=========

The equation is

    f(u, p) = u**2 - p = 0

the simplest possible example of a "saddle-node" bifurcation (also
called a "fold" - both names are used interchangeably throughout
bifpy and Auto-07p's own manual). Solving by hand: u = +sqrt(p) or
u = -sqrt(p), and only for p >= 0 - for p < 0, there is no real
solution at all. So as p decreases from a large positive value toward
0, two solution branches (u = +sqrt(p) and u = -sqrt(p)) approach each
other, meet in a single point at (p, u) = (0, 0), and cease to exist
for p < 0.

bifpy (through Auto-07p) does not solve for u as a function of p the
way that paragraph just did. Instead, it follows the *curve* itself
through the (p, u) plane, parametrized by the curve's own arclength -
this is why it can smoothly continue right through the point (0, 0)
and onto the *other* branch (u = -sqrt(p)), where an ordinary
"solve for u given p" approach would have nothing further to say.
That turning point - where the curve momentarily runs parallel to the
u-axis, so that continuing in p is impossible but continuing along
the curve is not - is exactly what a fold is, and Auto-07p detects and
labels it automatically as it is encountered, without ever being told
the closed-form formula above. Recovering that same u = +/-sqrt(p)
curve numerically, and the fold at exactly (0, 0), is this example's
own check that everything is working correctly.

WHAT THIS EXAMPLE PRINTS AND PLOTS
===================================

Running this script prints every computed point (p, u, and Auto-07p's
own classification of it), then opens a bifurcation diagram: p on the
horizontal axis, u on the vertical axis, with the fold marked by its
own symbol. Compare the two branches either side of the marked fold -
one is u = +sqrt(p), the other is u = -sqrt(p), exactly as predicted
above.

Run this example with:

    source .venv/bin/activate
    python examples/manual/saddle_node_bifurcation.py
"""

import math

import matplotlib.pyplot as plt

from bifpy import auto, diagrams


def equation(state, parameters):
    """The left-hand side of f(u, p) = u**2 - p, evaluated at the
    given state (containing u) and parameters (containing p).

    Auto-07p calls this repeatedly as it follows the solution curve,
    to measure how well a candidate (state, parameters) pair satisfies
    the equation - it is trying to drive this value to zero. state and
    parameters are plain lists here (bifpy uses the same convention as
    Scipy's own ODE solvers): state[0] is u, parameters[0] is p.
    """
    u = state[0]
    p = parameters[0]
    return [u ** 2 - p]


def starting_point(state, parameters, normalized_time):
    """Sets the point bifpy begins following the solution curve from:
    u = 1, p = 1, which does satisfy the equation (1**2 - 1 == 0).

    normalized_time is not meaningful for an algebraic equation like
    this one - there is no notion of time, only a single number u to
    solve for - so it is always 0 here and unused. It matters for a
    periodic orbit's own starting point instead (see
    periodic_orbit_continuation.py), where it sweeps from 0 to 1 across
    the orbit's own cycle.
    """
    state[0] = 1.0
    parameters[0] = 1.0


def main():
    settings = dict(
        ips=auto.IPS_ALGEBRAIC_SYSTEM,  # continuing solutions of an algebraic equation - see auto.IPS_* for every other problem type bifpy supports
        ndim=1,                    # one state variable: u
        npar=1,                    # the model has one parameter: p
        nmx=100,                   # stop after at most 100 computed points
        ntst=20, ncol=4, iad=3,    # unused for an algebraic system; Auto-07p's own defaults
        ilp=1,                     # detect folds (turning points) - the whole point of this example
        isp=2,                     # detect every kind of special point Auto-07p knows about
        mxbf=10,                   # max branch points to auto-trace from a branch point; not reached here
        iads=1,                    # let Auto-07p adapt its step size automatically
        itmx=9, itnw=5, nwtn=3,    # Auto-07p's own Newton-iteration tuning constants
        jac=0,                     # let Auto-07p compute the equation's Jacobian itself, by finite differences
        ds=-0.1,                   # initial step size along the curve - negative, so the very first step heads toward *decreasing* p, that is, toward the fold at p=0, rather than away from it
        dsmin=0.001, dsmax=0.5,    # allowed range for the (adapted) step size
        rl0=-1.0, rl1=10.0,        # stop once p leaves the range [-1, 10] - notice this allows p to go slightly negative, so the continuation can cross the fold at p=0 and continue onto the u = -sqrt(p) branch, rather than stopping exactly at the fold
        a0=-1e300, a1=1e300,       # no bound on the solution measure
        epsl=1e-7, epsu=1e-7, epss=1e-5,  # convergence tolerances
    )

    # auto.run is bifpy's own cold start entry point: given a model
    # (equation, starting_point), Auto-07p's own settings, and icu (a
    # 1-based list of which parameters to actually vary - here just
    # p, Auto-07p's own PAR(1)), it follows the solution curve and
    # returns a ContinuationResult.
    #
    # A ContinuationResult is bifpy's own top-level result object -
    # see bifpy.results.ContinuationResult. Its one important field is
    # branches: a tuple of SolutionBranch objects (usually exactly
    # one, as here - Auto-07p can compute more than one in a single
    # run when it automatically switches onto a newly-found branch,
    # which does not happen in this example - see
    # pitchfork_bifurcation.py for one where it does).
    result = auto.run(equation, starting_point, settings, icu=[1], unames={1: "u"})

    # A SolutionBranch's own points field is a tuple of SolutionPoint,
    # one per point Auto-07p actually computed along the curve, in
    # the order it computed them - see bifpy.results.SolutionPoint for
    # the full list of fields every point carries (this example only
    # uses three of them: parameters, state, and point_type). See
    # understanding_the_results_data_structures.py for a dedicated
    # tour through this whole object model - this example only
    # introduces the handful of fields used below.
    points = result.branches[0].points
    print(f"Computed {len(points)} points along the curve u**2 = p:")
    print()
    print(f"{'p':>10}  {'u (bifpy)':>10}  {'u (exact)':>10}  {'point type':<12}")
    for point in points:
        # point.parameters and point.state are both 0-indexed tuples
        # of numbers - parameters[0] is p (the one parameter icu=[1]
        # asked to continue), state[0] is u (this model's only state
        # variable, in the same order as the state argument to
        # equation/starting_point above). Passing unames={1: "u"} to
        # auto.run above additionally lets these same values be looked
        # up by name - point.state["u"] gives exactly the same number
        # as point.state[0] - used below in the plot instead of the
        # bare position 0, to show both ways of asking for it.
        p = point.parameters[0]
        u = point.state[0]
        # u = +sqrt(p) on the upper branch, u = -sqrt(p) on the lower
        # one, after the curve has passed through the fold - copysign
        # keeps whichever sign bifpy's own u already has, so this
        # comparison is meaningful on both branches, not just the
        # first.
        exact_u = math.copysign(math.sqrt(max(p, 0.0)), u)
        # point.point_type classifies what kind of point this is - an
        # ordinary point on the curve (bifpy.results.PointType.REGULAR),
        # the fold this example is looking for
        # (bifpy.results.PointType.FOLD), or one of several other kinds
        # (see that enum's own docstring for the full list). .name
        # turns the enum value into a plain string for printing.
        print(f"{p:10.6f}  {u:10.6f}  {exact_u:10.6f}  {point.point_type.name:<12}")

    # bifpy.diagrams.bifurcation_diagram plots a "bifurcation diagram":
    # a computed quantity (here, u, given by its own registered name
    # "u" rather than a bare state position - either works identically,
    # see point.state above) against a continuation parameter (p,
    # position 0 in parameters - an int, since there is only one
    # continued parameter and no name was registered for it), across
    # the whole branch, with any special point Auto-07p found - the
    # fold, in this example - marked with its own symbol. It returns
    # the matplotlib Axes it drew on, so it can be customized further
    # (a title, here) before being displayed.
    ax = diagrams.bifurcation_diagram(result, x=0, y="u")
    ax.set_title("Saddle-node (fold) bifurcation: u**2 = p")

    plt.show()


if __name__ == "__main__":
    main()
