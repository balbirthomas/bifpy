"""Continuing the locus of a fold in two parameters, by restarting
from a fold found while continuing in one, with bifpy's Auto Python
API (bifpy.auto).

This is bifpy's port of Auto-07p's own "cusp" demo (see
examples/auto/README.md for the full demo correspondence table) - the
model, parameter names and ordering, and continuation settings below
follow that demo's own c.cusp/cusp.f90 exactly, so this example's
output can be checked directly against Auto-07p's own. It also uses
c.cusp's own parnames/unames AUTO-constants, so icu and every
parameter/state value below is addressed by name ("mu", "lambda",
"x"), exactly as the real demo's own c.cusp file does.

Given a fold (a point where the solution curve turns back on itself,
also called a limit point or a saddle-node bifurcation) found while
continuing in one parameter, how does that fold's own location move as
a *second* parameter is also allowed to vary? Tracing this out is a
genuinely different, higher-dimensional object than the original
solution curve: not a curve of solutions, but a curve of folds. bifpy
computes this by restarting a continuation from the fold's own exact
location, rather than starting over from a fresh guess.

The model is the "cusp normal form":

    mu + lambda*x - x^3 = 0

matching Auto-07p's own demo, this is driven as an equilibrium
continuation (IPS_EQUILIBRIUM), continuing in mu (PAR(2)) first, with
lambda (PAR(1)) fixed at 1. For lambda > 0, this equation has three
real solutions for x over some range of mu, and one outside it - the
boundary between the two is exactly two folds, whose location is known
in closed form:

    mu = +/- (2 / (3*sqrt(3))) * lambda**1.5

This is the classic "cusp catastrophe" curve: plotting it in the
(lambda, mu) plane traces out the cusp shape the whole family of
models is named after. bifpy is never told this formula - it only ever
sees the equation above - so recovering it numerically is a genuine
check that restarting a continuation is working correctly, not just
that nothing crashes.

Matching cusp.auto's own structure exactly, both the equilibrium
continuation and the fold-locus restart are each run in both
directions (a second, independent DS=-0.01 run for the former; a
second restart from the very same fold, with DS=-0.01, for the
latter) - not just the single DS=+0.01 direction each a first version
of this port used. The backward equilibrium run recovers the cusp
normal form's own second fold (mu = -(2/(3*sqrt(3)))*lambda**1.5, the
mirror of the one found going forward), and the two locus directions
together trace out the complete two-armed fold locus, meeting only at
the cusp point itself (mu=0, lambda=0, x=0).

Ends by plotting every run together with bifpy.diagrams.bifurcation_diagram,
matching the real demo's own default PLAUT04 view exactly (confirmed
directly in its own plaut04.rc, shipped alongside cusp.f90/c.cusp): a
3D bifurcation diagram (plaut04.rc's own "3D = Yes"), mu against x
against lambda ("X/Y/Z Axis Bifurcation = 0, 2, 3" - x is Auto-07p's
own state variable U(1), printed as its own bifurcation-diagram column
2 throughout; lambda is fixed at 1 for the equilibrium runs, but still
printed as its own column 3 there too, since it was registered via
unames/parnames - see results.SolutionBranch's own fixed-parameter
fallback), colored by stability (coloring="stability" - plaut04.rc's
own "Coloring Method = -6"; STABLE_COLOR/UNSTABLE_COLOR below
approximate PLAUT04's own blue/red). The two equilibrium runs together
trace the cusp normal form's own full S-shape (at lambda=1, a flat
curve in that one plane); the two locus runs together trace the fold
locus threading through every lambda value at once, crossing the
S-shape's own plane at exactly the two folds. Viewed from some angles,
the two locus arms' own projected paths cross near the cusp point in a
way that can look like a spiral, even though neither arm's own
underlying (mu, x, lambda) values are anything but smoothly monotonic
- a real perspective effect of two arcs meeting at a point, not an
indication that either arm folds back on itself.

Run this example with:

    source .venv/bin/activate
    python examples/auto/cusp_fold_locus_continuation.py
"""

import matplotlib.pyplot as plt

from bifpy import auto, diagrams

# PLAUT04's own default stable/unstable colors (see chemical_reaction_chain_hopf_continuation.py's own docstring)
STABLE_COLOR = "#012169"
UNSTABLE_COLOR = "#C8102E"


def equation(state, parameters):
    """The right-hand side of the cusp normal form, evaluated at the
    given state (containing x) and parameters (containing lambda and
    mu, in that order - matching Auto-07p's own cusp demo, where
    PAR(1) is lambda and PAR(2) is mu).
    """
    x = state[0]
    lam, mu = parameters[0], parameters[1]
    return [mu + lam * x - x ** 3]


def starting_point(state, parameters, normalized_time):
    """Sets bifpy's starting point for the first, single-parameter
    run: the origin, at mu = 0, with lambda fixed at 1 (not itself
    continued in this first run - see main() for where it becomes a
    second free parameter) - exactly Auto-07p's own cusp demo's own
    STPNT. normalized_time is not meaningful for an equilibrium with a
    single, time-independent state - this example does not use it.
    """
    parameters[0] = 1.0
    parameters[1] = 0.0
    state[0] = 0.0


def main():
    # Matches the real demo's own c.cusp: parnames = {1:'lambda', 2:'mu'},
    # unames = {1:'x'}.
    parnames = {1: "lambda", 2: "mu"}
    unames = {1: "x"}

    settings = dict(
        ips=auto.IPS_EQUILIBRIUM,  # matches the real demo's own IPS=1, even though this model has no real dynamics
        ndim=1,                    # one state variable: x
        npar=2,                    # the model has two parameters: lambda and mu
        nmx=200,                   # stop after at most 200 computed points
        ntst=5, ncol=4, iad=3,     # unused for this model; Auto-07p's own demo defaults
        ilp=1,                     # detect folds (essential - this is the point being restarted from)
        isp=2,                     # detect every kind of special point Auto-07p knows about
        mxbf=10,                   # max branch points to auto-trace from a branch point; positive traces mxbf in both directions, negative traces abs(mxbf) in one
        iads=1,                    # let Auto-07p adapt its step size automatically
        itmx=8, itnw=5, nwtn=3,    # Auto-07p's own Newton-iteration tuning constants
        jac=0,                     # let Auto-07p compute the equation's Jacobian itself
        ds=0.01,                   # initial step size along the branch
        dsmin=0.005, dsmax=0.1,    # allowed range for the (adapted) step size
        rl0=-2.0, rl1=2.0,         # stop once mu leaves the range [-2, 2]
        a0=-1e300, a1=1e300,       # no bound on the solution measure
        epsl=1e-6, epsu=1e-6, epss=1e-4,  # convergence tolerances
    )

    print("Continuing in mu (lambda fixed at 1) to find a fold...")
    result = auto.run(
        equation, starting_point, settings, icu=["mu"],
        parnames=parnames, unames=unames,
    )
    print("Continuing the same equilibrium in the opposite direction...")
    result_backward = auto.run(
        equation, starting_point, dict(settings, ds=-0.01), icu=["mu"],
        parnames=parnames, unames=unames,
    )

    fold = next(
        point
        for branch in result.branches
        for point in branch.points
        if point.point_type == auto.PointType.FOLD
    )
    print(f"Found a fold at mu = {fold.parameters['mu']:.6f}, x = {fold.state['x']:.6f}\n")

    print("Restarting from that fold with lambda also freed, to trace the fold locus...")
    locus_settings = dict(settings)
    locus_settings["rl0"] = -100.0   # bounds on the *principal* continuation parameter
    locus_settings["rl1"] = 100.0    # (mu, still icu[0] - see below) for this second run
    locus = auto.restart(
        equation, locus_settings, icu=["mu", "lambda"], restart_point=fold,
        parnames=parnames, unames=unames,
    )
    print("Restarting from the same fold, in the opposite direction...")
    locus_backward = auto.restart(
        equation, dict(locus_settings, ds=-0.01), icu=["mu", "lambda"], restart_point=fold,
        parnames=parnames, unames=unames,
    )

    points = locus.branches[0].points
    print(f"Computed {len(points)} points along the fold locus:\n")
    print(f"{'mu':>12}  {'lambda':>12}  {'x':>12}")
    for point in points[::10]:
        mu, lam = point.parameters["mu"], point.parameters["lambda"]
        print(f"{mu:12.6f}  {lam:12.6f}  {point.state['x']:12.6f}")

    ax = diagrams.bifurcation_diagram(
        result, x="mu", y="x", z="lambda",
        coloring="stability", color_list=[STABLE_COLOR, UNSTABLE_COLOR],
    )
    for run in (result_backward, locus, locus_backward):
        diagrams.bifurcation_diagram(
            run, x="mu", y="x", z="lambda", ax=ax,
            coloring="stability", color_list=[STABLE_COLOR, UNSTABLE_COLOR], legend=False,
        )
    ax.set_xlabel("mu")
    ax.set_ylabel("x")
    ax.set_zlabel("lambda")
    ax.set_title("cusp: cusp normal form and its own fold locus")
    plt.show()


if __name__ == "__main__":
    main()
