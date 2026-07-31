"""The cusp catastrophe: continuing a fold's own locus in *two*
parameters, and building the classic pleated cusp-catastrophe surface
picture from several ordinary, one-parameter runs.

Builds on saddle_node_bifurcation.py (the same underlying idea, a
fold, in a two-parameter family instead of a one-parameter one) and
pitchfork_bifurcation.py (auto.restart, resuming from a point a
previous run found). This is bifpy's own equivalent of Auto-07p's own
"cusp" demo - see examples/auto/cusp_fold_locus_continuation.py for a
literal, exact-parameter-matching port of that real demo (an ordinary
fold-locus restart, without the multi-slice surface this example adds).

THE MODEL
=========

The "cusp normal form":

    mu + lambda*x - x**3 = 0

For a *fixed* lambda, this is an ordinary one-parameter continuation in
mu, exactly like saddle_node_bifurcation.py's own u**2 - p = 0 -
d/dx(mu + lambda*x - x**3) = lambda - 3*x**2 vanishes (the condition
for a fold - see saddle_node_bifurcation.py) at x = +/-sqrt(lambda/3),
which only has a real solution when lambda > 0: for lambda <= 0 the
curve is monotonic in mu, with no fold at all; for lambda > 0, there
are two, at

    mu = +/- (2 / (3*sqrt(3))) * lambda**1.5

(substituting x = +/-sqrt(lambda/3) back into the equation above and
simplifying). Now let lambda vary too: how do these two fold locations
move as lambda changes? Tracing that out is a *fold locus* - a curve of
folds, one dimension higher than the original solution curve - and
plotting all three quantities together (mu, lambda, and x) traces out a
folded, pleated surface: the "cusp catastrophe" this whole family of
models is named after (see, for example, T. Poston and I. Stewart,
"Catastrophe Theory and Its Applications", Pitman, 1978, for the
broader theory this example's own model is the simplest case of).

bifpy is never told the closed-form fold locations above - it only
ever sees the equation itself - so recovering them numerically, at
several different lambda values, is this example's own check that
everything (both the ordinary one-parameter continuation, and the
two-parameter locus restart below) is working correctly.

Run this example with:

    source .venv/bin/activate
    python examples/manual/cusp_catastrophe_continuation.py
"""

import matplotlib.pyplot as plt

from bifpy import auto, diagrams

LAMBDA_SLICES = (-0.5, 0.0, 0.5, 1.0, 1.5, 2.0)


def equation(state, parameters):
    """The left-hand side of mu + lambda*x - x**3, evaluated at the
    given state (containing x) and parameters (containing lambda and
    mu, in that order)."""
    x = state[0]
    lam, mu = parameters[0], parameters[1]
    return [mu + lam * x - x ** 3]


def make_starting_point(lam):
    """Returns a starting_point callback fixing lambda at lam - a
    fresh function per slice (see main()'s own loop over
    LAMBDA_SLICES), each one closing over its own lam value, rather
    than a single starting_point reading a module-level variable.
    Starts at the origin (x = 0, mu = 0), which solves the equation
    exactly whenever mu = 0, for any lambda.
    """
    def starting_point(state, parameters, normalized_time):
        state[0] = 0.0
        parameters[0] = lam
        parameters[1] = 0.0
    return starting_point


def _settings():
    return dict(
        ips=auto.IPS_EQUILIBRIUM,
        ndim=1, npar=2, nmx=60,
        ntst=5, ncol=4, iad=3,
        ilp=1, isp=2, mxbf=10, iads=1, itmx=8, itnw=5, nwtn=3, jac=0,
        ds=0.02, dsmin=0.005, dsmax=0.1,
        rl0=-2.0, rl1=2.0, a0=-1e300, a1=1e300,
        epsl=1e-6, epsu=1e-6, epss=1e-4,
    )


def _exact_fold_locations(lam):
    """The closed-form fold location(s) at a fixed lambda - see this
    module's own docstring - or an empty list when lambda <= 0, where
    no fold exists at all."""
    if lam <= 0:
        return []
    mu_fold = (2 / (3 * 3 ** 0.5)) * lam ** 1.5
    return [-mu_fold, mu_fold]


def main():
    parnames = {1: "lambda", 2: "mu"}
    unames = {1: "x"}

    fig = plt.figure(figsize=(11, 4.5))
    surface_axes = fig.add_subplot(1, 2, 1, projection="3d")

    slice_folds = {}
    print("One-parameter slices at several fixed lambda values:")
    print("(each slice only steps mu from 0 upward, so it can only ever reach the")
    print(" positive-mu fold below, not the negative one a symmetric x -> -x, mu -> -mu")
    print(" copy of the same run would find instead - not a discrepancy)")
    print()
    print(f"{'lambda':>8}  {'fold found (bifpy)':>19}  {'fold (exact)':>13}")
    for lam in LAMBDA_SLICES:
        result = auto.run(
            equation, make_starting_point(lam), _settings(), icu=["mu"],
            parnames=parnames, unames=unames,
        )
        branch = result.branches[0]
        folds = [point.parameters["mu"] for point in branch.points if point.point_type == auto.PointType.FOLD]
        slice_folds[lam] = (branch, folds)

        exact = _exact_fold_locations(lam)
        found = f"{folds[0]:.4f}" if folds else "(none)"
        expected = f"{max(exact):.4f}" if exact else "(none)"
        print(f"{lam:8.2f}  {found:>19}  {expected:>13}")

        # This slice's own curve, added directly to the 3D Axes with
        # plain matplotlib - not diagrams.bifurcation_diagram, since
        # lambda is *fixed* for this particular run (not one of icu's
        # own continued parameters, so it is not addressable as a
        # bifurcation_diagram x/y/z column at all here - only
        # parameters actually being continued, or state, can be).
        mu_values = branch["mu"]
        x_values = branch["x"]
        surface_axes.plot(mu_values, [lam] * len(mu_values), x_values, color="tab:blue", linewidth=1)

    surface_axes.set_xlabel("mu")
    surface_axes.set_ylabel("lambda")
    surface_axes.set_zlabel("x")
    surface_axes.set_title("Equilibrium surface: several fixed-lambda slices")

    # --- The fold locus itself, via a genuine two-parameter restart ---
    #
    # Pick the lambda=1.0 slice's own fold (found above, purely from a
    # one-parameter continuation) and restart from it with lambda now
    # *also* free - auto.restart's own default isw
    # (bifpy.auto.ISW_SPECIAL_POINT_LOCUS) is exactly the setting for
    # this: continuing the *locus* of a special point in one extra
    # parameter, rather than switching onto a different branch through
    # it (contrast pitchfork_bifurcation.py's own isw=-1) or switching
    # problem type entirely (contrast periodic_orbit_from_hopf.py's own
    # isw=auto.ISW_HOPF_TO_PERIODIC_ORBIT) - so it does not need to be
    # given explicitly below.
    one_branch, _ = slice_folds[1.0]
    fold = next(point for point in one_branch.points if point.point_type == auto.PointType.FOLD)
    print()
    print(f"Restarting from the lambda=1 fold (mu={fold.parameters['mu']:.6f}) with lambda also freed...")

    locus_settings = _settings()
    locus_settings["rl0"], locus_settings["rl1"] = -100.0, 100.0  # bounds on mu, the *principal* continuation parameter for this run
    locus = auto.restart(
        equation, locus_settings, icu=["mu", "lambda"], restart_point=fold,
        parnames=parnames, unames=unames,
    )
    locus_branch = locus.branches[0]
    print(f"Computed {len(locus_branch.points)} points along the fold locus")
    print()
    print(f"{'lambda':>10}  {'mu (bifpy)':>12}  {'mu (exact)':>12}")
    for point in locus_branch.points[::5]:
        lam, mu = point.parameters["lambda"], point.parameters["mu"]
        exact = _exact_fold_locations(lam)
        closest_exact = min(exact, key=lambda v: abs(v - mu)) if exact else float("nan")
        print(f"{lam:10.6f}  {mu:12.6f}  {closest_exact:12.6f}")

    # The locus, in the (mu, lambda) plane - both are genuinely
    # continued parameters in *this* restart, so, unlike the slices
    # above, this one is an ordinary bifurcation_diagram call.
    locus_axes = fig.add_subplot(1, 2, 2)
    diagrams.bifurcation_diagram(locus, x="mu", y="lambda", coloring=None, ax=locus_axes)
    locus_axes.set_title("Fold locus: the cusp catastrophe's own bifurcation set")

    # The same locus, added to the 3D surface plot too, in a
    # contrasting color and thicker line - this is exactly the crease
    # running along the folded surface's own edge.
    surface_axes.plot(
        locus_branch["mu"], locus_branch["lambda"], locus_branch["x"],
        color="tab:red", linewidth=2.5, label="fold locus",
    )
    surface_axes.legend()

    fig.tight_layout()
    plt.show()


if __name__ == "__main__":
    main()
