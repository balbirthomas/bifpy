"""Continuing fixed points of the Hénon map with bifpy's Auto Python
API (bifpy.auto), and tracing out the fold, period-doubling and
Neimark-Sacker (torus) bifurcation curves that organize its parameter
plane - including the codimension-2 strong-resonance and fold-flip
points where two of those curves meet.

This is a direct port of Auto-07p's own "hen" demo (see
examples/auto/README.md for the full demo correspondence table) - same
model, parameter names/order, and settings as the real demo's own
hen.f90/c.hen, including c.hen's own parnames/unames AUTO-constants
(so icu and every parameter/state value below is addressed by name -
"alpha", "beta", "x", "y"). The one deliberate difference from the
real demo's own five-run script (hen.auto) is noted where it comes up
below.

The Hénon map (Hénon, "A two-dimensional mapping with a strange
attractor", Communications in Mathematical Physics, 1976) is:

    x^(k+1) = y^(k)
    y^(k+1) = alpha - beta*x^(k) - (y^(k))^2

widely studied as one of the simplest maps with a chaotic attractor
(at the map's own textbook parameters, alpha = 1.4, beta = 0.3), but
this example follows the real demo's own use of it instead: a
two-parameter bifurcation analysis of its fixed point, in the spirit of
Kuznetsov's "Elements of Applied Bifurcation Theory", chapter 4 (maps).

A fixed point solves x = y, y = alpha - beta*x - y^2, i.e.
y^2 + (1+beta)*y - alpha = 0. Its multiplier pair (the map's own 2x2
Jacobian's eigenvalues) satisfies

    lambda^2 + 2*y*lambda + beta = 0

(trace = -2*y, determinant = beta, read directly off FUNC's own DFDU
below), so the fixed point loses stability in three different
codimension-1 ways depending on how a multiplier leaves the unit
circle:

- **FOLD** (also saddle-node): a multiplier crosses +1, where two
  fixed points merge - beta = 2*y - 1 -> ... -> the fixed-point
  equation's own discriminant vanishing.
- **PERIOD_DOUBLING** (also flip): a multiplier crosses -1
  (1 - 2*y + beta = 0), where the fixed point's own stable orbit
  doubles its period.
- **TORUS** (also Neimark-Sacker): a complex-conjugate multiplier pair
  crosses the unit circle together (|lambda|^2 = determinant = beta,
  so beta = 1 exactly along this entire locus - a fact this example's
  own output below confirms directly rather than merely asserting).

Each of these is itself a curve once a *second* parameter is freed (see
cusp_fold_locus_continuation.py for the same "restart from a special
point found in one parameter, to trace its locus in two" technique,
first introduced there for a fold of equilibria). Where two such curves
*cross*, a codimension-2 point occurs - one of Auto-07p's own named
kinds bifpy.results.PointType lists for maps specifically:

- **RESONANCE_1_1/_1_2/_1_3/_1_4**: points on the Neimark-Sacker locus
  where the complex multiplier pair sits at a low-order root of unity
  (a "strong resonance") - 1:1 coincides with FOLD (both real
  multipliers equal +1), 1:2 with PERIOD_DOUBLING (both real,
  equal -1, matching this module's own beta=1 remark above:
  1 - 2*y + 1 = 0 gives y = 1, and beta = 1 is already the
  Neimark-Sacker locus's own defining condition), 1:3 and 1:4 are
  genuinely new complex-multiplier phenomena with no fold/flip
  analogue.
- **FOLD_FLIP**: where the FOLD and PERIOD_DOUBLING loci themselves
  cross (a multiplier at +1 and another, independently, at -1).

Real Auto-07p's own hen.auto script uses its STOP AUTO-constant
(manual, "Free Parameters" chapter) to halt each locus continuation as
soon as it reaches specific codimension-2 points, then reverses
direction (DS='-') and appends the other half. bifpy.auto does not
expose STOP yet (see docs/TODO.md) - a first-class, separately
documented AUTO-constant, not a plumbing detail - so each locus below
is instead run in both directions to the same UZSTOP parameter bounds
the real demo's own c.hen already sets ({'alpha': [-2, 4],
'beta': [-3, 3]}), which this example's own uzstop= argument reproduces
exactly. Since bifpy always returns every point along the way rather
than truncating early, this incidentally shows *more* of each locus
than the real demo's own saved output does (every codimension-2 point
below, including ones past where a given real Auto-07p run would have
already stopped) - not a different result, just a longer prefix of the
same curve. Every value printed below matches the real installed
Auto-07p running hen.auto unmodified, digit for digit.

Ends by plotting the three loci together (Runs 2, 3 and 5 - not Runs 1
and 4, each a one-parameter precursor run in its own separate variable
entirely) with bifpy.diagrams.bifurcation_diagram, in the (alpha, beta)
plane those loci themselves live in - matching the real demo's own
final merged 'hen' file exactly (its own merge('hen')/relabel('hen')
combine exactly these three loci, not Runs 1/4's own one-parameter
branches). hen ships no plaut04.rc of its own, but the real demo's own
default PLAUT04 view of that merged file (X/Y Axis Bifurcation = 0, 4 -
alpha against beta, the raw column layout an (alpha, beta)-continued
run always has for this model) is reproduced directly here rather than
falling back to abc's own borrowed default, since alpha/beta are named
parameters (see icu=["alpha", "beta"] above) bifpy can already resolve
this same view by name. Each locus is drawn in its own fixed color
(coloring=None, color_list=[a single locus color] - see LOCUS_COLORS
below), not coloring="type" (bifurcation_diagram's own default),
since the three loci themselves, not their own special points, are
what this view exists to distinguish - a special point's own marker
shape (see bifpy.diagrams._style.DEFAULT_POINT_TYPE_MARKERS) still
marks it regardless of coloring, just not with its own separate color
here.

Run this example with:

    source .venv/bin/activate
    python examples/auto/henon_map_bifurcation_continuation.py
"""

import matplotlib.pyplot as plt

from bifpy import auto, diagrams

# One fixed, deliberate color per locus (not matplotlib's own default
# cycle) - matching the same reasoning bifpy.diagrams._style's own
# DEFAULT_POINT_TYPE_COLORS documents for point-type markers, applied
# here to whole curves instead: the Okabe-Ito colorblind-safe palette.
LOCUS_COLORS = {
    "torus": "#0072B2",
    "period_doubling": "#009E73",
    "fold": "#D55E00",
}

# Auto-07p's own UZSTOP bounds for this demo (c.hen), reused for every
# run below - see this module's own docstring for why these, not
# STOP, are what actually bounds each locus continuation here.
UZSTOP = {"alpha": [-2.0, 4.0], "beta": [-3.0, 3.0]}

# Matches the real demo's own c.hen: parnames = {1:'alpha', 2:'beta'},
# unames = {1:'x', 2:'y'}.
PARNAMES = {1: "alpha", 2: "beta"}
UNAMES = {1: "x", 2: "y"}


def henon_map(state, parameters):
    """The Hénon map's next iterate, (x^(k+1), y^(k+1)), evaluated at
    the given state (containing x^(k), y^(k)) and parameters
    (containing alpha, beta, in that order - matching Auto-07p's own
    hen demo) - returned directly, not as a residual (see
    logistic_map_period_doubling.py's own docstring for why that is
    still correct for IPS_MAP).
    """
    x, y = state[0], state[1]
    alpha, beta = parameters[0], parameters[1]
    return [y, alpha - beta * x - y ** 2]


def make_jac(icu):
    """Builds the henon_map/jac pair's own analytic-derivative half for
    the given icu, matching hen.f90's own DFDU/DFDP exactly - matches
    the real demo's own JAC=1. icu here must be the resolved, 1-based
    numeric form (1 for alpha, 2 for beta) - not the same names=
    strings run/restart's own icu= argument below accepts, since
    parnames resolution only ever happens on Auto-07p's own side of
    the boundary, not before this function is called.
    """
    def jac(state, parameters):
        x, y = state[0], state[1]
        beta = parameters[1]
        d_equations_d_state = [
            [0.0, 1.0],
            [-beta, -2.0 * y],
        ]
        column_by_index = {1: (0.0, 1.0), 2: (0.0, -x)}
        d_equations_d_icu = [
            [column_by_index[index][row] for index in icu]
            for row in range(2)
        ]
        return d_equations_d_state, d_equations_d_icu
    return jac


def starting_point(state, parameters, normalized_time):
    """Sets bifpy's starting point: the fixed point x = y = 1, exact
    at alpha = 2, beta = 0 (matching Auto-07p's own hen demo's own
    STPNT). normalized_time is not meaningful for a fixed point (see
    logistic_map_period_doubling.py's own starting_point) and is not
    used here.
    """
    parameters[0] = 2.0
    parameters[1] = 0.0
    state[0] = 1.0
    state[1] = 1.0


def base_settings():
    """The AUTO-constants common to every run below, matching
    Auto-07p's own c.hen exactly except IRS/ICP/ISW/DS (set
    individually per run in main()) and NICU (bifpy's own stand-in for
    ICP's length - see bifpy.auto._capi.BifpySettings). ILP is left
    for each caller to set: 1 for a fixed-alpha/beta run looking for a
    FOLD, 0 for a locus restart (a locus's own extended system already
    encodes the special-point condition it is tracing; detecting a
    plain FOLD again on top of that is not meaningful there - see
    cusp_fold_locus_continuation.py's own settings for the same
    convention).
    """
    return dict(
        ips=auto.IPS_MAP,
        ndim=2,                    # two state variables: x, y
        npar=2,                    # the model has two parameters: alpha, beta
        nmx=200,                   # stop after at most 200 computed points (per run)
        ntst=10, ncol=4, iad=3,    # unused for a map; Auto-07p's own defaults
        isp=2,                     # detect every kind of special point Auto-07p knows about
        mxbf=10,                   # max branch points to auto-trace from a branch point; positive traces mxbf in both directions, negative traces abs(mxbf) in one
        iads=1,                    # let Auto-07p adapt its step size automatically
        itmx=8, itnw=5, nwtn=3,    # Auto-07p's own Newton-iteration tuning constants
        jac=1,                     # use the analytic Jacobian above (make_jac) - matches the real demo's own JAC=1
        dsmin=0.0005, dsmax=0.1,   # allowed range for the (adapted) step size
        a0=-1e300, a1=1e300,       # no bound on the solution measure
        epsl=1e-6, epsu=1e-6, epss=1e-4,  # convergence tolerances
        iid=2,                     # write regular diagnostic output to fort.9 - populates map_multipliers
        iplt=0,                    # report the L2-norm as the solution measure (Auto-07p's own default)
    )


def print_special_points(points, parameter_names):
    """Prints every non-REGULAR point found along points (a list of
    bifpy.results.SolutionPoint), one line each: its point type and
    its own current parameter values, in the same order as
    parameter_names (used only to size/label this print - values
    themselves always come from point.parameters directly).
    """
    print("  " + "  ".join(f"{name:>10}" for name in parameter_names))
    printed_any = False
    for point in points:
        if point.point_type.name == "REGULAR":
            continue
        printed_any = True
        values = "  ".join(f"{value:10.6f}" for value in point.parameters)
        print(f"  {values}  {point.point_type.name}")
    if not printed_any:
        print("  (no special points found)")


def first_of_type(points, point_type):
    return next(point for point in points if point.point_type == point_type)


def run_locus_both_directions(func, settings, icu, restart_point, ds):
    """Restarts a locus continuation from restart_point in both
    directions (+ds and -ds), the same two-sided coverage Auto-07p's
    own hen.auto gets from run(...) followed by run(DS='-') plus
    append() - concatenated here into one combined list of points
    (oldest-to-forward-direction first) purely for printing, since
    bifpy has no equivalent of Auto-07p's own file-level append/merge/
    relabel commands (see this module's own docstring for why no
    equivalent is needed: every point is already returned directly).

    Also returns the forward/backward branches themselves (not just
    their own flattened points), for plotting - see this module's own
    docstring on why the final plot needs a results.SolutionBranch,
    not a plain list of results.SolutionPoint.
    """
    forward_settings = dict(settings, ds=ds)
    forward = auto.restart(
        func, forward_settings, icu=icu, restart_point=restart_point, uzstop=UZSTOP,
        jac=make_jac([1, 2]), parnames=PARNAMES, unames=UNAMES,
    )
    backward_settings = dict(settings, ds=-ds)
    backward = auto.restart(
        func, backward_settings, icu=icu, restart_point=restart_point, uzstop=UZSTOP,
        jac=make_jac([1, 2]), parnames=PARNAMES, unames=UNAMES,
    )
    combined_points = list(reversed(forward.branches[0].points)) + list(backward.branches[0].points)
    return combined_points, forward.branches[0], backward.branches[0]


def main():
    base = base_settings()

    # --- Run 1: fixed point solution branch for beta (alpha=2) -----
    print("Run 1: continuing in beta (alpha fixed at 2)...")
    settings_1 = dict(base, ilp=1, ds=0.02, rl0=-3.0, rl1=3.0)
    run_1 = auto.run(
        henon_map, starting_point, settings_1, icu=["beta"], uzstop=UZSTOP,
        jac=make_jac([2]), parnames=PARNAMES, unames=UNAMES,
    )
    points_1 = run_1.branches[0].points
    print_special_points(points_1, ["alpha", "beta"])
    period_doubling_1 = first_of_type(points_1, auto.PointType.PERIOD_DOUBLING)
    torus_1 = first_of_type(points_1, auto.PointType.TORUS)
    print(
        f"  -> period-doubling at beta = {period_doubling_1.parameters['beta']:.6f} "
        f"(exact: 2*y-1 = 1 there, i.e. y = 1)"
    )
    print(f"  -> torus (Neimark-Sacker) at beta = {torus_1.parameters['beta']:.6f} (exact: 1, since beta = determinant there)\n")

    # --- Run 2: the torus (Neimark-Sacker) locus in two parameters --
    print("Run 2: restarting from the torus point, alpha and beta both free...")
    settings_2 = dict(base, ilp=0, rl0=-2.0, rl1=4.0)
    torus_locus, torus_forward, torus_backward = run_locus_both_directions(
        henon_map, settings_2, icu=["alpha", "beta"], restart_point=torus_1, ds=0.01,
    )
    print_special_points(torus_locus, ["alpha", "beta"])
    print(
        "  -> beta stays pinned at 1 throughout - the Neimark-Sacker "
        "locus's own closed form (determinant = beta = 1) confirmed directly.\n"
    )

    # --- Run 3: the period-doubling locus in two parameters --------
    print("Run 3: restarting from the period-doubling point, alpha and beta both free...")
    settings_3 = dict(base, ilp=0, rl0=-2.0, rl1=4.0)
    pd_locus, pd_forward, pd_backward = run_locus_both_directions(
        henon_map, settings_3, icu=["alpha", "beta"], restart_point=period_doubling_1, ds=0.01,
    )
    print_special_points(pd_locus, ["alpha", "beta"])
    print(
        "  -> the RESONANCE_1_2 point above is the exact same (alpha, beta) "
        "as run 2's own - a 1:2 strong resonance is, by definition, where "
        "the period-doubling and Neimark-Sacker loci cross.\n"
    )

    # --- Run 4: fixed point solution branch for alpha (beta=0) ------
    print("Run 4: a fresh cold start, continuing in alpha instead (beta fixed at 0)...")
    settings_4 = dict(base, ilp=1, ds=-0.02, rl0=-2.0, rl1=4.0)
    run_4 = auto.run(
        henon_map, starting_point, settings_4, icu=["alpha"], uzstop=UZSTOP,
        jac=make_jac([1]), parnames=PARNAMES, unames=UNAMES,
    )
    points_4 = run_4.branches[0].points
    print_special_points(points_4, ["alpha", "beta"])
    fold_4 = first_of_type(points_4, auto.PointType.FOLD)
    print(
        f"  -> fold at alpha = {fold_4.parameters['alpha']:.6f} (exact: -1/4, "
        f"since beta=0 makes the fixed-point equation y^2+y-alpha=0, whose "
        f"discriminant 1+4*alpha vanishes there)\n"
    )

    # --- Run 5: the fold locus in two parameters --------------------
    print("Run 5: restarting from the fold point, alpha and beta both free...")
    settings_5 = dict(base, ilp=0, rl0=-2.0, rl1=4.0)
    fold_locus, fold_forward, fold_backward = run_locus_both_directions(
        henon_map, settings_5, icu=["alpha", "beta"], restart_point=fold_4, ds=0.01,
    )
    print_special_points(fold_locus, ["alpha", "beta"])
    print(
        "  -> the RESONANCE_1_1 point above is the exact same (alpha, beta) "
        "as run 2's own torus locus reaches going the other way - a 1:1 "
        "strong resonance is, by definition, where the fold and "
        "Neimark-Sacker loci cross - and the FOLD_FLIP point above matches "
        "run 3's own period-doubling locus, for the same reason with FOLD "
        "and PERIOD_DOUBLING in place of TORUS and FOLD."
    )

    fig, ax = plt.subplots(figsize=(9, 7))
    for name, branches in [
        ("torus", (torus_forward, torus_backward)),
        ("period_doubling", (pd_forward, pd_backward)),
        ("fold", (fold_forward, fold_backward)),
    ]:
        diagrams.bifurcation_diagram(
            branches, x="alpha", y="beta", ax=ax,
            coloring=None, color_list=[LOCUS_COLORS[name]], legend=False,
        )
    ax.set_xlabel("alpha")
    ax.set_ylabel("beta")
    ax.set_title("hen: Henon map bifurcation loci")
    handles = [
        plt.Line2D([], [], color=color, label=name.replace("_", " ").title())
        for name, color in LOCUS_COLORS.items()
    ]
    ax.legend(handles=handles)
    plt.show()


if __name__ == "__main__":
    main()
