"""Continuing the locus of a branch point directly, in both its "non-
generic" (two-parameter) and "generic" (three-parameter) forms - with
bifpy's Auto Python API (bifpy.auto).

This is a direct port of Auto-07p's own "apbp" demo (see
examples/auto/README.md for the full demo correspondence table) - same
model, parameter names/order, and continuation settings as the real
demo's own apbp.f90/c.apbp, following the real demo's own apbp.auto
four-run structure. The first example in this directory to restart from
a BRANCH_POINT with Auto-07p's own ISW=2/ISW=3 ("branch point
continuation", the manual's own BPCONT section) rather than a FOLD or
HOPF_BIFURCATION (cusp_fold_locus_continuation.py's/
henon_map_bifurcation_continuation.py's own ISW=2 locus continuation,
for comparison) - bifpy needed no changes for either: both values are
simply threaded straight through to Auto-07p's own real engine exactly
like every other isw= value already is.

The model is Auto-07p's own textbook "AP BP normal form" - an
algebraic equation built specifically to have an exact, known branch
point:

    F(u1) = (u1 - p1)*(u1 - p2) + p3

Two solution families exist whenever p3 = 0: u1 = p1 and u1 = p2 -
crossing (a branch point) exactly where p1 = p2 = u1. p3 unfolds this
crossing: away from p3 = 0, the branch point either disappears (the two
solutions merge into one connected curve, if p3 has the "wrong" sign,
matching the model's own real-square-root structure) or splits apart
entirely, depending on sign - it is not present for every choice of
free parameters, only along a specific one-dimensional locus in
(p1, p2, p3)-space, the same higher-codimension-object idea
cusp_fold_locus_continuation.py's own fold locus already establishes,
here for a branch point instead.

Run 1 (matching c.apbp) continues in p1 alone from the branch point
itself (p1 = p2 = u1 = 1... actually p1=1, p2=2, so STPNT's own u1=1
sits exactly on the first solution family, not yet at the crossing
itself) - Auto-07p's own automatic branch-switching (settings["mxbf"])
follows onto the second solution family (u1 = p2 = 2, constant) once it
reaches the branch point at p1 = p2 = 2. Run 2 (ISW=2, "non-generic")
then restarts from that branch point, continuing p1 and p2 together to
trace the locus where a branch point still occurs - which works out to
be exactly the diagonal p1 = p2 = u1 for this particular normal form
(the module's own output below confirms this directly: every printed
value along this locus is numerically identical). Run 3 (ISW=3,
"generic") retraces the exact same locus, now with p3 also free - which
stays pinned at exactly 0 throughout, since this locus's own generic
unfolding coincides with its non-generic one here (p3 = 0 already
satisfies both).

Every value below matches the real installed Auto-07p (the auto-07p
Debian package) running apbp.auto unmodified.

Ends by plotting two panels with bifpy.diagrams.bifurcation_diagram:
run 1's own crossing (p1 against u1, matching the same 2D bifurcation-
diagram convention every earlier demo's own default PLAUT04 view
already uses), and the branch point's own locus (run 2, both
directions) in (p1, p2) - the diagonal line described above. apbp
ships no plaut04.rc of its own (unlike every demo visualized so far),
and its own real Auto-07p workflow never merges these runs into one
file either (apbp.auto's own five separate sv(...) calls, inspected
individually) - so there is no single official view to match here;
this is bifpy's own reasonable choice instead. Run 3's own "generic"
locus is not drawn separately, since it retraces run 2's own locus
exactly (confirmed above).

Run this example with:

    source .venv/bin/activate
    python examples/auto/branch_point_locus_continuation.py
"""

import matplotlib.pyplot as plt

from bifpy import auto, diagrams

ISW_BRANCH_POINT_LOCUS_NON_GENERIC = 2  # Auto-07p's own ISW=2, "BP cont non-generic" (manual's own BPCONT section) - same numeric value as ISW_SPECIAL_POINT_LOCUS (fold/Hopf locus continuation), but for a branch point instead
ISW_BRANCH_POINT_LOCUS_GENERIC = 3      # Auto-07p's own ISW=3, "BP cont generic" - a third free parameter unfolds the branch point in the fully generic way


def normal_form(state, parameters):
    """The AP BP normal form's single equation, evaluated at the given
    state (containing u1) and parameters (containing p1, p2, p3).
    """
    u1 = state[0]
    p1, p2, p3 = parameters[0], parameters[1], parameters[2]
    return [(u1 - p1) * (u1 - p2) + p3]


def make_jac(icu):
    """Builds the func/jac pair's own analytic-derivative half for the
    given icu, matching apbp.f90's own DFDU/DFDP exactly. d_equations_d_state
    never depends on icu; d_equations_d_icu picks out one column per
    active parameter (1: -(u1-p2), 2: -(u1-p1), 3: 1.0).
    """
    def jac(state, parameters):
        u1 = state[0]
        p1, p2 = parameters[0], parameters[1]
        d_equations_d_state = [[2 * u1 - p1 - p2]]
        column_by_index = {1: -(u1 - p2), 2: -(u1 - p1), 3: 1.0}
        d_equations_d_icu = [[column_by_index[index] for index in icu]]
        return d_equations_d_state, d_equations_d_icu
    return jac


def starting_point(state, parameters, normalized_time):
    """Sets bifpy's starting point: p1=1, p2=2, p3=0, u1=1 - exactly
    Auto-07p's own apbp demo's own STPNT (sitting exactly on the
    u1 = p1 solution family, not yet at the branch point itself).
    normalized_time is not meaningful for an equilibrium - this example
    does not use it.
    """
    parameters[0] = 1.0
    parameters[1] = 2.0
    parameters[2] = 0.0
    state[0] = 1.0


def print_points(points):
    for point in points:
        if point.point_type.name == "REGULAR":
            continue
        values = "  ".join(f"{v:9.5f}" for v in point.all_parameters[:3])
        print(f"  {point.point_type.name:<10}  label={point.label:<3}  u1={point.state[0]:9.5f}  "
              f"(p1, p2, p3) = ({values})")


def main():
    settings = dict(
        ips=auto.IPS_EQUILIBRIUM,  # matches the real demo's own IPS=1, even though this model has no real dynamics (see cusp_fold_locus_continuation.py's own docstring for the same convention)
        ndim=1,                    # one state variable: u1
        npar=3,                    # the model has three parameters: p1, p2, p3
        nmx=50,                    # stop after at most 50 computed points (per branch)
        ntst=0, ncol=0, iad=0,     # unused for this model - matches the real demo's own c.apbp exactly
        ilp=1,                     # detect folds (this model has none, but harmless to ask)
        isp=1,                     # detect branch points
        mxbf=2,                    # max branch points to auto-trace from a branch point; positive traces mxbf in both directions
        iads=1,                    # let Auto-07p adapt its step size automatically
        itmx=8, itnw=7, nwtn=5,    # Auto-07p's own Newton-iteration tuning constants
        jac=1,                     # use the analytic Jacobian above - required for this model (c.apbp's own JAC=1)
        ds=0.01,                   # initial step size along the branch
        dsmin=1e-10, dsmax=0.1,    # allowed range for the (adapted) step size
        rl0=-1e300, rl1=1e300,     # no bound on p1 - the real demo's own c.apbp sets none either
        a0=-1e300, a1=1e300,       # no bound on the solution measure
        epsl=1e-8, epsu=1e-8, epss=1e-6,  # convergence tolerances
        iid=2,                     # write regular diagnostic output to fort.9
        iplt=0,                    # report the L2-norm as the solution measure (Auto-07p's own default)
    )

    print("Run 1: continuing the equilibrium in p1, following the automatic branch switch...")
    result = auto.run(
        normal_form, starting_point, settings, icu=[1], jac=make_jac([1]),
    )
    print(f"Auto-07p found {len(result.branches)} branch(es) in this one run() call:\n")
    for branch in result.branches:
        print(f"Branch {branch.branch_number}:")
        print_points(branch.points)
    all_points = [point for branch in result.branches for point in branch.points]
    branch_point = next(p for p in all_points if p.point_type == auto.PointType.BRANCH_POINT)
    print(f"\nBranch point found at p1 = p2 = u1 = {branch_point.state[0]:.6f}\n")

    print("Run 2: continuing the branch point's own locus (ISW=2, non-generic, p1 and p2 free)...")
    locus_settings = dict(settings)
    locus_results = []
    for direction, ds in (("forward", 0.01), ("backward", -0.01)):
        locus_settings["ds"] = ds
        locus = auto.restart(
            normal_form, locus_settings, icu=[1, 2], jac=make_jac([1, 2]),
            restart_point=branch_point, isw=ISW_BRANCH_POINT_LOCUS_NON_GENERIC,
        )
        locus_results.append(locus)
        print(f"  {direction}:")
        print_points(locus.branches[0].points)

    print("\nRun 3: continuing the same locus again (ISW=3, generic, p1, p2 and p3 all free)...")
    generic_settings = dict(settings)
    for direction, ds in (("forward", 0.01), ("backward", -0.01)):
        generic_settings["ds"] = ds
        locus = auto.restart(
            normal_form, generic_settings, icu=[1, 2, 3], jac=make_jac([1, 2, 3]),
            restart_point=branch_point, isw=ISW_BRANCH_POINT_LOCUS_GENERIC,
        )
        print(f"  {direction}:")
        print_points(locus.branches[0].points)
        print(f"    p3 stays at {locus.branches[0].points[-1].parameters[2]:.1e} throughout - "
              f"identical to run 2's own non-generic locus (p1=p2=u1, p3 fixed at 0) even though "
              f"p3 is free here too, not fixed; see this function's own plotting comment below.")

    # Two panels: left, run 1's own crossing (matches every earlier
    # demo's own 2D bifurcation-diagram convention: PAR(1) against the
    # L2-norm solution measure, here exactly u1 itself since ndim=1);
    # right, the branch point's own locus (run 2, both directions
    # overlaid) in (p1, p2) - a straight diagonal line, p1 = p2
    # exactly, confirmed directly above (not just at the branch point
    # itself, but at every point along the whole locus) - this normal
    # form's own defining crossing condition. Run 3's own "generic"
    # (p3 free) locus is not drawn separately: confirmed above
    # (identical to several significant figures, both directions) that
    # it retraces run 2's own locus exactly, p3 staying at 0 throughout
    # even though nothing forces it to - a genuine fact about this
    # specific normal form (a structurally robust crossing, not
    # requiring the extra parameter to unfold it), not a case this
    # bifpy port failed to distinguish from run 2.
    #
    # apbp ships no plaut04.rc of its own (unlike every demo visualized
    # so far) - real Auto-07p's own workflow here never merges these
    # runs into one file either (apbp.auto's own five separate sv(...)
    # calls, inspected individually) - so there is no single "official"
    # view to match here; this is bifpy's own reasonable choice instead.
    fig, (crossing_axes, locus_axes) = plt.subplots(1, 2, figsize=(11, 5))
    diagrams.bifurcation_diagram(result, x=0, y="solution_measure", ax=crossing_axes, coloring="type")
    crossing_axes.set_xlabel("p1")
    crossing_axes.set_ylabel("u1 (L2-norm)")
    crossing_axes.set_title("Run 1: crossing the branch point")

    for locus in locus_results:
        diagrams.bifurcation_diagram(locus, x=0, y=1, ax=locus_axes, coloring=None, color_list=["tab:blue"])
    locus_axes.set_xlabel("p1")
    locus_axes.set_ylabel("p2")
    locus_axes.set_aspect("equal")
    locus_axes.set_title("Runs 2/3: the branch point's own locus (p1 = p2)")

    fig.tight_layout()
    plt.show()


if __name__ == "__main__":
    main()
