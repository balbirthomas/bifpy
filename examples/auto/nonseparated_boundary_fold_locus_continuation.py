"""Finding a fold in a boundary value problem with a non-separated
boundary condition and an integral constraint, then continuing that
fold as a locus in two parameters - with bifpy's Auto Python API
(bifpy.auto), and Auto-07p's own analytic-derivative support (JAC=1)
throughout.

This is a direct port of Auto-07p's own "int" demo (see
examples/auto/README.md for the full demo correspondence table) - same
model, parameter names/order, and continuation settings as the real
demo's own int.f90/c.int, including its own JAC=1 (an analytic
Jacobian, matching int.f90's own DFDU/DFDP/DBC/DINT exactly, rather
than nonlinear_ode_eigenvalue_branch_switching.py's own jac=0 - see
this module's own docstring further down for why the difference
actually matters here, unlike most of this directory's other
examples).

The model's own two equations are Bratu's equation again (see
bratu_equation_fold_continuation.py for the same equation with the
more familiar Dirichlet boundary conditions and its own closed-form S-
shaped fold curve):

    u1' = u2
    u2' = -p1 * exp(u1)

but with a genuinely different boundary condition this time - not
"separated" (each condition only involving one endpoint, like
u1(0) = 0 or u1(1) = 0) but one that couples both ends directly:

    u1(0) - u1(1) - p2 = 0

(p2 = 0 makes this exactly periodic: u1(0) = u1(1)), together with an
integral constraint fixing u1's own average value over the domain:

    integral(u1) dt - p3 = 0

exactly the same integral-constraint idea
nonlinear_ode_eigenvalue_branch_switching.py already introduces, here
combined with a non-separated boundary condition instead of a plain
Dirichlet one. The resulting solution family still has a fold (a point
where two solutions of different amplitude merge, the same "S-curve"
phenomenon Bratu's equation is famous for) - found here by continuing
in p1 alone first, then traced as a two-parameter locus in (p1, p2) by
restarting from it, the same two-stage "generate starting data, then
continue the locus" pattern already established in
tests/test_general_bvp_branch_point_restart.py.

**Why JAC=1 matters here, unlike most of this directory's other
examples.** Every other general-BVP example so far (including
nonlinear_ode_eigenvalue_branch_switching.py) uses jac=0, letting
Auto-07p compute every derivative by finite differences, with no
visible loss of accuracy. Doing the same here for this particular
fold-locus continuation (an extended, higher-order system Auto-07p
builds internally to trace the fold condition itself, not just the
original two equations) produces a materially *different* trajectory
along the locus almost immediately after the first point - not a
rounding-level discrepancy, a genuinely different, still numerically
valid curve. Supplying the exact analytic derivatives int.f90 itself
provides - jac/bcnd_jac/icnd_jac below - resolves this completely,
matching the real installed Auto-07p digit for digit at every computed
point. Auto-07p's own manual notes that a fold's own extended system
is more sensitive to derivative accuracy than an ordinary continuation
- this example is a direct, concrete demonstration of that sensitivity
in practice, not merely a citation of it.

Ends by plotting Run 1 and the fold locus (Run 3, not Run 2's own
intermediate "generating starting data" restart - the real demo's own
int.auto does not save that one to a file either) together with
bifpy.diagrams.bifurcation_diagram: p1 against the L2-norm solution
measure. int ships no plaut04.rc of its own - this matches abc's own
axis choice (a plain 2D bifurcation diagram, first icu entry against
the L2-norm), the same default this directory already uses whenever a
real demo has no view of its own to match; both runs share p1 as their
own icu[0], so - unlike cir's or ffn's own two-panel layouts - they
overlay naturally on one shared axis here, the same abc/ab pattern.
Uses coloring="type" rather than stability - IPS_GENERAL_BVP has no
evaluated stability, matching bratu_equation_fold_continuation.py's
own reasoning.

Run this example with:

    source .venv/bin/activate
    python examples/auto/nonseparated_boundary_fold_locus_continuation.py
"""

import math

import matplotlib.pyplot as plt

from bifpy import auto, diagrams

THL = {2: 0.0}  # p2 is excluded from the pseudo-arclength weighting once it becomes free - see predator_prey_chain_hopf_continuation.py's own "A note on THL"


def bratu_periodic(state, parameters):
    """The right-hand side of Bratu's equation, evaluated at the given
    state (containing u1, u2) and parameters (containing p1, p2, p3,
    in that order - matching Auto-07p's own int demo).
    """
    u1, u2 = state[0], state[1]
    p1 = parameters[0]
    return [u2, -p1 * math.exp(u1)]


def starting_point(state, parameters, normalized_time):
    """Sets bifpy's starting point: the trivial solution u1 = u2 = 0,
    at p1 = p2 = p3 = 0 - exactly Auto-07p's own int demo's own STPNT.
    """
    parameters[0] = 0.0
    parameters[1] = 0.0
    parameters[2] = 0.0
    state[0] = 0.0
    state[1] = 0.0


def boundary_conditions(state_at_left, state_at_right, parameters):
    """u1(0) - u1(1) - p2 = 0 - a non-separated boundary condition
    (unlike bratu_equation_fold_continuation.py's own plain Dirichlet
    one), matching Auto-07p's own int demo's own BCND.
    """
    return [state_at_left[0] - state_at_right[0] - parameters[1]]


def integral_constraint(state, state_at_previous_step, tangent, tangent_at_previous_step, parameters):
    """integral(u1) dt - p3 = 0 - fixing u1's own average value over
    the domain to p3 - matching Auto-07p's own int demo's own ICND.
    """
    return [state[0] - parameters[2]]


def make_jac(icu):
    """Builds the func/jac pair's own analytic-derivative half for the
    given icu, matching int.f90's own DFDU/DFDP exactly. The state-
    derivative part (d_equations_d_state) never depends on icu; the
    icu-derivative part does, one column per active parameter -
    F(2) = -p1*exp(u1) depends on p1 alone, so only an icu column
    equal to 1 (p1's own index) ever gets a nonzero entry here.
    """
    def jac(state, parameters):
        u1 = state[0]
        p1 = parameters[0]
        e = math.exp(u1)
        d_equations_d_state = [[0.0, 1.0], [-p1 * e, 0.0]]
        d_equations_d_icu = [
            [0.0 for _ in icu],
            [-e if index == 1 else 0.0 for index in icu],
        ]
        return d_equations_d_state, d_equations_d_icu
    return jac


def make_bcnd_jac(icu):
    """boundary_conditions's own analytic derivative, matching int.f90's
    own DBC exactly - only p2's own icu column (if present) is
    nonzero, since the boundary residual depends on p2 alone.
    """
    def bcnd_jac(state_at_left, state_at_right, parameters):
        d_state_at_left = [[1.0, 0.0]]
        d_state_at_right = [[-1.0, 0.0]]
        d_icu = [[0.0 if index == 1 else -1.0 for index in icu]]
        return d_state_at_left, d_state_at_right, d_icu
    return bcnd_jac


def make_icnd_jac(icu):
    """integral_constraint's own analytic derivative, matching int.f90's
    own DINT exactly - the integrand depends on p3, which is never
    itself a continuation parameter in any run below, so its own
    icu-derivative is always zero regardless of what icu is.
    """
    def icnd_jac(state, state_at_previous_step, tangent, tangent_at_previous_step, parameters):
        d_state = [[1.0, 0.0]]
        d_icu = [[0.0 for _ in icu]]
        return d_state, d_icu
    return icnd_jac


def settings():
    return dict(
        ips=auto.IPS_GENERAL_BVP,  # continuing solutions of a general two-point boundary value problem
        ndim=2,                    # two state variables: u1, u2
        npar=3,                    # the model has three parameters: p1, p2, p3
        nbc=1,                     # one (non-separated) boundary condition
        nint=1,                    # one integral constraint
        nmx=40,                    # stop after at most 40 computed points (per run)
        ntst=5, ncol=4, iad=3,     # mesh discretization settings
        ilp=1,                     # detect folds (essential - this is the point being restarted from)
        isp=1,                     # detect ordinary special points, including folds
        mxbf=10,                   # max branch points to auto-trace from a branch point; positive traces mxbf in both directions, negative traces abs(mxbf) in one
        iads=1,                    # let Auto-07p adapt its step size automatically
        itmx=8, itnw=5, nwtn=3,    # Auto-07p's own Newton-iteration tuning constants
        jac=1,                     # use the analytic Jacobian below - see this module's own docstring for why
        ds=0.01,                   # initial step size along the branch
        dsmin=0.001, dsmax=2.0,    # allowed range for the (adapted) step size
        rl0=-1e300, rl1=1e300,     # no bound beyond uzr/uzstop below
        a0=-1e300, a1=1e300,       # no bound on the solution measure
        epsl=1e-6, epsu=1e-6, epss=1e-4,  # convergence tolerances
        iid=2,                     # write regular diagnostic output to fort.9
        iplt=0,                    # report the L2-norm as the solution measure (Auto-07p's own default)
    )


def main():
    icu1 = [1]
    print("Run 1: continuing in p1 alone to find a fold...")
    result = auto.run(
        bratu_periodic, starting_point, settings(), icu=icu1,
        bcnd=boundary_conditions, icnd=integral_constraint,
        jac=make_jac(icu1), bcnd_jac=make_bcnd_jac(icu1), icnd_jac=make_icnd_jac(icu1),
        uzr={1: [1.0, 3.0]}, thl=THL,
    )
    fold = next(
        point for point in result.branches[0].points
        if point.point_type == auto.PointType.FOLD
    )
    print(f"Found a fold at p1 = {fold.parameters[0]:.6f}\n")

    icu2 = [1, 2]
    settings_2 = settings()
    print("Run 2: restarting from the fold with p2 also freed (generating starting data)...")
    generated = auto.restart(
        bratu_periodic, settings_2, icu=icu2, restart_point=fold,
        bcnd=boundary_conditions, icnd=integral_constraint,
        jac=make_jac(icu2), bcnd_jac=make_bcnd_jac(icu2), icnd_jac=make_icnd_jac(icu2),
        thl=THL,
    )
    starting = next(point for point in generated.branches[0].points if point.is_labeled)
    print(f"Stage 1 produced {len(generated.branches[0].points)} points, ending at "
          f"p1 = {starting.parameters[0]:.6f} - not the locus itself yet.\n")

    print("Run 3: restarting again from that point (the real fold locus)...")
    locus = auto.restart(
        bratu_periodic, settings_2, icu=icu2, restart_point=starting,
        bcnd=boundary_conditions, icnd=integral_constraint,
        jac=make_jac(icu2), bcnd_jac=make_bcnd_jac(icu2), icnd_jac=make_icnd_jac(icu2),
        uzr={1: [3.0]}, thl=THL,
    )
    points = locus.branches[0].points
    print(f"Computed {len(points)} points along the fold locus:\n")
    print(f"{'p1':>10}  {'p2':>10}  {'max u1':>10}  {'max u2':>10}")
    for point in points:
        if point.point_type.name == "REGULAR":
            continue
        p1, p2 = point.parameters
        max_u1, max_u2 = point.state
        print(f"{p1:10.6f}  {p2:10.6f}  {max_u1:10.6f}  {max_u2:10.6f}  ({point.point_type.name})")

    ax = diagrams.bifurcation_diagram(result, x=0, y="solution_measure")
    diagrams.bifurcation_diagram(locus, x=0, y="solution_measure", ax=ax, legend=False)
    ax.set_xlabel("p1")
    ax.set_ylabel("L2-norm (solution measure)")
    ax.set_title("int: nonseparated boundary value problem fold locus")
    plt.show()


if __name__ == "__main__":
    main()
