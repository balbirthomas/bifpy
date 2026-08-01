"""Continuing the trivial solution of a linear ODE eigenvalue problem,
finding the branch points where a nontrivial eigenfunction crosses it,
branch-switching at the first one onto that eigenfunction's own
amplitude family, then continuing a two-parameter curve of eigenvalues
from a specific point of that family - with bifpy's Auto Python API
(bifpy.auto).

This is a direct port of Auto-07p's own "lin" demo (see
examples/auto/README.md for the full demo correspondence table) - same
model, boundary/integral conditions, and continuation settings as the
real demo's own lin.f90/c.lin, following its own lin.auto three-run
structure exactly. nonlinear_ode_eigenvalue_branch_switching.py's own
docstring (bvp) already cites this exact linear eigenvalue problem by
name, as the linearization its own trivial branch reduces to - this is
that problem itself, as its own real demo.

The model is a linear ODE eigenvalue problem:

    u1' = u2
    u2' = -(p1*pi)^2 * u1

on [0, 1], with boundary conditions u1(0) = p2, u1(1) = 0 and an
integral constraint integral(u1^2) dt = p3 over the same domain -
p3 is the eigenfunction's own squared L2 norm, not an independently
meaningful physical quantity, the same "pin a free parameter to a
diagnostic integral" idiom
nonlinear_ode_eigenvalue_branch_switching.py's own p2 already
establishes for a different integral.

u1 = u2 = 0 solves this exactly for any p1, whenever p2 = 0 (the
boundary condition u1(0) = p2 forces p2 = 0 along the trivial branch,
since u1 is identically 0 there) - Run 1 continues exactly this
trivial solution in p1 and p3 (p3 stays 0 throughout, for the same
reason p2 does), finding four branch points before its own UZSTOP
bound (p1 = 5) is reached, at exactly p1 = n for n = 1 through 4 (a
nontrivial eigenfunction sin(n*pi*t) exists there - the same
closed-form eigenvalues
nonlinear_ode_eigenvalue_branch_switching.py's own docstring already
describes for its own linearized trivial branch).

Run 2 branch-switches (ISW=-1) at the first branch point (p1 = 1) onto
the bifurcating family - since the model is exactly linear, this
"family" is not a nonlinear deformation of the eigenfunction's own
shape (there is none to have) but simply that same eigenfunction
sin(pi*t) at every possible amplitude: p1 itself stays fixed at
exactly 1 the whole way, while p3 (the amplitude's own squared norm)
increases from 0, continued until it reaches 1 (Auto-07p's own
UZSTOP={3: 1.0}, inherited unchanged from Run 1's own settings, not
reset here).

Run 3 restarts from that p3 = 1 point, reconfiguring icu to continue
p1 and p2 instead (p3 now fixed, ISW=1, an ordinary restart, not
another branch-switch) - a genuine two-parameter curve of eigenvalues,
each one a nontrivial solution whose left boundary value p2 need no
longer be exactly 0. This run terminates once the solution measure
(the L2-norm, Auto-07p's own default) exceeds Run 2's own A1=5.0
bound, inherited unchanged into Run 3 - not a UZR/UZSTOP-triggered
point, an ordinary end point.

Every value below matches the real installed Auto-07p (the auto-07p
Debian package) running lin.auto unmodified.

Ends by plotting two panels with bifpy.diagrams.bifurcation_diagram:
p1 against the L2-norm solution measure. lin ships no plaut04.rc of
its own - this matches abc's own axis choice (a plain 2D bifurcation
diagram, first icu entry against the L2-norm), the same default this
directory already uses whenever a real demo has no view of its own to
match; lin.auto itself saves Runs 1+2 to one file ("lin") and Run 3 to
a separate one ("2p") - the left panel overlays the former, the right
panel is the latter, matching that same file grouping rather than
combining all three into one panel just because every run happens to
share p1 as its own icu[0]. Uses coloring="type" rather than
stability - IPS_GENERAL_BVP has no evaluated stability, matching
bratu_equation_fold_continuation.py's own reasoning.

Run this example with:

    source .venv/bin/activate
    python examples/auto/linear_ode_eigenvalue_continuation.py
"""

import math

import matplotlib.pyplot as plt

from bifpy import auto, diagrams


def linear_eigenvalue_problem(state, parameters):
    """The right-hand side of the linear ODE eigenvalue problem,
    evaluated at the given state (containing u1, u2) and parameters
    (containing p1, p2, p3, in that order - matching Auto-07p's own
    lin demo). Only p1 (the eigenvalue) appears in the equations
    themselves - p2/p3 only ever appear in boundary_conditions/
    integral_constraint below.
    """
    u1, u2 = state[0], state[1]
    p1 = parameters[0]
    return [u2, -((p1 * math.pi) ** 2) * u1]


def boundary_conditions(state_at_left, state_at_right, parameters):
    """u1(0) = p2 and u1(1) = 0 - matching Auto-07p's own lin demo's
    own BCND.
    """
    return [state_at_left[0] - parameters[1], state_at_right[0]]


def integral_constraint(state, state_at_previous_step, tangent, tangent_at_previous_step, parameters):
    """integral(u1^2) dt = p3 over the whole domain - pinning p3 to
    the eigenfunction's own squared L2 norm - matching Auto-07p's own
    lin demo's own ICND. state_at_previous_step/tangent/
    tangent_at_previous_step are not needed for this constraint (they
    matter for one that depends on the solution's own rate of change,
    not this one).
    """
    return [state[0] ** 2 - parameters[2]]


def starting_point(state, parameters, normalized_time):
    """Sets bifpy's starting point: the trivial solution u1 = u2 = 0,
    at p1 = p2 = p3 = 0 - exactly Auto-07p's own lin demo's own STPNT.
    normalized_time is not used directly here (the trivial solution is
    the same, 0, everywhere on the domain).
    """
    parameters[0] = 0.0
    parameters[1] = 0.0
    parameters[2] = 0.0
    state[0] = 0.0
    state[1] = 0.0


def print_points(points, columns):
    for point in points:
        if point.point_type.name == "REGULAR":
            continue
        parameter_values = "  ".join(f"{name}={point.parameters[index]:10.6f}" for name, index in columns)
        print(f"  {point.point_type.name:<20}  label={point.label:<3}  {parameter_values}  "
              f"max(u1,u2)=({point.state[0]:.6f}, {point.state[1]:.6f})")


def main():
    settings = dict(
        ips=auto.IPS_GENERAL_BVP,  # continuing solutions of a general two-point boundary value problem
        ndim=2,                    # two state variables: u1, u2
        npar=3,                    # the model has three parameters: p1, p2, p3
        nbc=2,                     # two boundary conditions: u1(0)=p2, u1(1)=0
        nint=1,                    # one integral constraint
        nmx=100,                   # stop after at most 100 computed points (per run)
        ntst=5, ncol=4, iad=3,     # mesh discretization settings - run 2 below overrides ntst to 6
        ilp=0,                     # folds are not exercised by this example
        isp=2,                     # detect every kind of special point Auto-07p knows about, including branch points
        mxbf=10,                   # max branch points to auto-trace from a branch point; positive traces mxbf in both directions, negative traces abs(mxbf) in one
        iads=1,                    # let Auto-07p adapt its step size automatically
        itmx=8, itnw=5, nwtn=3,    # Auto-07p's own Newton-iteration tuning constants
        jac=0,                     # let Auto-07p compute the equations' Jacobian itself
        ds=0.2,                    # initial step size along the branch
        dsmin=0.001, dsmax=0.2,    # allowed range for the (adapted) step size - run 2 below overrides dsmax to 0.5
        rl0=-1e300, rl1=1e300,     # no bound beyond uzstop below
        a0=-1e300, a1=1e300,       # no bound on the solution measure - run 2 below overrides a1 to 5.0
        epsl=1e-6, epsu=1e-6, epss=1e-4,  # convergence tolerances
        iid=2,                     # write regular diagnostic output to fort.9
        iplt=0,                    # report the L2-norm as the solution measure (Auto-07p's own default)
    )
    uzstop = {3: 1.0, 1: 5.0}

    print("Run 1: continuing the trivial solution in p1 (an eigenvalue) and p3 "
          "(pinned at 0 while u1 is identically 0)...")
    result_1 = auto.run(
        linear_eigenvalue_problem, starting_point, settings, icu=[1, 3],
        bcnd=boundary_conditions, icnd=integral_constraint, uzstop=uzstop,
    )
    branch_points = [p for p in result_1.branches[0].points if p.point_type == auto.PointType.BRANCH_POINT]
    print(f"  Found {len(branch_points)} branch points, at exactly the closed-form eigenvalues n=1..4:")
    for n, point in enumerate(branch_points, start=1):
        print(f"    BP{n}: p1 = {point.parameters[0]:.6f} (exact: {n})")

    print("\nRun 2: branch-switching at the first branch point onto the eigenfunction's own amplitude family...")
    settings_2 = dict(settings, ntst=6, dsmax=0.5, a1=5.0)
    result_2 = auto.restart(
        linear_eigenvalue_problem, settings_2, icu=[1, 3], restart_point=branch_points[0],
        isw=-1, bcnd=boundary_conditions, icnd=integral_constraint, uzstop=uzstop,
    )
    print_points(result_2.branches[0].points, [("p1", 0), ("p3", 1)])
    uz_point = next(p for p in result_2.branches[0].points if p.point_type == auto.PointType.USER_SPECIFIED_VALUE)

    print("\nRun 3: continuing a two-parameter curve of eigenvalues (p1, p2) from that point...")
    settings_3 = dict(settings_2, ntst=5)
    result_3 = auto.restart(
        linear_eigenvalue_problem, settings_3, icu=[1, 2], restart_point=uz_point,
        isw=1, bcnd=boundary_conditions, icnd=integral_constraint, uzstop=uzstop,
    )
    print_points(result_3.branches[0].points, [("p1", 0), ("p2", 1)])

    fig, (lin_axes, twop_axes) = plt.subplots(1, 2, figsize=(14, 7))
    diagrams.bifurcation_diagram(result_1, x=0, y="solution_measure", ax=lin_axes)
    diagrams.bifurcation_diagram(result_2, x=0, y="solution_measure", ax=lin_axes, legend=False)
    lin_axes.set_xlabel("p1")
    lin_axes.set_ylabel("L2-norm (solution measure)")
    lin_axes.set_title("Runs 1+2: eigenvalues and the first amplitude family")

    diagrams.bifurcation_diagram(result_3, x=0, y="solution_measure", ax=twop_axes)
    twop_axes.set_xlabel("p1")
    twop_axes.set_ylabel("L2-norm (solution measure)")
    twop_axes.set_title("Run 3: two-parameter curve of eigenvalues")

    fig.suptitle("lin: linear ODE eigenvalue problem")
    plt.show()


if __name__ == "__main__":
    main()
