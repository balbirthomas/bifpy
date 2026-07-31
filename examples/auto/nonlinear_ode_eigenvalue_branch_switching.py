"""Continuing the trivial solution of a nonlinear ODE eigenvalue
problem, finding every branch point where a nontrivial solution
crosses it, then branch-switching at each one (in both directions) to
follow the family of nontrivial solutions bifurcating there - with
bifpy's Auto Python API (bifpy.auto).

This is a direct port of Auto-07p's own "bvp" demo (see
examples/auto/README.md for the full demo correspondence table) - same
model, parameter names/order, and continuation settings as the real
demo's own bvp.f90/c.bvp, including its own "loop over every branch
point found, switch each way" structure (bvp.auto's own Python for
loop). The core branch-switching technique itself (ISW=-1 at a general
BVP's own branch point) is the same one
tests/test_general_bvp_branch_point_switching.py already verifies in
isolation for a single branch point - this example instead follows the
real demo's own complete structure: every branch point in range, both
directions each.

The model is a nonlinear ODE eigenvalue problem:

    u1' = u2
    u2' = -(p1*pi)^2*u1 + u1^2

on [0, 1], with boundary conditions u1(0) = 0, u1(1) = 0 and an
integral constraint integral(u1 - p2) dt = 0 over the same domain -
driving u1's own average value to exactly p2 (the first example in
this directory to use one - see the Auto-07p manual's own "Free
Parameters" chapter for why an integral constraint needs its own extra
free parameter, here p2, the same way a boundary condition needs one
per NBC).

u1 = u2 = 0 solves this exactly for any p1, whenever p2 = 0 (the
quadratic nonlinearity vanishes identically at u1 = 0) - the first run
below continues exactly this trivial solution in p1 (with p2 free but
pinned at 0 by the integral constraint itself, since a domain-wide
average of 0 is the only way to satisfy it while u1 stays identically
0). Because the nonlinearity vanishes along this whole branch, the
branch points found along it are governed by the *exact same linear*
eigenvalue problem as "lin"'s own u1'' = -(p1*pi)^2*u1 (a genuine, if
simpler, ODE eigenvalue problem in its own right - see
examples/auto/README.md's own General BVP category for where a
literal port of "lin" would live): a nontrivial eigenfunction
sin(n*pi*t) exists at exactly p1 = n, for every positive integer n -
this example finds five of them (n = 1 through 5), each a genuine
BRANCH_POINT, at exactly the closed-form value.

The *bifurcating* branch itself, once switched onto (ISW=-1 - see
tests/test_general_bvp_branch_point_switching.py's own docstring for
the exact same technique first verified in isolation), is genuinely
nonlinear - no closed form - so its own values below are a direct,
digit-for-digit cross-check against the real installed Auto-07p, not
a closed-form derivation. Every branch point is switched in *both*
directions (increasing and decreasing p2), matching the real demo's
own run(solution)/run(solution, DS='-') pair - on two of the ten
resulting branches (from BP3 and BP5, continued towards decreasing
p2), the nonlinearity is strong enough to produce a genuine FOLD (a
point where the branch turns back in p1) before continuing on, exactly
where the real demo's own output shows one too.

Ends by plotting every branch together with
bifpy.diagrams.bifurcation_diagram, on the same p1/p2 axes as the real
demo's own default PLAUT04 view (its own plaut04.rc: "Graph Type = 1",
"3D = No", "X/Y Axis Bifurcation = 0, 4" - PLAUT04's own raw column 4
and bifpy's own icu-relative y=1 both mean PAR(2), i.e. p2, here).
That same plaut04.rc also asks for its own label-based coloring
("Coloring Method = -2"), but PLAUT04's own bifurcation-diagram drawing
code has no case for that coloring method at all (unlike its solution-
diagram code, which does) - selecting it there reads colors from an
array PLAUT04 never actually wrote, so what comes out is different
every time the same run is drawn again, not a fixed convention this
example could reproduce. This example uses coloring="branch" instead:
Auto-07p's own genuine branch numbering (not something bifpy invents)
gives the trivial branch continued in Run 1 branch number 1, and every
branch-switched family from Run 2 branch number 2 (ISW=-1 always
starts the new branch counting from the run it switches within, so
each of the ten independently continues as branch 2 relative to its
own restart) - so the trunk and its ten bifurcating offshoots are drawn
in two colors, distinguishing "trivial" from "bifurcating" the same way
Auto-07p's own branch numbers already do.

Run this example with:

    source .venv/bin/activate
    python examples/auto/nonlinear_ode_eigenvalue_branch_switching.py
"""

import math

import matplotlib.pyplot as plt

from bifpy import auto, diagrams

UZR = {2: [-6.0, -3.0, 3.0, 6.0]}
UZSTOP = {1: [0.0, 5.5], 2: [-9.0, 9.0]}


def eigenvalue_problem(state, parameters):
    """The right-hand side of the nonlinear ODE eigenvalue problem,
    evaluated at the given state (containing u1, u2) and parameters
    (containing p1, p2, in that order - matching Auto-07p's own bvp
    demo).
    """
    u1, u2 = state[0], state[1]
    p1 = parameters[0]
    return [u2, -((p1 * math.pi) ** 2) * u1 + u1 ** 2]


def starting_point(state, parameters, normalized_time):
    """Sets bifpy's starting point: the trivial solution u1 = u2 = 0,
    at p1 = p2 = 0 - exactly Auto-07p's own bvp demo's own STPNT.
    normalized_time is not used directly here (the trivial solution is
    the same, 0, everywhere on the domain).
    """
    parameters[0] = 0.0
    parameters[1] = 0.0
    state[0] = 0.0
    state[1] = 0.0


def boundary_conditions(state_at_left, state_at_right, parameters):
    """u1(0) = 0 and u1(1) = 0 - matching Auto-07p's own bvp demo's
    own BCND.
    """
    return [state_at_left[0], state_at_right[0]]


def integral_constraint(state, state_at_previous_step, tangent, tangent_at_previous_step, parameters):
    """integral(u1 - p2) dt = 0 over the whole domain - driving u1's
    own average value to p2 - matching Auto-07p's own bvp demo's own
    ICND. state_at_previous_step/tangent/tangent_at_previous_step are
    not needed for this constraint (they matter for one that depends
    on the solution's own rate of change, not this one).
    """
    return [state[0] - parameters[1]]


def main():
    settings = dict(
        ips=auto.IPS_GENERAL_BVP,  # continuing solutions of a general two-point boundary value problem
        ndim=2,                    # two state variables: u1, u2
        npar=2,                    # the model has two parameters: p1, p2
        nbc=2,                     # two boundary conditions: u1(0)=0, u1(1)=0
        nint=1,                    # one integral constraint
        nmx=200,                   # stop after at most 200 computed points (per run)
        ntst=20, ncol=4, iad=3,    # mesh discretization settings
        ilp=1,                     # detect folds (this model's own bifurcating branches sometimes have one)
        isp=2,                     # detect every kind of special point Auto-07p knows about, including branch points
        mxbf=10,                   # max branch points to auto-trace from a branch point; positive traces mxbf in both directions, negative traces abs(mxbf) in one
        iads=1,                    # let Auto-07p adapt its step size automatically
        itmx=8, itnw=5, nwtn=3,    # Auto-07p's own Newton-iteration tuning constants
        jac=0,                     # let Auto-07p compute the equations' Jacobian itself
        ds=0.2,                    # initial step size along the branch
        dsmin=0.001, dsmax=0.2,    # allowed range for the (adapted) step size
        rl0=-1e300, rl1=1e300,     # no bound beyond uzstop below
        a0=-1e300, a1=1e300,       # no bound on the solution measure
        epsl=1e-7, epsu=1e-7, epss=1e-5,  # convergence tolerances
        iid=0,                     # no diagnostic fort.9 output needed here
        iplt=0,                    # report the L2-norm as the solution measure (Auto-07p's own default)
    )

    print("Run 1: continuing the trivial solution in p1 (p2 pinned at 0 by the integral constraint)...")
    result = auto.run(
        eigenvalue_problem, starting_point, settings, icu=[1, 2],
        bcnd=boundary_conditions, icnd=integral_constraint, uzstop={1: [0.0, 5.5]},
    )
    branch_points = [
        point for point in result.branches[0].points
        if point.point_type == auto.PointType.BRANCH_POINT
    ]
    print(f"Found {len(branch_points)} branch points, at exactly the closed-form eigenvalues:")
    for n, point in enumerate(branch_points, start=1):
        print(f"  BP{n}: p1 = {point.parameters[0]:.6f} (exact: {n})")

    print("\nRun 2: branch-switching at each one, in both directions...")
    switch_settings = dict(settings, dsmax=10.0)
    switched_branches = []
    for n, branch_point in enumerate(branch_points, start=1):
        for ds, direction in [(0.2, "increasing p2"), (-0.2, "decreasing p2")]:
            switched = auto.restart(
                eigenvalue_problem, dict(switch_settings, ds=ds), icu=[1, 2],
                restart_point=branch_point, bcnd=boundary_conditions, icnd=integral_constraint,
                isw=-1, uzr=UZR, uzstop=UZSTOP,
            )
            switched_branches.extend(switched.branches)
            points = switched.branches[0].points
            print(f"\n  From BP{n} ({direction}): {len(points)} points")
            print(f"  {'p1':>10}  {'p2':>10}  {'max u1':>10}  {'max u2':>10}")
            for point in points:
                if point.point_type.name == "REGULAR":
                    continue
                p1, p2 = point.parameters
                max_u1, max_u2 = point.state
                print(f"  {p1:10.6f}  {p2:10.6f}  {max_u1:10.6f}  {max_u2:10.6f}  ({point.point_type.name})")

    # Matches the real demo's own default PLAUT04 view's own p1/p2 axes
    # (its own plaut04.rc: "X/Y Axis Bifurcation = 0, 4" - PLAUT04's own
    # raw column 4 and bifpy's own icu-relative y=1 both mean PAR(2)).
    # All branches (the trivial trunk plus every branch-switched family)
    # are passed to a single bifurcation_diagram call, not overlaid one
    # call per run the way other demos in this directory do - coloring
    # by branch_number (coloring="branch") only distinguishes categories
    # actually present within one call, and every switched run's own
    # single branch is independently numbered 2 relative to its own
    # restart, so only a single combined call sees both branch number 1
    # (the trunk) and 2 (every offshoot) together and colors them
    # differently.
    all_branches = list(result.branches) + switched_branches
    fig, ax = plt.subplots(figsize=(9, 7))
    diagrams.bifurcation_diagram(all_branches, x=0, y=1, ax=ax, coloring="branch")
    ax.set_xlabel("p1")
    ax.set_ylabel("p2")
    ax.set_title("bvp: nonlinear ODE eigenvalue problem")
    plt.show()


if __name__ == "__main__":
    main()
