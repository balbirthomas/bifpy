"""Continuing the trivial solution family of a nonlinear ODE eigenvalue
problem, finding the branch point where a nontrivial eigenfunction
crosses it, then branch-switching there onto that eigenfunction's own
amplitude family - with bifpy's Auto Python API (bifpy.auto).

This is a direct port of Auto-07p's own "nep" demo (see
examples/auto/README.md for the full demo correspondence table) - same
model, boundary conditions, and continuation settings as the real
demo's own nep.f90/c.nep.1/c.nep.2, following its own nep.auto two-run
structure exactly (including its own "loop over every branch point
found, switch each way" idiom - here there is only ever one to find,
the same structural idiom
nonlinear_ode_eigenvalue_branch_switching.py's own bvp demo and
chemical_reaction_chain_hopf_continuation.py's own abc demo already
establish for a Hopf-point version of it).

The model is:

    u1' = u2
    u2' = -p2*u1
    u3' = -u2^2/2 - p2

on [0, 1], with boundary conditions u1(0) = 0, u1(1) = 0, u3(0) = p1
and u3(1) = -p1 - no integral constraint. u1/u2's own equations are
exactly linear in u1/u2 themselves (the same linear ODE eigenvalue
problem linear_ode_eigenvalue_continuation.py's own lin demo already
ports, with p2 here playing p1's own role there) - u3 is a purely
auxiliary variable, driven by u2 and p2 but never feeding back into
u1/u2, whose only purpose is to tie p1 to it via the boundary
conditions above; "nonlinear" (the real demo's own name for it) refers
to u3's own u2^2 term, not to u1/u2's own dynamics.

u1 = u2 = 0 solves u1/u2's own two equations exactly for any p2 - u3
then evolves linearly, u3(t) = p1 - p2*t (from u3' = -p2, u3(0) = p1),
and its own right boundary condition u3(1) = -p1 forces p2 = 2*p1
identically along this trivial branch. Run 1 continues this trivial
branch in p1 (with p2 = 2*p1 following automatically), finding one
branch point at p1 = pi^2/2 (p2 = pi^2 there) - a nontrivial
eigenfunction sin(pi*t) exists at exactly p2 = pi^2 (the first
closed-form eigenvalue linear_ode_eigenvalue_continuation.py's own
docstring already describes for the same u1/u2 equations, here
reached via p2 = 2*p1 rather than being continued directly).

Run 2 branch-switches (ISW=-1) at that branch point onto the
bifurcating family - since u1/u2's own equations are exactly linear,
this family is, again, simply that same eigenfunction sin(pi*t) at
every possible amplitude: p2 stays fixed at exactly pi^2 the whole
way, while p1 (tied to u3's own boundary values, not the eigenvalue
itself here) increases as the amplitude grows, labelled at p1 = 6, 8
and 10 (Auto-07p's own UZR={1: [2, 4, 6, 8]}, inherited unchanged from
Run 1, only fires for the two targets still ahead of the branch's own
p1 = pi^2/2 ~= 4.9348 starting point) before Auto-07p's own
UZSTOP={1: 10.0} (also inherited unchanged) ends the run.

Every value below matches the real installed Auto-07p (the auto-07p
Debian package) running nep.auto unmodified.

Ends by plotting both branches together with bifpy.diagrams.bifurcation_diagram,
on the same p1/p2 axes as the real demo's own default PLAUT04 view (its
own plaut04.rc: "Graph Type = 1", "3D = No", "X/Y Axis Bifurcation =
0, 5" - PLAUT04's own raw column 5 and bifpy's own icu-relative y=1
both mean PAR(2), i.e. p2, here). That same plaut04.rc also asks for
its own label-based coloring ("Coloring Method = -2"), which
nonlinear_ode_eigenvalue_branch_switching.py's own docstring already
explains PLAUT04's own bifurcation-diagram drawing code has no real
case for (reading colors from an array it never wrote, different every
time the same run is drawn again). This example uses coloring="branch"
instead, the same fallback that docstring settles on: Auto-07p's own
genuine branch numbering gives the trivial branch continued in Run 1
branch number 1, and the bifurcating family from Run 2 branch number 2,
so the two are drawn in two colors, distinguishing "trivial" from
"bifurcating" the same way Auto-07p's own branch numbers already do.

Run this example with:

    source .venv/bin/activate
    python examples/auto/nonlinear_ode_eigenvalue_boundary_switching.py
"""

import matplotlib.pyplot as plt

from bifpy import auto, diagrams


def nonlinear_eigenvalue_problem(state, parameters):
    """The right-hand side of the nonlinear ODE eigenvalue problem,
    evaluated at the given state (containing u1, u2, u3) and
    parameters (containing p1, p2, in that order - matching Auto-07p's
    own nep demo). Only p2 appears in the equations themselves - p1
    only ever appears in boundary_conditions below.
    """
    u2 = state[1]
    p2 = parameters[1]
    return [state[1], -p2 * state[0], -u2 ** 2 / 2 - p2]


def boundary_conditions(state_at_left, state_at_right, parameters):
    """u1(0) = 0, u1(1) = 0, u3(0) = p1 and u3(1) = -p1 - matching
    Auto-07p's own nep demo's own BCND.
    """
    p1 = parameters[0]
    return [state_at_left[0], state_at_right[0], state_at_left[2] - p1, state_at_right[2] + p1]


def starting_point(state, parameters, normalized_time):
    """Sets bifpy's starting point: the trivial solution u1=u2=u3=0,
    at p1=p2=0 - exactly Auto-07p's own nep demo's own STPNT.
    normalized_time is not used directly here (the trivial solution is
    the same, 0, everywhere on the domain).
    """
    parameters[0] = 0.0
    parameters[1] = 0.0
    state[0] = 0.0
    state[1] = 0.0
    state[2] = 0.0


def print_points(points, columns):
    for point in points:
        if point.point_type.name == "REGULAR":
            continue
        parameter_values = "  ".join(f"{name}={point.parameters[index]:10.6f}" for name, index in columns)
        print(f"  {point.point_type.name:<15}  label={point.label:<3}  {parameter_values}  "
              f"max(u1,u2,u3)=({point.state[0]:.6f}, {point.state[1]:.6f}, {point.state[2]:.6f})")


def main():
    settings = dict(
        ips=auto.IPS_GENERAL_BVP,  # continuing solutions of a general two-point boundary value problem
        ndim=3,                    # three state variables: u1, u2, u3
        npar=2,                    # the model has two parameters: p1, p2
        nbc=4,                     # four boundary conditions: u1(0)=0, u1(1)=0, u3(0)=p1, u3(1)=-p1
        nint=0,                    # no integral constraints
        nmx=100,                   # stop after at most 100 computed points (per run)
        ntst=10, ncol=4, iad=3,    # mesh discretization settings
        ilp=1,                     # detect folds (this model has none along the way, but harmless to ask)
        isp=2,                     # detect every kind of special point Auto-07p knows about, including branch points
        mxbf=10,                   # max branch points to auto-trace from a branch point; positive traces mxbf in both directions, negative traces abs(mxbf) in one
        iads=1,                    # let Auto-07p adapt its step size automatically
        itmx=8, itnw=5, nwtn=3,    # Auto-07p's own Newton-iteration tuning constants
        jac=0,                     # let Auto-07p compute the equations' Jacobian itself
        ds=0.1,                    # initial step size along the branch
        dsmin=0.001, dsmax=0.5,    # allowed range for the (adapted) step size
        rl0=-1e300, rl1=1e300,     # no bound beyond uzstop below
        a0=-1e300, a1=1e300,       # no bound on the solution measure
        epsl=1e-6, epsu=1e-6, epss=1e-4,  # convergence tolerances
        iid=2,                     # write regular diagnostic output to fort.9
        iplt=3,                    # report max(u3) as the solution measure (Auto-07p's own IPLT=3 - a positive value reports max of that coordinate, rather than the L2-norm every other example in this directory uses)
    )
    uzr = {1: [2.0, 4.0, 6.0, 8.0]}
    uzstop = {1: 10.0}
    columns = [("p1", 0), ("p2", 1)]

    print("Run 1: continuing the trivial solution in p1 (p2 = 2*p1 follows automatically)...")
    result_1 = auto.run(
        nonlinear_eigenvalue_problem, starting_point, settings, icu=[1, 2],
        bcnd=boundary_conditions, uzr=uzr, uzstop=uzstop,
    )
    print_points(result_1.branches[0].points, columns)
    branch_point = next(p for p in result_1.branches[0].points if p.point_type == auto.PointType.BRANCH_POINT)
    print(f"  -> branch point at p1 = {branch_point.parameters[0]:.6f} (exact: pi^2/2)")

    print("\nRun 2: branch-switching at that branch point onto the eigenfunction's own amplitude family...")
    result_2 = auto.restart(
        nonlinear_eigenvalue_problem, settings, icu=[1, 2], restart_point=branch_point,
        isw=-1, bcnd=boundary_conditions, uzr=uzr, uzstop=uzstop,
    )
    print_points(result_2.branches[0].points, columns)

    branches = list(result_1.branches) + list(result_2.branches)
    ax = diagrams.bifurcation_diagram(branches, x=0, y=1, coloring="branch")
    ax.set_xlabel("p1")
    ax.set_ylabel("p2")
    ax.set_title("nep: nonlinear ODE eigenvalue problem, boundary-condition branch switching")
    plt.show()


if __name__ == "__main__":
    main()
