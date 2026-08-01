"""Continuing the trivial solution of a nonlinear boundary value
problem under a deliberately coarse, fixed mesh - showing the
resulting discretization error in the branch points found - then
branch-switching onto one bifurcating, genuinely nonlinear branch with
bifpy's Auto Python API (bifpy.auto).

This is a direct port of Auto-07p's own "ext" demo (see
examples/auto/README.md for the full demo correspondence table) - same
model, parameter names/order, and continuation settings as the real
demo's own ext.f90/c.ext, including its own deliberately coarse,
non-adaptive mesh (NTST=8, NCOL=2, IAD=0 - Auto-07p's own automatic
mesh redistribution turned off entirely). The manual's own name for
this demo is "Spurious Solutions to BVP" - the coarse mesh is the
whole point being illustrated, not an oversight to work around.

The model is:

    u1' = u2
    u2' = -(p1*pi)^2 * sin(u1 + u1^2 + u1^3)

on [0, 1], with boundary conditions u1(0) = 0, u1(1) = 0. u1 = u2 = 0
solves this exactly for any p1 (the sine term vanishes identically at
u1 = 0), so the first run below continues exactly this trivial
solution in p1. Because the nonlinearity vanishes along this whole
branch, the branch points found along it are governed by the same
linear eigenvalue problem "lin" and
nonlinear_ode_eigenvalue_branch_switching.py's own trivial branch
already establish: a nontrivial eigenfunction exists at exactly
p1 = n for every positive integer n. With Auto-07p's own default
adaptive meshing this would be found to high precision; here, with
NTST=8, NCOL=2, and adaptive remeshing turned off, each branch point
found is measurably off from its true integer value - a small but
genuine and repeatable discretization error, growing with n, that is
this demo's own point to illustrate.

**A naming subtlety worth being explicit about.** The real demo's own
second run branch-switches from "BP3" - Auto-07p's own by-occurrence
convention (the same one STOP=['LP3'] or bifpy.auto's own stop=['LP3']
use): the *third* branch point found, not the point literally labeled
"3". Here the third branch point found is label 4 (the second-found
branch point is label 3, itself very close to p1 = 2, one lower than
its own by-occurrence number - an easy point to conflate, and the
reason bifpy.auto's own documentation and this example both make the
distinction explicit rather than relying on Auto-07p's own printed
label number matching a spoken-aloud "BP3").

The bifurcating branch itself, once switched onto (ISW=-1, with the
mesh resolution also increased to NCOL=3 for this second run only,
exactly matching the real demo's own second run), is genuinely
nonlinear - no closed form - so its own values below are a direct,
digit-for-digit cross-check against the real installed Auto-07p.

Ends by plotting both runs together with bifpy.diagrams.bifurcation_diagram:
p1 against the L2-norm solution measure. ext ships no plaut04.rc of
its own - this matches abc's own (a plain 2D bifurcation diagram, its
first icu entry against the L2-norm), the same default this directory
already uses whenever a real demo has no view of its own to match,
except for its own coloring: bifurcation_diagram's own default
coloring="type" is used instead of "stability", since IPS_GENERAL_BVP
(this demo's own problem type, like nonlinear_ode_eigenvalue_branch_switching.py's
own "bvp" and bratu_equation_fold_continuation.py's own "exp") is not
one Auto-07p itself evaluates stability for - every point here is
results.Stability.NOT_EVALUATED.

Run this example with:

    source .venv/bin/activate
    python examples/auto/ext_spurious_bvp_solutions.py
"""

import math

import matplotlib.pyplot as plt

from bifpy import auto, diagrams


def spurious_bvp(state, parameters):
    """The right-hand side of the model - see this module's own
    docstring. state holds (u1, u2), parameters holds p1.
    """
    u1, u2 = state[0], state[1]
    p1 = parameters[0]
    p = u1 + u1 ** 2 + u1 ** 3
    q = (p1 * math.pi) ** 2
    return [u2, -q * math.sin(p)]


def starting_point(state, parameters, normalized_time):
    """Sets bifpy's starting point: the trivial solution u1 = u2 = 0,
    at p1 = 0 - exactly Auto-07p's own ext demo's own STPNT.
    normalized_time is not used directly here (the trivial solution is
    the same, 0, everywhere on the domain).
    """
    parameters[0] = 0.0
    state[0] = 0.0
    state[1] = 0.0


def boundary_conditions(state_at_left, state_at_right, parameters):
    """u1(0) = 0 and u1(1) = 0 - matching Auto-07p's own ext demo's
    own BCND.
    """
    return [state_at_left[0], state_at_right[0]]


def main():
    settings = dict(
        ips=auto.IPS_GENERAL_BVP,  # continuing solutions of a general two-point boundary value problem
        ndim=2,                    # two state variables: u1, u2
        npar=1,                    # the model has one parameter: p1
        nbc=2,                     # two boundary conditions: u1(0)=0, u1(1)=0
        nint=0,                    # no integral constraints
        nmx=500,                   # stop after at most 500 computed points
        ntst=8, ncol=2, iad=0,     # deliberately coarse, fixed mesh - see this module's own docstring
        ilp=0,                     # no folds to detect on the trivial branch
        isp=2,                     # detect every kind of special point Auto-07p knows about, including branch points
        mxbf=3,                    # matching the real demo's own MXBF=3 - inert here (general BVP never reads it), matching real Auto-07p exactly
        iads=1,                    # let Auto-07p adapt its step size automatically
        itmx=10, itnw=5, nwtn=3,   # Auto-07p's own Newton-iteration tuning constants
        jac=0,                     # let Auto-07p compute the equations' Jacobian itself
        ds=0.1,                    # initial step size along the branch
        dsmin=0.0001, dsmax=0.2,   # allowed range for the (adapted) step size
        rl0=-1e300, rl1=1e300,     # no bound beyond uzstop below
        a0=-1e300, a1=1e300,       # no bound on the solution measure
        epsl=1e-7, epsu=1e-7, epss=1e-4,  # convergence tolerances
        iid=2,                     # write regular diagnostic output to fort.9
        iplt=0,                    # report the L2-norm as the solution measure (Auto-07p's own default)
    )

    print("Run 1: continuing the trivial solution in p1, detecting bifurcations...")
    result = auto.run(
        spurious_bvp, starting_point, settings, icu=[1],
        bcnd=boundary_conditions, uzstop={1: 6.0},
    )
    branch_points = [
        point for point in result.branches[0].points
        if point.point_type == auto.PointType.BRANCH_POINT
    ]
    print(f"Found {len(branch_points)} branch points; the coarse, fixed mesh makes each one "
          f"measurably (not just numerically-noise-level) off its true integer value:")
    for n, point in enumerate(branch_points, start=1):
        print(f"  BP{n} (label {point.label}): p1 = {point.parameters[0]:.6f} (exact eigenvalue: {n})")

    # BP3 (Auto-07p's own by-occurrence convention - the third branch
    # point found) is branch_points[2] here, not the point labeled "3"
    # - see this module's own docstring's naming subtlety.
    bp3 = branch_points[2]
    print(f"\n  -> BP3 (the third branch point found, label {bp3.label}), at p1 = {bp3.parameters[0]:.6f}\n")

    print("Run 2: branch-switching from BP3 onto the bifurcating nonlinear branch, "
          "at a finer mesh resolution (NCOL=3)...")
    switch_settings = dict(settings, ncol=3)
    switched = auto.restart(
        spurious_bvp, switch_settings, icu=[1], restart_point=bp3, isw=-1,
        bcnd=boundary_conditions, uzstop={1: 6.0},
    )
    points = switched.branches[0].points
    print(f"Computed {len(points)} points; labeled points:\n")
    print(f"{'p1':>10}  {'max u1':>10}  {'max u2':>10}  {'type':<20}")
    for point in points:
        if point.point_type.name == "REGULAR":
            continue
        p1 = point.parameters[0]
        max_u1, max_u2 = point.state
        print(f"{p1:10.6f}  {max_u1:10.6f}  {max_u2:10.6f}  {point.point_type.name:<20}")

    ax = diagrams.bifurcation_diagram(result, x=0, y="solution_measure")
    diagrams.bifurcation_diagram(switched, x=0, y="solution_measure", ax=ax, legend=False)
    ax.set_xlabel("p1")
    ax.set_ylabel("L2-norm (solution measure)")
    ax.set_title("ext: spurious solutions to a BVP under a coarse mesh")
    plt.show()


if __name__ == "__main__":
    main()
