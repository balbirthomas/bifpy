"""Continuing a one-parameter family of optimal-control extrema of a
boundary value problem, finding a branch point where a second family
of extrema bifurcates, then widening the set of free design
parameters twice in succession, each time promoting a previously-fixed
model parameter to a genuinely free one - with bifpy's Auto Python API
(bifpy.auto).

This is a direct port of Auto-07p's own "obv" demo (see
examples/auto/README.md for the full demo correspondence table) - same
model and settings as the real demo's own four-run script
(obv.f90/c.obv/c.obv.1-4/obv.auto). Unlike
sphere_optimization_multistage_continuation.py's own `opt` demo (which
lets Auto-07p's own `IPS_OPTIMIZATION` machinery build the adjoint
(costate) equations and Lagrange-multiplier normalization
automatically from a plain objective function), this demo writes the
whole optimal-control extended system by hand, as an ordinary general
BVP (`IPS=4`) - the technique `IPS_OPTIMIZATION` itself cannot reach,
since it only applies to plain algebraic/equilibrium systems, not
boundary value problems.

The underlying control problem: among all solutions of

    u1' = u2
    u2' = -p1 * exp(P),  P = u1 + p2*u1^2 + p3*u1^4

on [0, 1] with u1(0) = u1(1) = 0 (p1, p2, p3 are PAR(1)-PAR(3)),
subject to an isoperimetric bound on the design parameters
(0.1*(p1^2 + p2^2 + p3^2) <= PAR(10), one of this demo's own five
integral constraints below), find the one that maximizes (u1(t) - 1)^2
integrated over the domain (a measure of how far u1 gets from 1) -
this is Pontryagin's minimum-principle formulation of that problem:
u3, u4 (the remaining two state components) are the *adjoint*
(costate) variables for u1, u2 respectively, u3' = -u4 is their own
half of the adjoint equation, and integral_constraints below's own
five equations are the rest of the Karush-Kuhn-Tucker stationarity
conditions - the same kind of extended system `opt`'s own docstring
already explains for `IPS_OPTIMIZATION`'s automatic version, written
out explicitly here instead. PAR(15) is the Lagrange multiplier for
the isoperimetric bound; PAR(13), PAR(14) fix the adjoint variables'
own boundary values; PAR(16) is u3(1)^2 (the costate's own endpoint
value, used as a bookkeeping quantity, not a genuine physical
parameter); PAR(17), PAR(18) are the multipliers for p2 and p3's own
stationarity conditions, meaningful only once those parameters are
genuinely free (Run 3 and Run 4 respectively).

For every run below, `NBC=6` (six boundary conditions) and `NINT=5`
(five integral constraints) together fix the number of genuinely free
parameters at exactly `NBC + NINT - NDIM + 1 = 8` (the general BVP
free-parameter count Auto-07p's manual's own "Free Parameters" chapter
gives) - unlike `opt`'s own restarts, which *grow* `icu`'s own length
by one entry at each stage, every restart below keeps `icu` at exactly
8 entries, only ever *substituting* which parameter occupies one
particular slot: p2 (PAR(2)) replaces PAR(16) in Run 3, and p3
(PAR(3)) replaces PAR(17) in Run 4 - each substitution promoting one
more of the model's own design parameters (p2, then p3) from fixed to
free, in exchange for a bookkeeping parameter the earlier stage no
longer needs to solve for.

Run 1 continues the family of one-parameter (p1 alone free among the
model's own design parameters) extrema in PAR(10) (the isoperimetric
bound itself), finding three branch points - places where the bound
becomes tight enough for a second, genuinely different family of
extrema to bifurcate off the first. Run 2 branch-switches from the
first of those (`ISW=-1`, five steps only - just enough to move
genuinely away from the first family) onto that second family. Run 3
restarts from there (`ISW=1`, an ordinary restart, not a branch
switch - the same "restart with a different set of free parameters"
idiom `opt`'s own docstring already establishes), substituting p2 for
PAR(16) as described above, continuing until three `uzr`-labeled
points are found (each a point where the substituted-out parameters
PAR(17) or PAR(18) - the ones being solved for as multipliers, not
design variables - cross zero) and reaching Auto-07p's own `NMX`
bound. Run 4 restarts from the second of those three `uzr` points,
substituting p3 for PAR(17), continuing further under the same widened
freedom.

Every value below matches the real installed Auto-07p (the auto-07p
Debian package) running obv.auto unmodified, digit for digit.

Ends by plotting all four runs together with bifpy.diagrams.bifurcation_diagram:
their own shared first icu entry (PAR(10), the isoperimetric bound)
against the solution measure (IPLT=0 in c.obv - the standard L2-norm).
obv ships no plaut04.rc of its own and its own obv.auto never calls
plot() either - this matches abc's own axis choice (a plain 2D
bifurcation diagram, first icu entry against the solution measure), the
same default this directory already uses whenever a real demo has no
view of its own to match. Uses coloring="type" rather than stability -
IPS_GENERAL_BVP has no evaluated stability, matching
bratu_equation_fold_continuation.py's own reasoning.

Run this example with:

    source .venv/bin/activate
    python examples/auto/optimal_control_boundary_value_continuation.py
"""

import math

import matplotlib.pyplot as plt

from bifpy import auto, diagrams


def optimal_control_equations(state, parameters):
    """The right-hand side of the state equations (u1, u2) and the
    adjoint (costate) equations (u3, u4) - see this module's own
    docstring for what each represents. parameters holds p1, p2, p3
    (PAR(1)-PAR(3)) and PAR(15) (the isoperimetric bound's own
    Lagrange multiplier), matching Auto-07p's own obv demo's own FUNC.
    """
    u1, u2, u3, u4 = state
    p1, p2, p3 = parameters[0], parameters[1], parameters[2]
    lam = parameters[14]
    p = u1 + p2 * u1 ** 2 + p3 * u1 ** 4
    e = math.exp(p)
    return [
        u2,
        -p1 * e,
        p1 * e * (1 + 2 * p2 * u1 + 4 * p3 * u1 ** 3) * u4 + lam * 2 * (u1 - 1.0),
        -u3,
    ]


def starting_point(state, parameters, normalized_time):
    """Sets bifpy's starting point: p1=0.001 (p2=p3=0, the unreacted
    default), PAR(10)=1.0 (the isoperimetric bound), state 0
    everywhere - exactly Auto-07p's own obv demo's own STPNT.
    normalized_time is not used directly here (the starting guess is
    the same constant point everywhere on the domain, quickly
    overwritten by Auto-07p's own corrector).
    """
    parameters[0] = 0.001
    parameters[9] = 1.0
    state[0] = state[1] = state[2] = state[3] = 0.0


def boundary_conditions(state_at_left, state_at_right, parameters):
    """u1(0) = u1(1) = 0 (the state equations' own two-point BVP),
    u3(0) = PAR(13), u4(0) = 0, u3(1) = -PAR(14), u4(1) = 0 (the
    adjoint equations' own boundary conditions) - matching Auto-07p's
    own obv demo's own BCND exactly.
    """
    u1_0, u2_0, u3_0, u4_0 = state_at_left
    u1_1, u2_1, u3_1, u4_1 = state_at_right
    par13, par14 = parameters[12], parameters[13]
    return [u1_0, u1_1, u3_0 - par13, u4_0, u3_1 + par14, u4_1]


def integral_constraints(state, state_at_previous_step, tangent, tangent_at_previous_step, parameters):
    """The five remaining Karush-Kuhn-Tucker stationarity/bookkeeping
    equations this module's own docstring describes - matching
    Auto-07p's own obv demo's own ICND exactly. state_at_previous_step/
    tangent/tangent_at_previous_step are not needed here (none of
    these constraints depend on the solution's own rate of change).
    """
    u1, u2, u3, u4 = state
    p1, p2, p3 = parameters[0], parameters[1], parameters[2]
    bound = parameters[9]
    lam, costate_endpoint, mult_p2, mult_p3 = parameters[14], parameters[15], parameters[16], parameters[17]
    p = u1 + p2 * u1 ** 2 + p3 * u1 ** 4
    e = math.exp(p)
    return [
        u3 ** 2 - costate_endpoint,
        bound - (u1 - 1.0) ** 2 - 0.1 * (p1 ** 2 + p2 ** 2 + p3 ** 2),
        -e * u4 - lam * 0.2 * p1,
        -p1 * e * u1 ** 2 * u4 - lam * 0.2 * p2 - mult_p2,
        -p1 * e * u1 ** 4 * u4 - lam * 0.2 * p3 - mult_p3,
    ]


def print_points(points, columns):
    for point in points:
        if point.point_type.name == "REGULAR":
            continue
        parameter_values = "  ".join(f"{name}={point.parameters[index]:11.6f}" for name, index in columns)
        print(f"  {point.point_type.name:<20}  label={point.label:<3}  {parameter_values}")


def main():
    base = dict(
        ips=auto.IPS_GENERAL_BVP,  # continuing solutions of a general two-point boundary value problem
        ndim=4,                    # four state variables: u1, u2 (state) and u3, u4 (adjoint/costate)
        npar=18,                   # the model's own 18 parameters, including the design variables, multipliers and bookkeeping values above
        nbc=6,                     # six boundary conditions: u1(0), u1(1), and both adjoint variables at each end
        nint=5,                    # five integral constraints: the isoperimetric bound and four stationarity/bookkeeping equations
        ntst=10, ncol=4, iad=3,    # mesh discretization settings
        ilp=0,                     # fold detection off - this branch's own interesting points are all branch points, not folds
        isp=2,                     # detect every kind of special point Auto-07p knows about, including branch points
        mxbf=3,                    # max branch points to auto-trace from a branch point; positive traces mxbf in both directions, negative traces abs(mxbf) in one
        iads=1,                    # let Auto-07p adapt its step size automatically
        itmx=10, itnw=5, nwtn=3,   # Auto-07p's own Newton-iteration tuning constants
        jac=0,                     # let Auto-07p compute the equations' Jacobian itself
        ds=-0.01,                  # initial step size along the branch (negative throughout every run below)
        dsmin=0.01, dsmax=0.5,     # allowed range for the (adapted) step size
        rl0=-1e300, rl1=1e300,     # no bound on the primary continuation parameter
        a0=-1e300, a1=1e300,       # no bound on the solution measure
        epsl=1e-7, epsu=1e-7, epss=1e-4,  # convergence tolerances
        iid=2,                     # write regular diagnostic output to fort.9
        iplt=0,                    # report the L2-norm as the solution measure (Auto-07p's own default)
        npr=150,                   # print (at most) every 150th point - in practice, never, since every run below stops well before that
    )
    uzr = {16: 1.0, 17: 0.0, 18: 0.0}

    print("Run 1: continuing the one-parameter extremum family in PAR(10)...")
    icu_1 = [10, 1, 16, 17, 18, 13, 14, 15]
    result_1 = auto.run(
        optimal_control_equations, starting_point, dict(base, nmx=40), icu=icu_1,
        bcnd=boundary_conditions, icnd=integral_constraints, uzr=uzr,
    )
    columns_1 = [("PAR(10)", 0), ("p1", 1), ("PAR(16)", 2), ("PAR(17)", 3), ("PAR(18)", 4)]
    print_points(result_1.branches[0].points, columns_1)
    branch_point = next(
        point for point in result_1.branches[0].points if point.point_type == auto.PointType.BRANCH_POINT
    )

    print("\nRun 2: branch-switching onto the second extremum family...")
    result_2 = auto.restart(
        optimal_control_equations, dict(base, nmx=5), icu=icu_1, restart_point=branch_point,
        isw=-1, bcnd=boundary_conditions, icnd=integral_constraints, uzr=uzr,
    )
    print_points(result_2.branches[0].points, columns_1)
    seed_3 = result_2.branches[0].points[-1]

    print("\nRun 3: substituting p2 for PAR(16) among the free parameters...")
    icu_3 = [10, 1, 2, 17, 18, 13, 14, 15]
    result_3 = auto.restart(
        optimal_control_equations, dict(base, nmx=100), icu=icu_3, restart_point=seed_3,
        isw=1, bcnd=boundary_conditions, icnd=integral_constraints, uzr=uzr,
    )
    columns_3 = [("PAR(10)", 0), ("p1", 1), ("p2", 2), ("PAR(17)", 3), ("PAR(18)", 4)]
    print_points(result_3.branches[0].points, columns_3)
    seed_4 = [
        point for point in result_3.branches[0].points
        if point.point_type == auto.PointType.USER_SPECIFIED_VALUE
    ][1]

    print("\nRun 4: substituting p3 for PAR(17) among the free parameters...")
    icu_4 = [10, 1, 2, 3, 18, 13, 14, 15]
    result_4 = auto.restart(
        optimal_control_equations, dict(base, nmx=25), icu=icu_4, restart_point=seed_4,
        isw=1, bcnd=boundary_conditions, icnd=integral_constraints, uzr=uzr,
    )
    columns_4 = [("PAR(10)", 0), ("p1", 1), ("p2", 2), ("p3", 3), ("PAR(18)", 4)]
    print_points(result_4.branches[0].points, columns_4)

    branches = [
        branch
        for result in (result_1, result_2, result_3, result_4)
        for branch in result.branches
    ]
    ax = diagrams.bifurcation_diagram(branches, x=0, y="solution_measure")
    ax.set_xlabel("PAR(10)")
    ax.set_title("obv: optimal-control boundary value problem")
    plt.show()


if __name__ == "__main__":
    main()
