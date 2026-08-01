"""Continuing a non-autonomous boundary value problem's own solution
family in its one free parameter, through a fold and back - with
bifpy's Auto Python API (bifpy.auto).

This is a direct port of Auto-07p's own "non" demo (see
examples/auto/README.md for the full demo correspondence table) - same
model, boundary conditions, and settings as the real demo's own single
run (non.f90/c.non).

The model is:

    u1' = u2
    u2' = -p * e^(x^3 * u1)
    x' = 1

on [0, 1], with boundary conditions u1(0) = 0, u1(1) = 0 and x(0) = 0
- x is not a physically meaningful state variable, only a way to make
the independent domain position (Auto-07p's own STPNT/PVLS-style T,
here needed *inside* the equations themselves, not just at the
boundary) available to func: since func itself is never given the
domain position directly, x' = 1 with x(0) = 0 forces x(t) = t exactly
at every point Auto-07p ever evaluates func at, turning an explicitly
"non-autonomous" (position-dependent) equation into an ordinary
autonomous one in three variables instead - the same trick this
demo's own name refers to.

Continuing in p from the trivial solution (u1 = u2 = 0 at p = 0, which
solves the equations for any p since the nonlinear term vanishes with
u1 = 0) finds a genuine fold as p increases, then turns back through
smaller p on the other side of it, ending once the solution measure
(the L2-norm, Auto-07p's own default) exceeds Auto-07p's own A1=100.0
bound - not a UZR/UZSTOP-triggered point, an ordinary end point.

Every value below matches the real installed Auto-07p (the auto-07p
Debian package) running non.auto unmodified.

Ends by plotting the branch with bifpy.diagrams.bifurcation_diagram: p
against the solution measure (IPLT=0 in c.non - the standard L2-norm),
showing the fold directly. non ships no plaut04.rc of its own and its
own non.auto never calls plot() either - this matches abc's own axis
choice (a plain 2D bifurcation diagram, first icu entry against the
solution measure), the same default this directory already uses
whenever a real demo has no view of its own to match. Uses
coloring="type" rather than stability - IPS_GENERAL_BVP has no
evaluated stability, matching bratu_equation_fold_continuation.py's own
reasoning.

Run this example with:

    source .venv/bin/activate
    python examples/auto/nonautonomous_boundary_value_continuation.py
"""

import math

import matplotlib.pyplot as plt

from bifpy import auto, diagrams


def nonautonomous_problem(state, parameters):
    """The right-hand side of the non-autonomous boundary value
    problem, evaluated at the given state (containing u1, u2, x) and
    parameters (containing p - matching Auto-07p's own non demo).
    """
    u1, u2, x = state[0], state[1], state[2]
    p = parameters[0]
    return [u2, -p * math.exp(x ** 3 * u1), 1.0]


def boundary_conditions(state_at_left, state_at_right, parameters):
    """u1(0) = 0, u1(1) = 0 and x(0) = 0 - matching Auto-07p's own non
    demo's own BCND (the third condition is what pins x(t) = t exactly,
    given x' = 1 above).
    """
    return [state_at_left[0], state_at_right[0], state_at_left[2]]


def starting_point(state, parameters, normalized_time):
    """Sets bifpy's starting point: the trivial solution u1 = u2 = 0,
    x = normalized_time (matching Auto-07p's own non demo's own STPNT,
    which sets U(3) to its own T argument directly - the domain
    position itself, at every mesh point), at p = 0.
    """
    parameters[0] = 0.0
    state[0] = 0.0
    state[1] = 0.0
    state[2] = normalized_time


def print_points(points):
    for point in points:
        if point.point_type.name == "REGULAR":
            continue
        p = point.parameters[0]
        max_u1, max_u2, max_x = point.state
        print(f"  {point.point_type.name:<20}  label={point.label:<3}  p={p:12.6f}  "
              f"max(u1,u2,x)=({max_u1:.6f}, {max_u2:.6f}, {max_x:.6f})")


def main():
    settings = dict(
        ips=auto.IPS_GENERAL_BVP,  # continuing solutions of a general two-point boundary value problem
        ndim=3,                    # three state variables: u1, u2, x
        npar=1,                    # the model has one parameter: p
        nbc=3,                     # three boundary conditions: u1(0)=0, u1(1)=0, x(0)=0
        nint=0,                    # no integral constraints
        nmx=50,                    # stop after at most 50 computed points
        ntst=10, ncol=4, iad=3,    # mesh discretization settings
        ilp=1,                     # detect folds - this branch has one
        isp=1,                     # detect ordinary special points
        mxbf=10,                   # max branch points to auto-trace from a branch point; positive traces mxbf in both directions, negative traces abs(mxbf) in one
        iads=1,                    # let Auto-07p adapt its step size automatically
        itmx=8, itnw=5, nwtn=3,    # Auto-07p's own Newton-iteration tuning constants
        jac=0,                     # let Auto-07p compute the equations' Jacobian itself
        ds=0.1,                    # initial step size along the branch
        dsmin=0.001, dsmax=5.0,    # allowed range for the (adapted) step size
        rl0=-1e300, rl1=1e300,     # no bound on p
        a0=-1e300, a1=100.0,       # upper bound on the solution measure - the run ends once this is exceeded
        epsl=1e-6, epsu=1e-6, epss=1e-4,  # convergence tolerances
        iid=2,                     # write regular diagnostic output to fort.9
        iplt=0,                    # report the L2-norm as the solution measure (Auto-07p's own default)
    )

    print("Continuing the solution branch in p...")
    result = auto.run(
        nonautonomous_problem, starting_point, settings, icu=[1],
        bcnd=boundary_conditions, uzr={1: [1.0, 3.0]},
    )
    print_points(result.branches[0].points)

    ax = diagrams.bifurcation_diagram(result, x=0, y="solution_measure")
    ax.set_xlabel("p")
    ax.set_title("non: non-autonomous boundary value problem")
    plt.show()


if __name__ == "__main__":
    main()
