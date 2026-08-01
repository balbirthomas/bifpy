"""Continuing solutions of Bratu's equation, a general boundary value
problem, with bifpy's Auto Python API (bifpy.auto), and
finding its famous fold.

This is a direct port of Auto-07p's own "exp" demo (see
examples/auto/README.md for the full demo correspondence table) - the
first bifpy example for IPS_GENERAL_BVP, Auto-07p's problem type for
general boundary value problems: models defined not just by an
equation of motion (func, the same callback every other problem type
bifpy supports also uses) but also by conditions the solution must
satisfy at the two ends of its domain (bcnd, new to this problem
type - see bifpy.auto._worker's own docstring for its calling convention).
It also uses the real demo's own c.exp parnames/unames AUTO-constants,
so icu and every parameter/state value below is addressed by name
("lambda", "u", "v").

The model, Bratu's equation, is a classic nonlinear boundary value
problem:

    u''(x) + lambda * exp(u(x)) = 0,  for x in [0, 1]
    u(0) = 0, u(1) = 0

written below as a first-order system (func returns u' and v', where
v = u'):

    u'(x) = v(x)
    v'(x) = -lambda * exp(u(x))

with the boundary conditions u(0) = 0 and u(1) = 0 supplied via bcnd,
evaluated at the state at the two ends of the domain.

Bratu's equation is famous for having, depending on lambda, zero, one
or two solutions: for lambda below a critical value lambda_c, there
are two (one "small", with a shallow bump, and one "large", peaking
much higher); above lambda_c, physically, none (a hint that the
underlying model - here, unrelated to bifpy, a simplified combustion
or gravitational-equilibrium problem, depending on the field - breaks
down); and at exactly lambda_c, the two solutions merge in a fold
(turning point) that this example finds directly, without knowing its
value ahead of time - only that continuing the "small" solution
family, starting from lambda=0 (where u=0 solves the equation
trivially), Auto-07p's own fold detection should locate it exactly
where the well-known closed-form value predicts,
lambda_c ~= 3.513830719.

Ends by plotting the solution family with bifpy.diagrams.bifurcation_diagram:
lambda against the L2-norm solution measure, matching the real demo's
own default PLAUT04 view exactly (confirmed directly in its own
plaut04.rc, shipped alongside exp.f90/c.exp): a 2D bifurcation diagram
("3DBif = No"), "X/Y Axis Bifurcation = 0, 1". That same plaut04.rc
also asks for its own label-based coloring ("Coloring Method
Bifurcation = -2"), but PLAUT04's own bifurcation-diagram drawing code
has no case for that coloring method at all (unlike its solution-
diagram code, which does) - selecting it there reads colors from an
array PLAUT04 never actually wrote, so what comes out is different
every time the same run is drawn again, not a fixed convention this
example could reproduce (see
nonlinear_ode_eigenvalue_branch_switching.py's own docstring for the
same PLAUT04 behavior, confirmed there in detail). This example uses
bifurcation_diagram's own default coloring instead ("type", which
distinguishes the FOLD marker from the ordinary curve without
implying any stability information this problem type does not
actually have - IPS_GENERAL_BVP is not one of the problem types
Auto-07p itself evaluates stability for, so every point here is
results.Stability.NOT_EVALUATED).

Run this example with:

    source .venv/bin/activate
    python examples/auto/bratu_equation_fold_continuation.py
"""

import math

import matplotlib.pyplot as plt

from bifpy import auto, diagrams

KNOWN_CRITICAL_LAMBDA = 3.513830719


def bratu_equation(state, parameters):
    """Bratu's equation, written as a first-order system: the state
    holds u (the solution) and v (its derivative); parameters holds
    lambda.
    """
    u, v = state[0], state[1]
    lam = parameters[0]
    return [v, -lam * math.exp(u)]


def starting_point(state, parameters, normalized_time):
    """Sets bifpy's starting point: the trivial solution u = 0 (which
    solves Bratu's equation exactly whenever lambda = 0), the family's
    natural starting point before continuing lambda upward.
    """
    parameters[0] = 0.0
    state[0] = 0.0
    state[1] = 0.0


def boundary_conditions(state_at_left, state_at_right, parameters):
    """The two boundary conditions Bratu's equation imposes: u = 0 at
    both ends of the domain, x = 0 (state_at_left) and x = 1
    (state_at_right). Returns one residual per condition, each driven
    to zero the same way bratu_equation's own equations are.
    """
    return [state_at_left[0], state_at_right[0]]


def main():
    # Matches the real demo's own c.exp: parnames = {1: 'lambda'},
    # unames = {1: 'u', 2: 'v'}.
    parnames = {1: "lambda"}
    unames = {1: "u", 2: "v"}

    settings = dict(
        ips=auto.IPS_GENERAL_BVP,  # continuing solutions of a general boundary value problem
        ndim=2,                    # two state variables: u and v = u'
        npar=1,                    # the model has one parameter: lambda
        nbc=2,                     # two boundary conditions: u(0) = 0 and u(1) = 0
        nint=0,                    # no integral constraints
        nmx=100,                   # stop after at most 100 computed points
        ntst=10, ncol=4, iad=3,    # mesh: 10 intervals, 4 collocation points each, re-adapted every 3 steps
        ilp=1,                     # detect folds (turning points) - this is what finds lambda_c
        isp=1,                     # detect branch points and folds (not Hopf-style points, not meaningful for a BVP)
        mxbf=10,                   # max branch points to auto-trace from a branch point; positive traces mxbf in both directions, negative traces abs(mxbf) in one
        iads=1,                    # let Auto-07p adapt its step size automatically
        itmx=8, itnw=5, nwtn=3,    # Auto-07p's own Newton-iteration tuning constants
        jac=0,                     # let Auto-07p compute the equations' Jacobian itself
        ds=0.01,                   # initial step size along the branch
        dsmin=0.001, dsmax=0.2,    # allowed range for the (adapted) step size
        rl0=-1e300, rl1=1e300,     # no bound on lambda - rely on the fold itself, and nmx, to stop
        a0=-1e300, a1=1e300,       # no bound on the solution measure
        epsl=1e-7, epsu=1e-7, epss=1e-4,  # convergence tolerances
    )

    result = auto.run(
        bratu_equation, starting_point, settings, icu=["lambda"], bcnd=boundary_conditions,
        parnames=parnames, unames=unames,
    )

    points = result.branches[0].points
    print(f"Computed {len(points)} points along Bratu's equation's solution family:")
    print()
    print(f"{'lambda':>12}  {'point type':<20}")
    for point in points[::10]:
        print(f"{point.parameters['lambda']:12.6f}  {point.point_type.name:<20}")

    print()
    fold = next(p for p in points if p.point_type.name == "FOLD")
    print(
        f"Fold found at lambda = {fold.parameters['lambda']:.9f} "
        f"(closed-form value: {KNOWN_CRITICAL_LAMBDA:.9f}) - "
        f"beyond this point, Bratu's equation has no solution at all."
    )

    ax = diagrams.bifurcation_diagram(result, x="lambda", y="solution_measure")
    ax.set_xlabel("lambda")
    ax.set_ylabel("L2-norm (solution measure)")
    ax.set_title("exp: Bratu's equation")
    plt.show()


if __name__ == "__main__":
    main()
