"""Continuing the extrema of an objective function subject to a
constraint, with bifpy's Auto Python API (bifpy.auto).

This is a supplementary example - not a port of a specific Auto-07p
demo (see examples/auto/README.md for the full demo correspondence
table), though it shares Auto-07p's own "opt" demo's structure exactly
(the same "maximize a linear functional over a sphere" problem, just
in 2 variables here rather than opt's own 5, avoiding opt's own
multi-stage restart sequence - the first bifpy example for
IPS_OPTIMIZATION, Auto-07p's problem type for continuing the extrema
of an objective function.

Optimization introduces one new callback beyond func and stpnt: fopt
(the objective function itself, see bifpy.auto._worker's own docstring for
its convention) - func still just defines an algebraic constraint the
state and parameters must satisfy, exactly the way
algebraic_continuation.py's own func does. Auto-07p tracks the
objective's own value in its reserved parameter 10 (see
bifpy.auto.OBJECTIVE_FUNCTION_INDEX) as the
constrained system is continued, and reports a fold in it - detected
by the exact same fold-detection machinery cusp_fold_locus_continuation.py's
own fold uses - exactly where the objective function reaches a local
extremum.

The model: maximize f(x1, p) = x1 + p subject to the constraint
g(x1, p) = x1**2 + p**2 - 1 = 0 (x1 and p lying on the unit circle).
By the Cauchy-Schwarz inequality (or, equivalently, solving the
Lagrange condition grad(f) = lambda*grad(g) directly: 1 = lambda*2*x1
and 1 = lambda*2*p force x1 = p, and the constraint then forces
x1 = p = +/-1/sqrt(2)), the exact maximum is at x1 = p = 1/sqrt(2),
where f = sqrt(2) - bifpy is never told this formula, only the
constraint and the objective themselves, so recovering it numerically
is a genuine check that the whole system is working correctly.

Run this example with:

    source .venv/bin/activate
    python examples/auto/sphere_optimization_continuation.py
"""

import math

from bifpy import auto


def constraint(state, parameters):
    """The algebraic constraint x1**2 + p**2 - 1 = 0, evaluated at the
    given state (containing x1) and parameters (containing p) - the
    same convention every algebraic-style func uses; optimization does
    not change this.
    """
    x1 = state[0]
    p = parameters[0]
    return [x1 ** 2 + p ** 2 - 1]


def starting_point(state, parameters, normalized_time):
    """Sets bifpy's starting point: x1 = 1, p = 0, which does satisfy
    the constraint (1**2 + 0**2 - 1 == 0).
    """
    parameters[0] = 0.0
    state[0] = 1.0


def objective(state, parameters):
    """The objective function f(x1, p) = x1 + p, evaluated at the
    given state and parameters - Auto-07p continues this value itself
    (see this module's own docstring) and reports a fold in it exactly
    where it reaches a local extremum subject to the constraint above.
    """
    x1 = state[0]
    p = parameters[0]
    return x1 + p


def main():
    settings = dict(
        ips=auto.IPS_OPTIMIZATION,  # continuing the extrema of an objective function
        ndim=1,                    # one state variable: x1
        nicu=2,                    # continuing in two parameters: the objective's own value and p
        npar=auto.OBJECTIVE_FUNCTION_INDEX,  # must be at least 10 - see that constant's own docstring
        nbc=0, nint=0,             # unused for this problem type
        nmx=100,                   # stop after at most 100 computed points
        ntst=20, ncol=4, iad=3,    # unused for this problem type; Auto-07p's own defaults
        ilp=1,                     # detect folds - this is what finds the extremum
        isp=1,                     # detect branch points and folds
        mxbf=10,                   # max branch points to auto-trace from a branch point; positive traces mxbf in both directions, negative traces abs(mxbf) in one
        iads=1,                    # let Auto-07p adapt its step size automatically
        itmx=8, itnw=5, nwtn=3,    # Auto-07p's own Newton-iteration tuning constants
        jac=0,                     # let Auto-07p compute the equations' Jacobian itself
        ds=0.01,                   # initial step size along the branch
        dsmin=0.0001, dsmax=0.1,   # allowed range for the (adapted) step size
        rl0=-1e300, rl1=1e300,     # no bound on either free parameter
        a0=-1e300, a1=1e300,       # no bound on the solution measure
        epsl=1e-7, epsu=1e-7, epss=1e-5,  # convergence tolerances
    )

    # Continue in the objective's own reserved parameter (10) and in
    # p (parameter 1) together - listing 10 explicitly (even though
    # Auto-07p would force it into place regardless) is what makes
    # bifpy fill in p as this run's other free parameter correctly -
    # see OBJECTIVE_FUNCTION_INDEX's own docstring.
    icu = [auto.OBJECTIVE_FUNCTION_INDEX, 1]

    result = auto.run(
        constraint, starting_point, settings, icu=icu, fopt=objective,
    )

    points = result.branches[0].points
    print(f"Computed {len(points)} points along the constrained objective's own family:")
    print()
    print(f"{'f (bifpy)':>12}  {'p':>12}  {'x1':>12}  {'point type':<20}")
    for point in points[::10]:
        objective_value, p = point.parameters[0], point.parameters[1]
        x1 = point.state[0]
        print(f"{objective_value:12.6f}  {p:12.6f}  {x1:12.6f}  {point.point_type.name:<20}")

    print()
    fold = next(p for p in points if p.point_type.name == "FOLD")
    objective_value, p = fold.parameters[0], fold.parameters[1]
    x1 = fold.state[0]
    print(
        f"Fold (extremum) found at f = {objective_value:.6f} "
        f"(exact: {math.sqrt(2):.6f}), p = {p:.6f}, x1 = {x1:.6f} "
        f"(exact: both {1 / math.sqrt(2):.6f})."
    )


if __name__ == "__main__":
    main()
