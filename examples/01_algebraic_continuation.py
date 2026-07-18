"""Continuing a simple algebraic equation with bifpy.

This example demonstrates bifpy's most basic capability: following how
the solution to an algebraic equation changes as one of its parameters
varies. This is the same kind of question as "solve for u in terms of
p" - except done incrementally and numerically rather than
symbolically, which is also what lets Auto-07p notice and report
anything qualitatively interesting that happens along the way (this
particular example has nothing interesting happen; a future example
will show one that does).

The equation used here is:

    f(u, p) = u**2 - p = 0

Solving this by hand gives u = sqrt(p) for p >= 0 (taking the positive
root). bifpy is never told this formula - it only ever sees the
equation itself - so recovering this curve numerically, point by
point, is a genuine (if simple) check that the whole system is working
correctly.

NOTE ON API MATURITY: bifpy does not yet have its intended, polished
public API (a "Model"/"Problem" style interface - see docs/TODO.md if
you are following bifpy's development for what is planned). This
example therefore calls bifpy's current internal interface (the
underscore-prefixed bifpy._process module) directly. It will be
rewritten to use the public API once that exists.

Run this example with:

    source .venv/bin/activate
    python examples/01_algebraic_continuation.py
"""

from bifpy import _capi, _process


def equation(state, parameters):
    """The left-hand side of f(u, p) = u**2 - p, evaluated at the
    given state (containing u) and parameters (containing p).

    Auto-07p calls this repeatedly as it follows the solution curve,
    to measure how well a candidate (state, parameters) pair
    satisfies the equation - it is trying to drive this value to
    zero.
    """
    u = state[0]
    p = parameters[0]
    return [u ** 2 - p]


def starting_point(state, parameters, normalized_time):
    """Sets the point bifpy begins following the solution curve from:
    u = 1, p = 1, which does satisfy the equation (1**2 - 1 == 0).

    normalized_time is not meaningful for an algebraic system like
    this one (there is no notion of time) - it is only ever 0 here,
    and this example does not use it. It matters for a periodic
    orbit's starting point instead - see a future example.
    """
    state[0] = 1.0
    parameters[0] = 1.0


def main():
    settings = dict(
        ips=_capi.IPS_ALGEBRAIC_SYSTEM,  # continuing solutions of an algebraic equation
        ndim=1,                    # one state variable: u
        nicu=1,                    # continuing in one parameter: p
        npar=1,                    # the model has one parameter: p
        nmx=100,                   # stop after at most 100 computed points
        ntst=20, ncol=4, iad=3,    # unused for an algebraic system; Auto-07p's own defaults
        ilp=1,                     # detect folds (turning points)
        isp=2,                     # detect every kind of special point Auto-07p knows about
        iads=1,                    # let Auto-07p adapt its step size automatically
        itmx=9, itnw=5, nwtn=3,    # Auto-07p's own Newton-iteration tuning constants
        jac=0,                     # let Auto-07p compute the equation's Jacobian itself
        ds=0.1,                    # initial step size along the curve
        dsmin=0.001, dsmax=0.5,    # allowed range for the (adapted) step size
        rl0=0.0, rl1=10.0,         # stop once p leaves the range [0, 10]
        a0=-1e300, a1=1e300,       # no bound on the solution measure
        epsl=1e-7, epsu=1e-7, epss=1e-5,  # convergence tolerances
    )

    result = _process.run_continuation(
        equation, starting_point, settings, icu=[1]
    )

    points = result.branches[0].points
    print(f"Computed {len(points)} points along the curve u = sqrt(p):")
    print()
    print(f"{'p':>12}  {'u (bifpy)':>12}  {'sqrt(p) (exact)':>16}  {'point type':<20}")
    for point in points:
        p = point.parameters[0]
        u = point.state[0]
        print(f"{p:12.6f}  {u:12.6f}  {p ** 0.5:16.6f}  {point.point_type.name:<20}")


if __name__ == "__main__":
    main()
