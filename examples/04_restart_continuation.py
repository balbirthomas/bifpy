"""Continuing the locus of a fold in two parameters, by restarting
from a fold found while continuing an algebraic system in one, with
bifpy.

This example follows on from example 01: instead of just continuing a
family of solutions to an algebraic equation as one parameter varies,
it asks a different question - given a fold (a point where the
solution curve turns back on itself, also called a limit point or a
saddle-node bifurcation) found along such a curve, how does that
fold's own location move as a *second* parameter is also allowed to
vary? Tracing this out is a genuinely different, higher-dimensional
object than the original solution curve: not a curve of solutions, but
a curve of folds. bifpy (via Auto-07p) computes this by restarting a
continuation from the fold's own exact location, rather than starting
over from a fresh guess.

The model is the textbook "cusp normal form":

    mu + lambda*x - x^3 = 0

For lambda > 0, this equation has three real solutions for x over some
range of mu, and one outside it - the boundary between the two is
exactly two folds, whose location is known in closed form:

    mu = +/- (2 / (3*sqrt(3))) * lambda**1.5

This is the classic "cusp catastrophe" curve: plotting it in the
(lambda, mu) plane traces out the cusp shape the whole family of
models is named after. bifpy is never told this formula - it only
ever sees the equation above - so recovering it numerically is a
genuine check that restarting a continuation is working correctly, not
just that nothing crashes.

NOTE ON API MATURITY: bifpy does not yet have its intended, polished
public API (a "Model"/"Problem" style interface - see docs/TODO.md if
you are following bifpy's development for what is planned). This
example therefore calls bifpy's current internal interface (the
underscore-prefixed bifpy._process and bifpy._capi modules) directly.
It will be rewritten to use the public API once that exists.

Run this example with:

    source .venv/bin/activate
    python examples/04_restart_continuation.py
"""

from bifpy import _capi, _process, results


def equation(state, parameters):
    """The right-hand side of the cusp normal form, evaluated at the
    given state (containing x) and parameters (containing mu and
    lambda, in that order).
    """
    x = state[0]
    mu, lam = parameters[0], parameters[1]
    return [mu + lam * x - x ** 3]


def starting_point(state, parameters, normalized_time):
    """Sets bifpy's starting point for the first, single-parameter
    run: the origin, at mu = 0, with lambda fixed at 1 (not itself
    continued in this first run - see main() for where it becomes a
    second free parameter). normalized_time is not meaningful for an
    algebraic system - this example does not use it.
    """
    state[0] = 0.0
    parameters[0] = 0.0
    parameters[1] = 1.0


def main():
    settings = dict(
        ips=_capi.IPS_ALGEBRAIC_SYSTEM,  # continuing solutions of an algebraic equation
        ndim=1,                    # one state variable: x
        nicu=1,                    # continuing in one parameter for now: mu
        npar=2,                    # the model has two parameters: mu and lambda
        nmx=100,                   # stop after at most 100 computed points
        ntst=20, ncol=4, iad=3,    # unused for an algebraic system; Auto-07p's own defaults
        ilp=1,                     # detect folds (essential - this is the point being restarted from)
        isp=2,                     # detect every kind of special point Auto-07p knows about
        iads=1,                    # let Auto-07p adapt its step size automatically
        itmx=9, itnw=5, nwtn=3,    # Auto-07p's own Newton-iteration tuning constants
        jac=0,                     # let Auto-07p compute the equation's Jacobian itself
        ds=0.1,                    # initial step size along the branch
        dsmin=0.001, dsmax=0.5,    # allowed range for the (adapted) step size
        rl0=-1.0, rl1=1.0,         # stop once mu leaves the range [-1, 1]
        a0=-1e300, a1=1e300,       # no bound on the solution measure
        epsl=1e-7, epsu=1e-7, epss=1e-5,  # convergence tolerances
    )

    print("Continuing in mu (lambda fixed at 1) to find a fold...")
    result = _process.run_continuation(equation, starting_point, settings, icu=[1])

    fold = next(
        point
        for branch in result.branches
        for point in branch.points
        if point.point_type == results.PointType.FOLD
    )
    print(f"Found a fold at mu = {fold.parameters[0]:.6f}, x = {fold.state[0]:.6f}\n")

    print("Restarting from that fold with lambda also freed, to trace the fold locus...")
    locus_settings = dict(settings)
    locus_settings["nicu"] = 2       # now continuing in two parameters: mu and lambda
    locus_settings["rl0"] = -100.0   # bounds on the *principal* continuation parameter
    locus_settings["rl1"] = 100.0    # (mu, still icu[0] - see below) for this second run
    locus = _process.restart_continuation(
        equation, locus_settings, icu=[1, 2], restart_point=fold,
    )

    points = locus.branches[0].points
    print(f"Computed {len(points)} points along the fold locus:\n")
    print(f"{'mu':>12}  {'lambda':>12}  {'x':>12}")
    for point in points[::10]:
        mu, lam = point.parameters[0], point.parameters[1]
        print(f"{mu:12.6f}  {lam:12.6f}  {point.state[0]:12.6f}")


if __name__ == "__main__":
    main()
