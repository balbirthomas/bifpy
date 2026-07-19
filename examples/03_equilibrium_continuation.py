"""Continuing equilibria of a system of ODEs, and detecting a Hopf
bifurcation, with bifpy.

This example follows a family of steady states (equilibria) of a
system of ODEs as one of its parameters varies, the same kind of
question example 01 asked for an algebraic equation - except this
time, since the equations describe how a system evolves over time
rather than just a relationship that must hold, bifpy (via Auto-07p)
also works out whether each steady state is stable: whether a system
nudged slightly away from it drifts back, or moves further away.

The model is the textbook "supercritical Hopf normal form":

    x' = p*x - y - x*(x^2 + y^2)
    y' = x + p*y - y*(x^2 + y^2)

The origin (x, y) = (0, 0) is a steady state for every value of p (the
right-hand side of both equations is exactly zero there, regardless of
p). Linearizing the system at the origin gives the matrix
[[p, -1], [1, p]], whose eigenvalues are exactly p +/- i - so the
origin is a stable steady state for p < 0 and an unstable one for
p > 0, with a Hopf bifurcation exactly at p = 0: the point where a
family of small periodic oscillations branches off (see example 02 for
what following such a family of periodic orbits itself looks like).
bifpy is never told any of this - it only ever sees the two equations
above - so recovering the exact bifurcation location and the exact
stability transition numerically is a genuine check that the whole
system is working correctly.

NOTE ON API MATURITY: bifpy does not yet have its intended, polished
public API (a "Model"/"Problem" style interface - see docs/TODO.md if
you are following bifpy's development for what is planned). This
example therefore calls bifpy's current internal interface (the
underscore-prefixed bifpy._process and bifpy._capi modules) directly.
It will be rewritten to use the public API once that exists.

Run this example with:

    source .venv/bin/activate
    python examples/03_equilibrium_continuation.py
"""

from bifpy import _capi, _process


def equation(state, parameters):
    """The right-hand side of the model's two equations, evaluated at
    the given state (containing x and y) and parameters (containing
    p).
    """
    x, y = state[0], state[1]
    p = parameters[0]
    return [
        p * x - y - x * (x ** 2 + y ** 2),
        x + p * y - y * (x ** 2 + y ** 2),
    ]


def starting_point(state, parameters, normalized_time):
    """Sets bifpy's starting point: the origin, at p = -1 (where it is
    stable). normalized_time is not meaningful for an equilibrium (an
    equilibrium is a single point, not a whole orbit - see example 02
    for a problem type where it matters) - it is only ever 0 here, and
    this example does not use it.
    """
    state[0] = 0.0
    state[1] = 0.0
    parameters[0] = -1.0


def main():
    settings = dict(
        ips=_capi.IPS_EQUILIBRIUM,  # continuing equilibria of a system of ODEs
        ndim=2,                    # two state variables: x and y
        nicu=1,                    # continuing in one parameter: p
        npar=1,                    # the model has one parameter: p
        nmx=50,                    # stop after at most 50 computed points
        ntst=20, ncol=4, iad=3,    # unused for an equilibrium; Auto-07p's own defaults
        ilp=1,                     # detect folds (turning points)
        isp=2,                     # detect every kind of special point Auto-07p knows about, including Hopf bifurcations
        iads=1,                    # let Auto-07p adapt its step size automatically
        itmx=9, itnw=5, nwtn=3,    # Auto-07p's own Newton-iteration tuning constants
        jac=0,                     # let Auto-07p compute the equations' Jacobian itself
        ds=0.1,                    # initial step size along the branch
        dsmin=0.001, dsmax=0.3,    # allowed range for the (adapted) step size
        rl0=-1.0, rl1=1.0,         # stop once p leaves the range [-1, 1]
        a0=-1e300, a1=1e300,       # no bound on the solution measure
        epsl=1e-7, epsu=1e-7, epss=1e-5,  # convergence tolerances
    )

    result = _process.run_continuation(equation, starting_point, settings, icu=[1])

    points = result.branches[0].points
    print(f"Computed {len(points)} points along the branch of equilibria:")
    print()
    print(f"{'p':>10}  {'x':>10}  {'y':>10}  {'stability':<12}  {'point type':<20}")
    for point in points:
        p = point.parameters[0]
        x, y = point.state[0], point.state[1]
        print(f"{p:10.6f}  {x:10.6f}  {y:10.6f}  {point.stability.name:<12}  {point.point_type.name:<20}")


if __name__ == "__main__":
    main()
