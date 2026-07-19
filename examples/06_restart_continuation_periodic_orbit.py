"""Continuing the locus of a fold of periodic orbits in two
parameters, by restarting from a fold found while continuing a
periodic orbit in one, with bifpy.

This follows the same restart continuation approach as examples 04 and
05 (see those for the general idea), applied to a family of periodic
orbits rather than an algebraic equation or an equilibrium: given a
fold of periodic orbits - a point where a branch of periodic orbits
turns back on itself, two orbits of different size merging into one -
found while continuing a periodic orbit in one parameter, how does
that fold's own location move as a *second* parameter is also allowed
to vary?

Unlike examples 04 and 05, this needs restart_continuation to be
called *twice*: Auto-07p's own extended-system setup for a fresh
restart at a plain, just-found fold of periodic orbits only produces a
short "generating starting data" sub-run, not the locus itself -
tracing the actual locus needs a second restart, from that sub-run's
own labeled output point. This is Auto-07p's own behaviour (see
bifpy._process.restart_continuation's docstring), not something bifpy
adds - the same two-call pattern Auto-07p's own demos use for this
kind of restart.

The model is the Bautin (generalized Hopf) normal form in Cartesian
coordinates:

    x' = mu*x - omega*y + a*(x^2+y^2)*x - (x^2+y^2)^2*x
    y' = omega*x + mu*y + a*(x^2+y^2)*y - (x^2+y^2)^2*y

Written in polar form (r' = mu*r + a*r^3 - r^5, theta' = omega), this
has circular periodic orbits of radius r wherever r^4 - a*r^2 - mu = 0
(period exactly 2*pi/omega, independent of r). Writing R = r^2,
R^2 - a*R - mu = 0 has a double root - a fold of periodic orbits, two
orbit radii merging into one - exactly where its discriminant
vanishes:

    mu = -a^2 / 4

the same "cusp of limit cycles" phenomenon associated with the Bautin
bifurcation, but for a family of periodic orbits rather than a family
of equilibria (compare example 04's cusp of equilibria). bifpy is
never told this - it only ever sees the two equations above - so
recovering this curve numerically, via a two-stage restart, is a
genuine check that restart continuation works correctly for periodic
orbits, not just for a plain algebraic equation or an equilibrium.

NOTE ON API MATURITY: bifpy does not yet have its intended, polished
public API (a "Model"/"Problem" style interface - see docs/TODO.md if
you are following bifpy's development for what is planned). This
example therefore calls bifpy's current internal interface (the
underscore-prefixed bifpy._process and bifpy._capi modules) directly.
It will be rewritten to use the public API once that exists.

Run this example with:

    source .venv/bin/activate
    python examples/06_restart_continuation_periodic_orbit.py
"""

import math

from bifpy import _capi, _process, results

_A = 1.0        # fixed value of a for the first, single-parameter run
_OMEGA = 1.0    # fixed angular frequency - the period is always 2*pi/omega
_STARTING_MU = 0.5


def equation(state, parameters):
    """The right-hand side of the Bautin normal form's two equations,
    evaluated at the given state (containing x and y) and parameters
    (containing mu, a and omega, in that order).
    """
    x, y = state[0], state[1]
    mu, a, omega = parameters[0], parameters[1], parameters[2]
    r_squared = x ** 2 + y ** 2
    return [
        mu * x - omega * y + a * r_squared * x - r_squared ** 2 * x,
        omega * x + mu * y + a * r_squared * y - r_squared ** 2 * y,
    ]


def starting_point(state, parameters, normalized_time):
    """Sets bifpy's starting point for the first, single-parameter
    run: the exact circular orbit of radius r at mu = _STARTING_MU
    (a and omega fixed - see main() for where a becomes the second
    free parameter). r solves r^4 - a*r^2 - mu = 0 at the starting mu;
    normalized_time sweeps 0 to 1 across one period, tracing that
    circle.
    """
    parameters[0] = _STARTING_MU
    parameters[1] = _A
    parameters[2] = _OMEGA
    parameters[_capi.PERIOD_PARAMETER_INDEX_1_BASED - 1] = 2 * math.pi / _OMEGA
    r = math.sqrt((_A + math.sqrt(_A ** 2 + 4 * _STARTING_MU)) / 2)
    state[0] = r * math.cos(2 * math.pi * normalized_time)
    state[1] = r * math.sin(2 * math.pi * normalized_time)


def main():
    settings = dict(
        ips=_capi.IPS_PERIODIC_ORBIT,  # continuing periodic orbits
        ndim=2,                    # two state variables: x and y
        nicu=2,                    # continuing in two parameters for now: mu and the period
        npar=3,                    # the model has three parameters: mu, a and omega
        nmx=100,                   # stop after at most 100 computed points
        ntst=20, ncol=4, iad=3,    # mesh discretization settings
        ilp=1,                     # detect folds (essential - this is the point being restarted from)
        isp=2,                     # detect every kind of special point Auto-07p knows about
        iads=1,                    # let Auto-07p adapt its step size automatically
        itmx=9, itnw=5, nwtn=3,    # Auto-07p's own Newton-iteration tuning constants
        jac=0,                     # let Auto-07p compute the equations' Jacobian itself
        ds=-0.05,                  # initial step size (negative: mu decreasing, towards the fold)
        dsmin=0.001, dsmax=0.2,    # allowed range for the (adapted) step size
        rl0=-1.0, rl1=1.0,         # stop once mu leaves the range [-1, 1]
        a0=-1e300, a1=1e300,       # no bound on the solution measure
        epsl=1e-7, epsu=1e-7, epss=1e-5,  # convergence tolerances
    )

    print("Continuing in mu (a fixed at 1) to find a fold of periodic orbits...")
    icu = [1, _capi.PERIOD_PARAMETER_INDEX_1_BASED]
    result = _process.run_continuation(equation, starting_point, settings, icu=icu)

    fold = next(
        point
        for branch in result.branches
        for point in branch.points
        if point.point_type == results.PointType.FOLD
    )
    print(f"Found a fold of periodic orbits at mu = {fold.parameters[0]:.6f}\n")

    locus_settings = dict(settings)
    locus_settings["nicu"] = 3        # now continuing in three: mu, a and the period
    locus_settings["rl0"] = -100.0    # bounds on the *principal* continuation parameter
    locus_settings["rl1"] = 100.0     # (mu, still icu[0]) for these restart runs
    icu2 = [1, 2, _capi.PERIOD_PARAMETER_INDEX_1_BASED]

    print("Restarting from that fold with a also freed (stage 1 - generating starting data)...")
    generated = _process.restart_continuation(
        equation, locus_settings, icu=icu2, restart_point=fold,
    )
    starting = next(point for point in generated.branches[0].points if point.is_labeled)
    print(f"Stage 1 produced {len(generated.branches[0].points)} points, ending at "
          f"mu = {starting.parameters[0]:.6f} - not the locus itself yet.\n")

    print("Restarting again from that point (stage 2 - the real fold-of-orbits locus)...")
    locus = _process.restart_continuation(
        equation, locus_settings, icu=icu2, restart_point=starting,
    )

    points = locus.branches[0].points
    print(f"Computed {len(points)} points along the fold-of-orbits locus:\n")
    print(f"{'a':>12}  {'mu':>12}  {'-a^2/4':>12}")
    for point in points[::5]:
        mu, a = point.parameters[0], point.parameters[1]
        print(f"{a:12.6f}  {mu:12.6f}  {-a ** 2 / 4:12.6f}")


if __name__ == "__main__":
    main()
