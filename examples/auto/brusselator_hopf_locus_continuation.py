"""Continuing the locus of a Hopf bifurcation in two parameters, by
restarting from a Hopf point found while continuing an equilibrium in
one, with bifpy's Auto Python API (bifpy.auto).

This is a supplementary example, not a literal port of a specific
Auto-07p demo (see examples/auto/README.md for the full demo
correspondence table): the model is the same reaction used in
Auto-07p's own "bru" demo, but "bru" itself is about the spatially-
extended (parabolic PDE) Brusselator, a different and considerably
more complex problem type bifpy does not support yet - this example is
the plain ODE (equilibrium/Hopf) version only.

Follows the same restart continuation approach as
cusp_fold_locus_continuation.py (see that example for the general
idea), applied to a system of ODEs rather than a plain algebraic
equation: given a Hopf bifurcation - a point where a steady state's
stability changes and a family of periodic oscillations branches off
from it - found while continuing an equilibrium in one parameter, how
does that Hopf point's own location move as a *second* parameter is
also allowed to vary? The result is a curve of Hopf bifurcations, the
boundary in parameter space between "steady" and "oscillating"
behaviour.

The model is the Brusselator, a classic model of a chemical
oscillator (Prigogine and Lefever, 1968):

    x' = a - (b+1)*x + x^2*y
    y' = b*x - x^2*y

Its only steady state is (x, y) = (a, b/a). Its Jacobian there has
trace b - 1 - a^2 and determinant a^2 (always positive for a != 0), so
it undergoes a Hopf bifurcation exactly where the trace vanishes - the
closed-form curve:

    b = 1 + a^2

bifpy is never told this - it only ever sees the two equations above -
so recovering this curve numerically, by restarting from a single
found Hopf point, is a genuine check that restart continuation works
correctly for a system of ODEs, not just for a plain algebraic
equation.

Run this example with:

    source .venv/bin/activate
    python examples/auto/brusselator_hopf_locus_continuation.py
"""

from bifpy import auto

_A = 1.0  # fixed value of a for the first, single-parameter run


def equation(state, parameters):
    """The right-hand side of the Brusselator's two equations,
    evaluated at the given state (containing x and y) and parameters
    (containing a and b, in that order).
    """
    x, y = state[0], state[1]
    a, b = parameters[0], parameters[1]
    return [
        a - (b + 1) * x + x ** 2 * y,
        b * x - x ** 2 * y,
    ]


def starting_point(state, parameters, normalized_time):
    """Sets bifpy's starting point for the first, single-parameter
    run: the exact steady state (a, b/a) at a = _A, b = 1 (b is not
    itself fixed - see main() for where it becomes the first free
    parameter). normalized_time is not meaningful for an equilibrium -
    this example does not use it.
    """
    parameters[0] = _A
    parameters[1] = 1.0
    state[0] = _A
    state[1] = 1.0 / _A


def main():
    settings = dict(
        ips=auto.IPS_EQUILIBRIUM,  # continuing equilibria of a system of ODEs
        ndim=2,                    # two state variables: x and y
        nicu=1,                    # continuing in one parameter for now: b
        npar=2,                    # the model has two parameters: a and b
        nmx=100,                   # stop after at most 100 computed points
        ntst=20, ncol=4, iad=3,    # unused for an equilibrium; Auto-07p's own defaults
        ilp=1,                     # detect folds (this model has none, but it is harmless to ask)
        isp=2,                     # detect every kind of special point Auto-07p knows about, including Hopf bifurcations
        mxbf=10,                   # max branch points to auto-trace from a branch point; positive traces mxbf in both directions, negative traces abs(mxbf) in one
        iads=1,                    # let Auto-07p adapt its step size automatically
        itmx=9, itnw=5, nwtn=3,    # Auto-07p's own Newton-iteration tuning constants
        jac=0,                     # let Auto-07p compute the equations' Jacobian itself
        ds=0.1,                    # initial step size along the branch
        dsmin=0.001, dsmax=0.3,    # allowed range for the (adapted) step size
        rl0=0.5, rl1=3.0,          # stop once b leaves the range [0.5, 3.0]
        a0=-1e300, a1=1e300,       # no bound on the solution measure
        epsl=1e-7, epsu=1e-7, epss=1e-5,  # convergence tolerances
    )

    print(f"Continuing in b (a fixed at {_A}) to find a Hopf bifurcation...")
    result = auto.run(equation, starting_point, settings, icu=[2])

    hopf = next(
        point
        for branch in result.branches
        for point in branch.points
        if point.point_type == auto.PointType.HOPF_BIFURCATION
    )
    print(f"Found a Hopf bifurcation at b = {hopf.parameters[0]:.6f}\n")

    print("Restarting from that point with a also freed, to trace the Hopf locus...")
    locus_settings = dict(settings)
    locus_settings["nicu"] = 2      # now continuing in two parameters: b and a
    locus_settings["rl0"] = 0.1     # bounds on the *principal* continuation parameter
    locus_settings["rl1"] = 5.0     # (b, still icu[0] - see below) for this second run
    locus = auto.restart(
        equation, locus_settings, icu=[2, 1], restart_point=hopf,
    )

    points = locus.branches[0].points
    print(f"Computed {len(points)} points along the Hopf locus:\n")
    print(f"{'a':>12}  {'b':>12}  {'1 + a^2':>12}")
    for point in points[::4]:
        b, a = point.parameters[0], point.parameters[1]
        print(f"{a:12.6f}  {b:12.6f}  {1 + a ** 2:12.6f}")


if __name__ == "__main__":
    main()
