"""Continuing a periodic orbit (a stable limit cycle) with bifpy's
Auto Python API (bifpy.auto).

This is a supplementary example - not a port of a specific Auto-07p
demo (see examples/auto/README.md for the full demo correspondence
table), though it demonstrates the same cold-start technique as
Auto-07p's own frc and lor demos - following a family of periodic
orbits - closed loops the system's state travels around forever - as
one of the model's parameters varies, using a "cold start": bifpy is
given a rough guess of the orbit's shape and period, rather than being
handed one that Auto-07p already found automatically at a Hopf
bifurcation (see hopf_branch_switching.py for that other way of
starting a periodic orbit continuation).

The model, written in a rotating frame, is a standard textbook example
of a stable limit cycle:

    x' = x - omega*y - x*(x^2 + y^2)
    y' = omega*x + y - y*(x^2 + y^2)

Its periodic orbit is, for every value of the parameter omega (the
angular frequency), exactly the unit circle x^2 + y^2 = 1, completed
once every 2*pi/omega time units. bifpy is never told this formula -
it only ever sees the equations above - so recovering the exact circle
and the exact period formula numerically, orbit by orbit, is a
genuine check that the whole system is working correctly, the same
role algebraic_continuation.py's u = sqrt(p) played for a single
algebraic equation.

Run this example with:

    source .venv/bin/activate
    python examples/auto/periodic_orbit_continuation.py
"""

import math

from bifpy import auto

_STARTING_ANGULAR_FREQUENCY = 1.0


def equation(state, parameters):
    """The right-hand side of the model's two equations, evaluated at
    the given state (containing x and y) and parameters (containing
    the angular frequency omega).
    """
    x, y = state[0], state[1]
    omega = parameters[0]
    return [
        x - omega * y - x * (x ** 2 + y ** 2),
        omega * x + y - y * (x ** 2 + y ** 2),
    ]


def starting_point(state, parameters, normalized_time):
    """Sets bifpy's starting guess for the orbit: a unit circle,
    traversed once as normalized_time sweeps from 0 (the start of the
    cycle) to 1 (one full period later, back where it started) -
    called once per point of the mesh Auto-07p uses to represent the
    orbit, not just once.

    This example's starting guess happens to already be exact (this
    system's orbit really is a unit circle, for any omega) - in
    general a cold-started guess only needs to be roughly the right
    shape for Auto-07p's own solver to refine it into the true orbit.
    """
    parameters[0] = _STARTING_ANGULAR_FREQUENCY
    parameters[auto.PERIOD_INDEX - 1] = (
        2 * math.pi / _STARTING_ANGULAR_FREQUENCY
    )
    state[0] = math.cos(2 * math.pi * normalized_time)
    state[1] = math.sin(2 * math.pi * normalized_time)


def main():
    settings = dict(
        ips=auto.IPS_PERIODIC_ORBIT,  # continuing a family of periodic orbits
        ndim=2,                    # two state variables: x and y
        nicu=2,                    # continuing in two parameters: omega and the period
        npar=1,                    # the model has one parameter of its own: omega
        nmx=30,                    # stop after at most 30 computed orbits
        ntst=20, ncol=4, iad=3,    # mesh: 20 intervals, 4 collocation points each, re-adapted every 3 steps
        ilp=1,                     # detect folds (turning points)
        isp=2,                     # detect every kind of special point Auto-07p knows about
        mxbf=10,                   # max branch points to auto-trace from a branch point; positive traces mxbf in both directions, negative traces abs(mxbf) in one
        iads=1,                    # let Auto-07p adapt its step size automatically
        itmx=9, itnw=5, nwtn=3,    # Auto-07p's own Newton-iteration tuning constants
        jac=0,                     # let Auto-07p compute the equations' Jacobian itself
        ds=0.1,                    # initial step size along the branch
        dsmin=0.001, dsmax=0.5,    # allowed range for the (adapted) step size
        rl0=0.1, rl1=5.0,          # stop once omega leaves the range [0.1, 5.0]
        a0=-1e300, a1=1e300,       # no bound on the solution measure
        epsl=1e-7, epsu=1e-7, epss=1e-5,  # convergence tolerances
        iid=2,                     # write regular diagnostic output to fort.9 - this is what populates point.floquet_multipliers below
        iplt=0,                    # report the L2-norm as the solution measure (Auto-07p's own default)
    )

    # Continue in omega (parameter 1) and in the orbit's own period
    # (Auto-07p's reserved parameter 11 - see
    # bifpy.auto.PERIOD_INDEX) together, which is
    # how Auto-07p lets a periodic orbit's period vary along the
    # branch rather than holding it fixed.
    icu = [1, auto.PERIOD_INDEX]

    result = auto.run(equation, starting_point, settings, icu=icu)

    points = result.branches[0].points
    print(f"Computed {len(points)} orbits along the branch:")
    print()
    print(f"{'omega':>10}  {'period (bifpy)':>15}  {'2*pi/omega (exact)':>19}  {'Floquet multipliers':<28}")
    for point in points:
        omega = point.parameters[0]
        # The period is being continued alongside omega (icu includes
        # bifpy.auto.PERIOD_INDEX), so it is one of
        # this point's tracked parameters, available for every point,
        # not just labeled ones - unlike the orbit's full shape (see
        # below), which is only ever available where
        # point.periodic_orbit is not None.
        period = point.parameters[1]
        exact_period = 2 * math.pi / omega
        # every periodic orbit has a trivial Floquet multiplier of
        # exactly 1, along its own flow direction - the other
        # multiplier here is well inside the unit circle, since this
        # orbit is stable
        multipliers = ", ".join(f"{v.real:+.4f}{v.imag:+.4f}j" for v in point.floquet_multipliers)
        print(f"{omega:10.6f}  {period:15.6f}  {exact_period:19.6f}  {multipliers:<28}")

    print()
    labeled_point = next(p for p in points if p.periodic_orbit is not None)
    orbit = labeled_point.periodic_orbit
    print(
        f"Shape of the labeled orbit at omega={labeled_point.parameters[0]:.6f} "
        f"({len(orbit.state)} sampled points around the cycle):"
    )
    print()
    print(f"{'phase':>8}  {'x':>12}  {'y':>12}  {'x^2 + y^2 (exact: 1)':>21}")
    for normalized_time, state in list(zip(orbit.normalized_time, orbit.state))[::10]:
        x, y = state[0], state[1]
        print(f"{normalized_time:8.4f}  {x:12.6f}  {y:12.6f}  {x ** 2 + y ** 2:21.6f}")


if __name__ == "__main__":
    main()
