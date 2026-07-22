"""Branch-switching from a Hopf bifurcation directly onto the family
of periodic orbits that bifurcate from it, with bifpy's Auto Python
API (bifpy.auto).

This demonstrates the same feature as Auto-07p's own "ab" demo
(continuing an equilibrium, then restarting directly onto the periodic
orbits bifurcating from a Hopf point it finds), but with a different,
simpler textbook model chosen for its exact closed-form answer - see
examples/auto/README.md for the full demo correspondence table and
where a literal port of "ab" itself will live.

This is a different use of restart continuation from
cusp_fold_locus_continuation.py/brusselator_hopf_locus_continuation.py/
bautin_fold_of_orbits_continuation.py (which all continue the *locus*
of a special point in two parameters - see those for that idea). Here,
instead, a single equilibrium continuation finds a Hopf bifurcation -
the point where a steady state's stability changes and a family of
small periodic oscillations branches off from it (see
equilibrium_continuation.py) - and bifpy restarts directly onto that
family of periodic orbits, rather than requiring a separately-guessed
starting orbit shape the way periodic_orbit_continuation.py's cold
start does.

The model is the textbook supercritical Hopf normal form (the same
model equilibrium_continuation.py uses for the equilibrium side of
this same bifurcation):

    x' = p*x - y - x*(x^2 + y^2)
    y' = x + p*y - y*(x^2 + y^2)

The origin is an equilibrium for every p, with a Hopf bifurcation at
p = 0. The family of periodic orbits bifurcating from it is known
exactly in closed form too: a circle of radius sqrt(p) for p > 0, with
period exactly 2*pi, independent of p. bifpy is never told any of this
- it only ever sees the two equations above - so recovering this
closed form numerically, starting only from the single Hopf point
found during the equilibrium run, is a genuine check that the branch
switch is working correctly.

Run this example with:

    source .venv/bin/activate
    python examples/auto/hopf_branch_switching.py
"""

import math

from bifpy import auto


def equation(state, parameters):
    """The right-hand side of the Hopf normal form's two equations,
    evaluated at the given state (containing x and y) and parameters
    (containing p).
    """
    x, y = state[0], state[1]
    p = parameters[0]
    return [
        p * x - y - x * (x ** 2 + y ** 2),
        x + p * y - y * (x ** 2 + y ** 2),
    ]


def starting_point(state, parameters, normalized_time):
    """Sets bifpy's starting point for the equilibrium continuation:
    the origin, at p = -1 (where it is stable). normalized_time is not
    meaningful for an equilibrium - this example does not use it.
    """
    state[0] = 0.0
    state[1] = 0.0
    parameters[0] = -1.0


def main():
    equilibrium_settings = dict(
        ips=auto.IPS_EQUILIBRIUM,  # continuing equilibria of a system of ODEs
        ndim=2,                    # two state variables: x and y
        nicu=1,                    # continuing in one parameter: p
        npar=1,                    # the model has one parameter: p
        nmx=50,                    # stop after at most 50 computed points
        ntst=20, ncol=4, iad=3,    # unused for an equilibrium; Auto-07p's own defaults
        ilp=1,                     # detect folds (this model has none, but it is harmless to ask)
        isp=2,                     # detect every kind of special point Auto-07p knows about, including Hopf bifurcations
        mxbf=10,                   # max branch points to auto-trace from a branch point; positive traces mxbf in both directions, negative traces abs(mxbf) in one
        iads=1,                    # let Auto-07p adapt its step size automatically
        itmx=9, itnw=5, nwtn=3,    # Auto-07p's own Newton-iteration tuning constants
        jac=0,                     # let Auto-07p compute the equations' Jacobian itself
        ds=0.1,                    # initial step size along the branch
        dsmin=0.001, dsmax=0.3,    # allowed range for the (adapted) step size
        rl0=-1.0, rl1=1.0,         # stop once p leaves the range [-1, 1]
        a0=-1e300, a1=1e300,       # no bound on the solution measure
        epsl=1e-7, epsu=1e-7, epss=1e-5,  # convergence tolerances
    )

    print("Continuing the equilibrium in p to find a Hopf bifurcation...")
    result = auto.run(equation, starting_point, equilibrium_settings, icu=[1])

    hopf = next(
        point
        for branch in result.branches
        for point in branch.points
        if point.point_type == auto.PointType.HOPF_BIFURCATION
    )
    print(f"Found a Hopf bifurcation at p = {hopf.parameters[0]:.6f}\n")

    print("Branch-switching onto the periodic orbits bifurcating from it...")
    periodic_orbit_settings = dict(equilibrium_settings)
    periodic_orbit_settings["ips"] = auto.IPS_PERIODIC_ORBIT
    periodic_orbit_settings["nicu"] = 2  # p and the period are now both free
    icu = [1, auto.PERIOD_INDEX]
    orbits = auto.restart(
        equation, periodic_orbit_settings, icu=icu,
        restart_point=hopf, isw=auto.ISW_HOPF_TO_PERIODIC_ORBIT,
    )

    points = orbits.branches[0].points
    print(f"Computed {len(points)} points along the bifurcating periodic orbit branch:\n")
    print(f"{'p':>10}  {'radius':>10}  {'sqrt(p)':>10}  {'period':>10}")
    for point in points:
        p = point.parameters[0]
        radius = point.state[0]
        period = point.parameters[1]
        print(f"{p:10.6f}  {radius:10.6f}  {math.sqrt(max(p, 0.0)):10.6f}  {period:10.6f}")


if __name__ == "__main__":
    main()
