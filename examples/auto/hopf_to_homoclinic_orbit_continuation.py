"""Continuing a Hopf bifurcation's own bifurcating periodic orbits all
the way to a homoclinic orbit - a periodic orbit of genuinely unbounded
period - with bifpy's Auto Python API (bifpy.auto).

This is a direct port of Auto-07p's own "phs" demo (see
examples/auto/README.md for the full demo correspondence table) - same
model, parameter names/order, and continuation settings as the real
demo's own phs.f90/c.phs.1/c.phs.2.

The model is a textbook example built specifically to have an exact,
known homoclinic orbit:

    u1' = -p*u1 - u2
    u2' = u1*(1 - u1)

with p (PAR(1)) the only free parameter. The origin is an equilibrium
for every p, losing stability in a Hopf bifurcation exactly at p = 0
(the linearization there has purely imaginary eigenvalues
+/- i, matching FUNC's own Jacobian [[-p, -1], [1, 0]] at u1=0 - trace
-p, determinant 1). Branch-switching onto the bifurcating periodic
orbits and continuing them towards decreasing |p| shows the same
period-growing-without-bound behavior
lorenz_equations_hopf_continuation.py's own homoclinic explosion and
a_to_b_reaction_hopf_continuation.py's own near-homoclinic branches
already demonstrate elsewhere in this directory - but here, unlike
those two, the underlying homoclinic connection is simple enough to
have an exact closed form: as the period grows, max u1 approaches
exactly 1 and max u2 approaches exactly 1/sqrt(3) (~0.57735), values
this example's own output can be checked against directly, not just
against the real installed Auto-07p's own numbers.

Every value below matches the real installed Auto-07p (the auto-07p
Debian package) running phs.auto unmodified.

Ends by plotting both runs together with bifpy.diagrams.bifurcation_diagram:
their own shared first icu entry (p) against the solution measure
(IPLT=0 in both c.phs.1/c.phs.2 - the standard L2-norm), colored by
stability. phs ships no plaut04.rc of its own and its own phs.auto
never calls plot() either - this matches abc's own axis choice (a plain
2D bifurcation diagram, first icu entry against the solution measure),
the same default this directory already uses whenever a real demo has
no view of its own to match; its own final save(r1+r2,'phs') combines
both runs into one file, matching this plot's own single shared set of
axes rather than two separate panels.

Run this example with:

    source .venv/bin/activate
    python examples/auto/hopf_to_homoclinic_orbit_continuation.py
"""

import math

import matplotlib.pyplot as plt

from bifpy import auto, diagrams

# PLAUT04's own default stable/unstable colors (see chemical_reaction_chain_hopf_continuation.py's own docstring)
STABLE_COLOR = "#012169"
UNSTABLE_COLOR = "#C8102E"

THL = {auto.PERIOD_INDEX: 0.0}  # see predator_prey_chain_hopf_continuation.py's own "A note on THL" for why this matters once the period is a free parameter


def model(state, parameters):
    """The right-hand side of the model's two equations, evaluated at
    the given state (containing u1, u2) and parameters (containing p).
    """
    u1, u2 = state[0], state[1]
    p = parameters[0]
    return [
        -p * u1 - u2,
        u1 * (1 - u1),
    ]


def starting_point(state, parameters, normalized_time):
    """Sets bifpy's starting point: the origin (u1=u2=0) at p=-1 -
    exactly Auto-07p's own phs demo's own STPNT. normalized_time is not
    meaningful for an equilibrium - this example does not use it.
    """
    parameters[0] = -1.0
    state[0] = 0.0
    state[1] = 0.0


def is_worth_printing(point, index, stride):
    return point.point_type.name != "REGULAR" or index % stride == 0


def main():
    equilibrium_settings = dict(
        ips=auto.IPS_EQUILIBRIUM,  # continuing equilibria of a system of ODEs
        ndim=2,                    # two state variables: u1, u2
        npar=1,                    # the model has one parameter: p
        nmx=50,                    # stop after at most 50 computed points
        ntst=50, ncol=4, iad=3,    # mesh: 50 intervals, 4 collocation points each, re-adapted every 3 steps
        ilp=1,                     # detect folds (this model has none along the way, but harmless to ask)
        isp=1,                     # detect branch points and Hopf bifurcations
        mxbf=10,                   # max branch points to auto-trace from a branch point; positive traces mxbf in both directions, negative traces abs(mxbf) in one
        iads=1,                    # let Auto-07p adapt its step size automatically
        itmx=8, itnw=5, nwtn=3,    # Auto-07p's own Newton-iteration tuning constants
        jac=0,                     # let Auto-07p compute the equations' Jacobian itself
        ds=0.02,                   # initial step size along the branch
        dsmin=0.01, dsmax=0.05,    # allowed range for the (adapted) step size
        rl0=-1e300, rl1=1e300,     # no bound beyond uzstop below
        a0=-1e300, a1=1e300,       # no bound on the solution measure
        epsl=1e-6, epsu=1e-6, epss=1e-4,  # convergence tolerances
        iid=2,                     # write regular diagnostic output to fort.9
        iplt=0,                    # report the L2-norm as the solution measure (Auto-07p's own default)
    )

    print("Run 1: continuing the equilibrium in p...")
    result = auto.run(
        model, starting_point, equilibrium_settings, icu=[1],
        uzstop={1: [-1.0, 1.0]}, thl=THL,
    )
    points = result.branches[0].points
    for point in points:
        if point.point_type.name != "REGULAR":
            print(f"  {point.point_type.name:<18}  p = {point.parameters[0]:.6f}")
    hopf = next(p for p in points if p.point_type == auto.PointType.HOPF_BIFURCATION)
    print(f"  -> Hopf bifurcation at p = {hopf.parameters[0]:.6f} (exact: 0)\n")

    print("Run 2: branch-switching onto the bifurcating periodic orbits, towards a homoclinic orbit...")
    periodic_orbit_settings = dict(equilibrium_settings)
    periodic_orbit_settings["ips"] = auto.IPS_PERIODIC_ORBIT
    periodic_orbit_settings["ntst"] = 110
    periodic_orbit_settings["nmx"] = 100
    periodic_orbit_settings["itnw"] = 7
    periodic_orbit_settings["epsl"] = periodic_orbit_settings["epsu"] = 1e-7
    periodic_orbit_settings["epss"] = 1e-5
    periodic_orbit_settings["dsmin"] = 1e-5
    periodic_orbit_settings["dsmax"] = 0.5

    orbits = auto.restart(
        model, periodic_orbit_settings, icu=[1, auto.PERIOD_INDEX],
        restart_point=hopf, isw=auto.ISW_HOPF_TO_PERIODIC_ORBIT,
        uzstop={auto.PERIOD_INDEX: 1e8}, thl=THL,
    )
    points = orbits.branches[0].points
    print(f"Computed {len(points)} points; period grows without bound as the orbit\n"
          "approaches an exact homoclinic connection:\n")
    print(f"  {'p':>12}  {'max u1':>10}  {'max u2':>10}  {'period':>14}")
    for index, point in enumerate(points):
        if not is_worth_printing(point, index, stride=8):
            continue
        p = point.parameters[0]
        max_u1, max_u2 = point.state
        print(f"  {p:12.6e}  {max_u1:10.6f}  {max_u2:10.6f}  {point.parameters[1]:14.6e}")

    final = points[-1]
    print(
        f"\nFinal point: max u1 = {final.state[0]:.6f} (exact limit: 1), "
        f"max u2 = {final.state[1]:.6f} (exact limit: {1 / math.sqrt(3):.6f})"
    )

    branches = list(result.branches) + list(orbits.branches)
    ax = diagrams.bifurcation_diagram(
        branches, x=0, y="solution_measure",
        coloring="stability", color_list=[STABLE_COLOR, UNSTABLE_COLOR],
    )
    ax.set_xlabel("p")
    ax.set_title("phs: Hopf bifurcation to a homoclinic orbit")
    plt.show()


if __name__ == "__main__":
    main()
