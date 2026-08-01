"""Continuing the equilibria of a harvested fish-shark predator-prey
model, letting Auto-07p automatically switch onto every bifurcating
branch it finds along the way, then branch-switching from the Hopf
bifurcation found onto its own family of periodic orbits - with
bifpy's Auto Python API (bifpy.auto).

This is a direct port of Auto-07p's own "pp2" demo (see
examples/auto/README.md for the full demo correspondence table) - same
model, parameter names/order, and continuation settings as the real
demo's own pp2.f90/c.pp2.

The model is a predator-prey system (fish, sharks) where fish are also
harvested at a fixed quota, with diminishing returns as the fish
population shrinks (the 1 - e^(-k*fish) term):

    fish' = r*fish*(1 - fish) - fish*sharks - quota*(1 - e^(-k*fish))
    sharks' = -sharks + s*fish*sharks

quota (PAR(1)) is the free parameter continued below; r, k, s stay
fixed. Like food_chain_periodic_orbit_pvls_bound.py (pp3), this example
also uses pvls's own extras.getp (Auto-07p's own real GETP function,
not a Python reimplementation) - here PAR(9) = GETP('BV0', 1, U), the
"fish" state variable's own value at the very start of the mesh
(normalized time 0) - a plain equilibrium value for the stationary run
below, but the periodic orbit's own starting point once run 2
branch-switches onto it. Both parameter PAR(9) and state variable U(1)
happen to be named "fish" (parnames and unames each have their own
separate namespace, matching the real demo's own c.pp2), not a typo.

Continuing in quota crosses a branch point, and Auto-07p's own
automatic branch-switching (settings["mxbf"], the same mechanism
enzyme_two_cell_branch_switching.py's own docstring already
establishes) follows onto a whole new branch in both directions
(mxbf=10 here is positive - trace in both directions, unlike chu's own
mxbf=-2); that new branch has its own branch point too, switched onto
automatically again, in both directions once more - three branches in
total from this one run() call (bifpy's own result.branches groups
each auto-traced branch point's two opposite-direction continuations
together as a single branch, unlike the real demo's own terminal
output, which prints each direction as its own separate table - the
same points either way, just presented differently), the last of which
crosses a genuine Hopf bifurcation, branch-switched onto explicitly
(run 2, matching the real demo's own second run) to find the
bifurcating family of periodic orbits.

Every value below matches the real installed Auto-07p (the auto-07p
Debian package) running pp2.auto unmodified.

Ends by plotting both runs together with bifpy.diagrams.bifurcation_diagram,
matching the real demo's own default PLAUT04 view (its own plaut04.rc:
"Graph Type = 1", "3DBif = No", "X/Y Axis Bifurcation = 0, 2" - PLAUT04's
own raw column 2 is U(1)/"fish", not the L2-norm every other example in
this directory defaults to), colored by stability ("Coloring Method
Bifurcation = -6"). Its own final append('pp2') combines both runs into
one file, matching this plot's own single shared set of axes rather
than two separate panels.

Run this example with:

    source .venv/bin/activate
    python examples/auto/fish_harvest_hopf_continuation.py
"""

import math

import matplotlib.pyplot as plt

from bifpy import auto, diagrams

# PLAUT04's own default stable/unstable colors (see chemical_reaction_chain_hopf_continuation.py's own docstring)
STABLE_COLOR = "#012169"
UNSTABLE_COLOR = "#C8102E"

PARNAMES = {1: "quota", 9: "fish"}
UNAMES = {1: "fish", 2: "sharks"}

THL = {auto.PERIOD_INDEX: 0.0}  # see predator_prey_chain_hopf_continuation.py's own "A note on THL" for why this matters once the period is a free parameter - Auto-07p's own default (c.pp2's own commented-out THL={'PERIOD': 0.0}), not overridden by the real demo, but still needs threading through explicitly here


def fish_harvest(state, parameters):
    """The fish-shark harvest model's right-hand side, evaluated at
    the given state (containing fish, sharks) and parameters
    (containing quota, r, k, s, in that order - matching Auto-07p's
    own pp2 demo).
    """
    fish, sharks = state[0], state[1]
    quota, r, k, s = parameters[0], parameters[1], parameters[2], parameters[3]
    return [
        r * fish * (1 - fish) - fish * sharks - quota * (1 - math.exp(-k * fish)),
        -sharks + s * fish * sharks,
    ]


def starting_point(state, parameters, normalized_time):
    """Sets bifpy's starting point: the origin (fish=sharks=0) at
    quota=0, r=3, k=5, s=3 - exactly Auto-07p's own pp2 demo's own
    STPNT. normalized_time is not meaningful for an equilibrium - this
    example does not use it.
    """
    parameters[0] = 0.0
    parameters[1] = 3.0
    parameters[2] = 5.0
    parameters[3] = 3.0
    state[0] = 0.0
    state[1] = 0.0


def fish_at_mesh_start_pvls(state, parameters, extras):
    """Records PAR(9) = GETP('BV0', 1, U), Auto-07p's own real "value
    of U(1) at normalized time 0" test function - reproducing pp2.f90's
    own PVLS subroutine exactly, via extras.getp rather than an
    independent Python reimplementation of GETP's own formula.
    """
    parameters[8] = extras.getp("BV0", 1)


def print_points(points):
    for point in points:
        if point.point_type.name == "REGULAR":
            continue
        print(f"  {point.point_type.name:<20}  label={point.label:<3}  "
              f"quota={point.parameters[0]:9.6f}  fish={point.all_parameters['fish']:9.6f}  "
              f"sharks={point.state['sharks']:9.6f}")


def main():
    equilibrium_settings = dict(
        ips=auto.IPS_EQUILIBRIUM,  # continuing equilibria of a system of ODEs
        ndim=2,                    # two state variables: fish, sharks
        npar=9,                    # the model has four own parameters, plus PAR(9) for the pvls-computed value
        nmx=100,                   # stop after at most 100 computed points (per branch)
        ntst=90, ncol=4, iad=3,    # mesh: 90 intervals, 4 collocation points each, re-adapted every 3 steps
        ilp=1,                     # detect folds
        isp=2,                     # detect every kind of special point Auto-07p knows about
        mxbf=10,                   # max branch points to auto-trace from a branch point; positive traces mxbf in both directions
        iads=1,                    # let Auto-07p adapt its step size automatically
        itmx=9, itnw=5, nwtn=3,    # Auto-07p's own Newton-iteration tuning constants
        jac=0,                     # let Auto-07p compute the equations' Jacobian itself
        ds=0.02,                   # initial step size along the branch
        dsmin=0.01, dsmax=0.06,    # allowed range for the (adapted) step size
        rl0=-1e300, rl1=1e300,     # no bound beyond uzstop below
        a0=-1e300, a1=1e300,       # no bound on the solution measure
        epsl=1e-7, epsu=1e-7, epss=1e-5,  # convergence tolerances
        iid=2,                     # write regular diagnostic output to fort.9
        iplt=0,                    # report the L2-norm as the solution measure (Auto-07p's own default)
    )

    print("Run 1: continuing the equilibrium in quota, following every automatic branch switch...")
    result = auto.run(
        fish_harvest, starting_point, equilibrium_settings, icu=[1],
        pvls=fish_at_mesh_start_pvls, uzstop={1: [0.0, 1.0], "fish": -0.25},
        parnames=PARNAMES, unames=UNAMES,
    )
    print(f"Auto-07p found {len(result.branches)} branch(es) in this one run() call:\n")
    for branch in result.branches:
        print(f"Branch {branch.branch_number} ({len(branch.points)} points):")
        print_points(branch.points)
        print()

    all_points = [point for branch in result.branches for point in branch.points]
    hopf = next(point for point in all_points if point.point_type == auto.PointType.HOPF_BIFURCATION)
    print(f"Hopf bifurcation found at quota = {hopf.parameters[0]:.6f}\n")

    print("Run 2: branch-switching onto the periodic orbits bifurcating from that Hopf point...")
    periodic_orbit_settings = dict(equilibrium_settings)
    periodic_orbit_settings["ips"] = auto.IPS_PERIODIC_ORBIT
    orbits = auto.restart(
        fish_harvest, periodic_orbit_settings, icu=[1, auto.PERIOD_INDEX],
        restart_point=hopf, isw=auto.ISW_HOPF_TO_PERIODIC_ORBIT,
        pvls=fish_at_mesh_start_pvls, uzstop={1: [0.0, 1.0], auto.PERIOD_INDEX: 36.0},
        parnames=PARNAMES, unames=UNAMES, thl=THL,
    )
    points = orbits.branches[0].points
    print(f"Computed {len(points)} points along the bifurcating periodic-orbit family:\n")
    print(f"  {'quota':>10}  {'max fish':>10}  {'max sharks':>10}  {'period':>10}")
    for point in points:
        if point.point_type.name != "REGULAR":
            quota, period = point.parameters[0], point.parameters[1]
            max_fish, max_sharks = point.state
            print(f"  {quota:10.6f}  {max_fish:10.6f}  {max_sharks:10.6f}  {period:10.6f}  ({point.point_type.name})")

    branches = list(result.branches) + list(orbits.branches)
    ax = diagrams.bifurcation_diagram(
        branches, x=0, y="fish",
        coloring="stability", color_list=[STABLE_COLOR, UNSTABLE_COLOR],
    )
    ax.set_xlabel("quota")
    ax.set_title("pp2: fish harvest predator-prey model")
    plt.show()


if __name__ == "__main__":
    main()
