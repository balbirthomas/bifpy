"""Continuing the equilibria of a three-species food chain, branch-
switching from a Hopf bifurcation onto its own bifurcating periodic
orbits, then continuing that same Hopf bifurcation as a locus in two
parameters to find where it becomes degenerate - a generalized Hopf
(Bautin) bifurcation - with bifpy's Auto Python API (bifpy.auto).

This is a direct port of Auto-07p's own "ppp" demo (see
examples/auto/README.md for the full demo correspondence table) - same
model, parameter names/order, and continuation settings as the real
demo's own ppp.f90/c.ppp.

The model is a three-species food chain (Doedel, 1984): species u1
grows logistically and is preyed upon by u2, which in turn is preyed
upon by u3, with an extra saturating loss term on u2 (a fixed harvest,
disease, or unmodeled top predator):

    u1' = u1*(1 - u1) - p4*u1*u2
    u2' = -p2*u2 + p4*u1*u2 - p5*u2*u3 - p1*(1 - exp(-p6*u2))
    u3' = -p3*u3 + p5*u2*u3

This is exactly the kind of model bautin_fold_of_orbits_continuation.py
already introduces the Bautin (generalized Hopf) normal form for, here
found directly in a real, biologically-motivated system rather than
assumed from a normal form: as p1 varies, the coexistence equilibrium's
own Hopf bifurcation persists across a wide range, but the family of
periodic orbits it produces switches from stable (a supercritical
Hopf) to unstable (subcritical) exactly where the Hopf locus itself
passes through a generalized Hopf point - the same codimension-2
phenomenon, but discovered here by continuing a real model's own Hopf
bifurcation in two parameters rather than assumed from the start.

**A note on THL.** Auto-07p's own c.ppp sets THL = {11: 0.0} - a
pseudo-arclength weight of exactly zero on parameter 11, the period
(see PERIOD_INDEX). Once the period becomes a genuinely free
parameter (the periodic-orbit run below), leaving it out of the
pseudo-arclength constraint that governs each step's own direction is
essential, not cosmetic: the corrector step taken at literally the
first step still matches without it, but each subsequent step's own
direction depends on the *previous* one, so a different constraint
weighting compounds into a visibly different, still perfectly valid,
but no longer matching branch after only a handful of steps. This
example passes thl={11: 0.0} to run/restart
throughout for exactly this reason, matching the real demo's own
output digit for digit at every single computed point, not merely at
its final one.

**A note on automatic branch-following.** The Hopf-locus run below
(run 3) restarts at a branch point Auto-07p itself continues to find
along the Hopf locus (where the locus crosses an ordinary equilibrium
branch point) several times over, since bifpy.auto's own MXBF is
larger than this real demo's own MXBF = 2 (not yet an exposed bifpy.auto
setting - see the MXBF gap already tracked in docs/TODO.md, found
while scoping a different demo, enz). The real demo's own five printed
sub-branches and bifpy's own eleven both rediscover exactly the same
four generalized-Hopf points and the same two Hopf/branch-point
crossings, each one repeatedly, from different directions - bifpy
simply keeps automatically exploring further than the real demo's own
smaller MXBF allows, not a different result.

Ends by plotting two panels with bifpy.diagrams.bifurcation_diagram.
The left panel matches the real demo's own ppp.auto, which saves Runs
1+2 combined into one file ('ppp'): p1 against the solution measure,
colored by stability. The right panel shows Run 3 instead (saved to
its own separate 'hb' file): p1 against p4, the (p1, p4) plane the
Hopf locus itself lives in, colored by type (bifurcation_diagram's own
default) so the generalized Hopf points and the Hopf/branch-point
crossings this module's own docstring discusses each get their own
distinct marker directly on the (single, repeatedly-retraced) curve -
unlike henon_map_bifurcation_continuation.py's own coloring=None
loci, there is only the one curve here, so no separate fixed color per
curve is needed to tell multiple loci apart. ppp ships no plaut04.rc
of its own and its own ppp.auto never calls plot() either.

Run this example with:

    source .venv/bin/activate
    python examples/auto/predator_prey_chain_hopf_continuation.py
"""

import math

import matplotlib.pyplot as plt

from bifpy import auto, diagrams

# PLAUT04's own default stable/unstable colors (see chemical_reaction_chain_hopf_continuation.py's own docstring)
STABLE_COLOR = "#012169"
UNSTABLE_COLOR = "#C8102E"

THL = {auto.PERIOD_INDEX: 0.0}  # see this module's own docstring's "A note on THL"


def food_chain(state, parameters):
    """The right-hand side of the three-species food chain's
    equations, evaluated at the given state (containing u1, u2, u3)
    and parameters (containing p1 through p6, in that order - matching
    Auto-07p's own ppp demo).
    """
    u1, u2, u3 = state[0], state[1], state[2]
    p1, p2, p3, p4, p5, p6 = parameters[0:6]
    return [
        u1 * (1 - u1) - p4 * u1 * u2,
        -p2 * u2 + p4 * u1 * u2 - p5 * u2 * u3 - p1 * (1 - math.exp(-p6 * u2)),
        -p3 * u3 + p5 * u2 * u3,
    ]


def starting_point(state, parameters, normalized_time):
    """Sets bifpy's starting point: the u2 = u3 = 0 boundary
    equilibrium (species u1 alone, at its own carrying capacity 1), at
    p1 = 0 - exactly Auto-07p's own ppp demo's own STPNT.
    normalized_time is not meaningful for an equilibrium - this
    example does not use it.
    """
    state[0] = 1.0
    state[1] = 0.0
    state[2] = 0.0
    parameters[0] = 0.0
    parameters[1] = 0.25
    parameters[2] = 0.5
    parameters[3] = 3.0
    parameters[4] = 3.0
    parameters[5] = 5.0


def main():
    equilibrium_settings = dict(
        ips=auto.IPS_EQUILIBRIUM,  # continuing equilibria of a system of ODEs
        ndim=3,                    # three state variables: u1, u2, u3
        npar=6,                    # the model has six parameters: p1 through p6
        nmx=200,                   # stop after at most 200 computed points
        ntst=10, ncol=4, iad=3,    # unused for an equilibrium; Auto-07p's own defaults
        ilp=1,                     # detect folds
        isp=1,                     # detect ordinary special points, including Hopf bifurcations
        mxbf=10,                   # max branch points to auto-trace from a branch point; positive traces mxbf in both directions, negative traces abs(mxbf) in one
        iads=1,                    # let Auto-07p adapt its step size automatically
        itmx=8, itnw=5, nwtn=3,    # Auto-07p's own Newton-iteration tuning constants
        jac=0,                     # let Auto-07p compute the equations' Jacobian itself
        ds=0.01,                   # initial step size along the branch
        dsmin=0.002, dsmax=0.02,   # allowed range for the (adapted) step size
        rl0=-1e300, rl1=1e300,     # no bound beyond uzstop below
        a0=-1e300, a1=2.0,         # upper bound on the solution measure (Auto-07p's own A1)
        epsl=1e-6, epsu=1e-6, epss=1e-4,  # convergence tolerances
        iid=2,                     # write regular diagnostic output to fort.9
        iplt=0,                    # report the L2-norm as the solution measure (Auto-07p's own default)
    )

    print("Run 1: continuing the equilibrium in p1...")
    result = auto.run(
        food_chain, starting_point, equilibrium_settings, icu=[1],
        uzstop={1: [0.0, 0.6]}, thl=THL,
    )
    all_points = [point for branch in result.branches for point in branch.points]
    for point in all_points:
        if point.point_type.name != "REGULAR":
            print(f"  {point.point_type.name:<22} label={point.label:<3} p1={point.parameters[0]:10.6f}  "
                  f"u1={point.state[0]:9.6f}  u2={point.state[1]:9.6f}  u3={point.state[2]:9.6f}")

    hopf_2 = next(point for point in all_points if point.label == 8)
    print(f"\n  -> HB2 (the second Hopf bifurcation found), at p1 = {hopf_2.parameters[0]:.6f}\n")

    # --- Run 2: branch-switch onto the bifurcating periodic orbits --
    print("Run 2: branch-switching onto the periodic orbits bifurcating from HB2...")
    periodic_orbit_settings = dict(equilibrium_settings)
    periodic_orbit_settings["ips"] = auto.IPS_PERIODIC_ORBIT
    periodic_orbit_settings["ilp"] = 0
    periodic_orbit_settings["nmx"] = 15
    periodic_orbit_settings["ds"] = 0.1
    periodic_orbit_settings["dsmax"] = 0.5
    orbits = auto.restart(
        food_chain, periodic_orbit_settings, icu=[1, auto.PERIOD_INDEX],
        restart_point=hopf_2, isw=auto.ISW_HOPF_TO_PERIODIC_ORBIT, thl=THL,
    )
    points = orbits.branches[0].points
    print(f"Computed {len(points)} points:\n")
    print(f"{'p1':>10}  {'max u1':>10}  {'max u2':>10}  {'max u3':>10}  {'period':>10}")
    for point in points:
        p1, period = point.parameters
        max_u1, max_u2, max_u3 = point.state
        print(f"{p1:10.6f}  {max_u1:10.6f}  {max_u2:10.6f}  {max_u3:10.6f}  {period:10.6f}")

    # --- Run 3: continue HB2 as a locus in (p1, p4) ------------------
    print("\nRun 3: restarting from HB2, continuing it as a locus in (p1, p4)...")
    locus_settings = dict(equilibrium_settings)
    locus_settings["ilp"] = 0
    locus_settings["nmx"] = 100
    locus_settings["rl1"] = 0.58
    locus_settings["dsmax"] = 0.1
    locus = auto.restart(
        food_chain, locus_settings, icu=[1, 4], restart_point=hopf_2,
        uzstop={1: [0.0, 0.6]}, thl=THL,
    )
    generalized_hopf_points = []
    branch_points = []
    for branch in locus.branches:
        for point in branch.points:
            if point.point_type == auto.PointType.GENERALIZED_HOPF:
                generalized_hopf_points.append(point)
            elif point.point_type == auto.PointType.BRANCH_POINT:
                branch_points.append(point)

    def distinct(points, tolerance=1e-4):
        kept = []
        for point in points:
            if not any(abs(point.parameters[0] - k.parameters[0]) < tolerance for k in kept):
                kept.append(point)
        return kept

    print(f"Explored {len(locus.branches)} automatically-followed sub-branches (see this "
          f"module's own docstring's note on MXBF); distinct points found:\n")
    print("Generalized Hopf (Bautin) points, where the bifurcating periodic orbits switch "
          "from stable to unstable:")
    for point in distinct(generalized_hopf_points):
        print(f"  p1 = {point.parameters[0]:.6f}  p4 = {point.parameters[1]:.6f}")
    print("Points where the Hopf locus meets an ordinary equilibrium branch point:")
    for point in distinct(branch_points):
        print(f"  p1 = {point.parameters[0]:.6f}  p4 = {point.parameters[1]:.6f}")

    fig, (left_axes, right_axes) = plt.subplots(1, 2, figsize=(14, 7))
    diagrams.bifurcation_diagram(
        list(result.branches) + list(orbits.branches), x=0, y="solution_measure", ax=left_axes,
        coloring="stability", color_list=[STABLE_COLOR, UNSTABLE_COLOR],
    )
    left_axes.set_xlabel("p1")
    left_axes.set_title("Runs 1+2: equilibrium and its own periodic-orbit family")

    diagrams.bifurcation_diagram(locus, x=0, y=1, ax=right_axes)
    right_axes.set_xlabel("p1")
    right_axes.set_ylabel("p4")
    right_axes.set_title("Run 3: the Hopf bifurcation's own locus in (p1, p4)")

    fig.suptitle("ppp: three-species food chain, Hopf to Bautin bifurcation")
    plt.show()


if __name__ == "__main__":
    main()
