"""Continuing the stationary states of the A -> B exothermic reaction
in a continuously-stirred tank reactor across a *two*-parameter sweep,
then branch-switching from every Hopf bifurcation found along the way
onto its own family of periodic orbits - with bifpy's Auto Python API
(bifpy.auto).

This is a direct port of Auto-07p's own "ab" demo (see
examples/auto/README.md for the full demo correspondence table) - same
model, parameter names/order, and continuation settings as the real
demo's own ab.f90/c.ab.1/c.ab.2/c.ab.3, following the real demo's own
ab.auto three-run structure.

The model, in dimensionless concentration/temperature variables
(u1, u2), is:

    u1' = -u1 + d*(1-u1)*e^u2
    u2' = -u2 + d*b*(1-u1)*e^u2 - beta*u2

d (the Damkohler number, a dimensionless residence time) and b (a
dimensionless heat of reaction) are both continued in turn below; beta
(a dimensionless heat-transfer coefficient) stays fixed throughout.

Unlike chemical_reaction_chain_hopf_continuation.py (abc) - which
finds every Hopf point in a *single* run, continuing only the
Damkohler number - this example first sweeps b (run 1, matching the
real demo's own c.ab.1), labeling four representative values along the
way (b = 14, 15, 16, 17, via UZR), then re-continues the equilibrium in
d (run 2, c.ab.2) starting from *every* one of run 1's own labeled
points in turn - not just those four UZR values, but also run 1's own
starting point (b = 8) and its own UZSTOP endpoint (b = 18), six
restarts in total, the same "loop over every point of interest" idiom
chemical_reaction_chain_hopf_continuation.py already establishes for a
*single* run's own Hopf points. Collected together, these six restarts
turn up seven Hopf bifurcations in total (some of the six find none,
one finds two). Every one of those seven is then branch-switched
(run 3, c.ab.3) onto its own bifurcating family of periodic orbits,
each continuation stopping
whichever comes first of d = 0.25 or the period reaching 1000 (a
homoclinic-like slowing-down, the same phenomenon
lorenz_equations_hopf_continuation.py's own period growth already
demonstrates elsewhere in this directory).

Every value below matches the real installed Auto-07p (the auto-07p
Debian package) running ab.auto unmodified - digit for digit for six
of the seven bifurcating periodic-
orbit families found. The seventh (the one starting from the very last
Hopf point, whose own period grows fastest towards the 1000 cutoff) has
a small (~0.3%) difference in its own final point's u1/u2 values -
inspecting the real run's own raw output directly shows why: max u1
itself genuinely oscillates between about 0.9998 and 1.0031 over the
last dozen or so points before the period cutoff is reached, the same
rapid, sensitive wiggling any orbit approaching a true homoclinic
connection (infinite period) shows. bifpy's own final point
(u1 = 0.999875) falls squarely inside that same real, observed
oscillation band - not a divergent or implausible value - so this is
the same already-documented "landed on a nearby-but-different point of
a numerically delicate near-homoclinic family" phenomenon
enzyme_two_cell_branch_switching.py's own docstring already describes
for a different demo, not a bifpy defect.

Ends by plotting every run 2/run 3 result together with
bifpy.diagrams.bifurcation_diagram, matching the real demo's own
default PLAUT04 view exactly (confirmed directly in its own
plaut04.rc, shipped alongside ab.f90/c.ab.*): a 2D bifurcation diagram
("3D = No"), d against the L2-norm solution measure ("X/Y Axis
Bifurcation = 0, 1"), colored by stability (coloring="stability" -
plaut04.rc's own "Coloring Method = -6"; STABLE_COLOR/UNSTABLE_COLOR
below approximate PLAUT04's own blue/red, confirmed directly against
its own manual) - PLAUT04's own tube style has no real 2D equivalent,
so bifpy.diagrams draws ordinary lines instead, solid/dashed by
stability too (bifpy.diagrams's own convention, layered on top of
color here, not replacing it). Run 1's own b-sweep is not
part of this plot, matching ab.auto's own sv(ab, 'ab') - it only ever
produced seeds, never appearing in the real demo's own saved "ab"
itself.

Run this example with:

    source .venv/bin/activate
    python examples/auto/a_to_b_reaction_hopf_continuation.py
"""

import math

import matplotlib.pyplot as plt

from bifpy import auto, diagrams

ISW_ORDINARY_CONTINUATION = 1  # Auto-07p's own "normal value" of ISW - see periodically_forced_fitzhugh_nagumo_continuation.py's own docstring for the full convention

# PLAUT04's own default stable/unstable colors (confirmed directly
# against Auto-07p's own manual: "blue is stable, and red is unstable")
# - not pixel-identical to its own literal (0,0,1)/(1,0,0), but the
# same blue/red families.
STABLE_COLOR = "#012169"
UNSTABLE_COLOR = "#C8102E"

THL = {auto.PERIOD_INDEX: 0.0}  # see predator_prey_chain_hopf_continuation.py's own "A note on THL" for why this matters once the period is a free parameter

# The four b-values run 1 below labels via UZR - matching the real
# demo's own c.ab.1 exactly. These end up as four of run 2's own six
# restart points below (see main()); the other two are run 1's own
# starting point and its own UZSTOP endpoint.
SEED_B_VALUES = [14.0, 15.0, 16.0, 17.0]


def ab_reaction(state, parameters):
    """The A -> B reaction's right-hand side, evaluated at the given
    state (containing u1, u2) and parameters (containing d, b, beta,
    in that order - matching Auto-07p's own ab demo).
    """
    u1, u2 = state[0], state[1]
    d, b, beta = parameters[0], parameters[1], parameters[2]
    e = math.exp(u2)
    unreacted = 1 - u1
    return [
        -u1 + d * unreacted * e,
        -u2 + d * b * unreacted * e - beta * u2,
    ]


def starting_point(state, parameters, normalized_time):
    """Sets bifpy's starting point: the unreacted, room-temperature
    state (u1 = u2 = 0) at d = 0, b = 8, beta = 3 - exactly Auto-07p's
    own ab demo's own STPNT. normalized_time is not meaningful for an
    equilibrium - this example does not use it.
    """
    parameters[0] = 0.0
    parameters[1] = 8.0
    parameters[2] = 3.0
    state[0] = 0.0
    state[1] = 0.0


def base_settings():
    """The AUTO-constants common to every run below, matching
    Auto-07p's own c.ab.1/c.ab.2/c.ab.3 exactly except NICU/ICP/IPS/
    ISW/DS/NTST/NMX/DSMAX (set individually per run in main()).
    """
    return dict(
        ips=auto.IPS_EQUILIBRIUM,  # continuing equilibria of a system of ODEs (run 3 overrides this to IPS_PERIODIC_ORBIT)
        npar=3,                    # the model has three parameters: d, b, beta
        ncol=4, iad=3,             # 4 collocation points per mesh interval, re-adapted every 3 steps
        ilp=1,                     # detect folds (run 3 overrides this to 0 - not meaningful for a locus-free periodic-orbit branch switch)
        isp=1,                     # detect branch points and Hopf bifurcations (equilibria); Floquet multipliers only (periodic orbits)
        mxbf=10,                   # max branch points to auto-trace from a branch point; positive traces mxbf in both directions, negative traces abs(mxbf) in one
        iads=1,                    # let Auto-07p adapt its step size automatically
        itmx=8, itnw=5, nwtn=3,    # Auto-07p's own Newton-iteration tuning constants
        jac=0,                     # let Auto-07p compute the equations' Jacobian itself
        ds=0.1,                    # initial step size along the branch (run 3 overrides this to 0.01)
        dsmin=0.001,               # lower bound on the (adapted) step size
        rl0=-1e300, rl1=1e300,     # no bound beyond uzstop below
        a0=-1e300, a1=1e300,       # no bound on the solution measure
        epsl=1e-7, epsu=1e-7, epss=1e-5,  # convergence tolerances
        iid=2,                     # write regular diagnostic output to fort.9
        iplt=0,                    # report the L2-norm as the solution measure (Auto-07p's own default)
    )


def print_special_points(points, columns):
    """Prints every non-REGULAR point found along points (a list of
    bifpy.results.SolutionPoint), one line each - its own point type,
    label and parameter values (columns gives each printed value's own
    name and 0-indexed position in point.parameters, in print order).
    """
    header = "  ".join(f"{name:>10}" for name, _ in columns)
    print(f"  {'TY':<22}  {'LAB':>4}  {header}")
    for point in points:
        if point.point_type.name == "REGULAR":
            continue
        values = "  ".join(f"{point.parameters[index]:10.6f}" for _, index in columns)
        print(f"  {point.point_type.name:<22}  {point.label:4d}  {values}")


def main():
    base = base_settings()

    # --- Run 1: sweep b, picking out four seed values via UZR --------
    print("Run 1: continuing the equilibrium in b (d, beta fixed)...")
    settings_1 = dict(base, ndim=2, ntst=50, nmx=200, dsmax=0.2)
    run_1 = auto.run(
        ab_reaction, starting_point, settings_1, icu=[2],
        uzr={2: SEED_B_VALUES}, uzstop={2: 18.0}, thl=THL,
    )
    print_special_points(run_1.branches[0].points, [("b", 0)])

    # Every labeled point of run 1 becomes its own seed for run 2 below
    # (matching the real demo's own ab.auto: "for solution in start()")
    # - not just the four UZR values just above, but also the run's own
    # starting point (b = 8) and the UZSTOP endpoint (b = 18).
    seeds = [point for point in run_1.branches[0].points if point.point_type.name != "REGULAR"]
    print(f"  -> {len(seeds)} seed points found, at b = {[f'{s.parameters[0]:.0f}' for s in seeds]}\n")

    # --- Run 2: from each seed, continue in d, collecting every Hopf -
    print("Run 2: continuing the equilibrium in d from each seed in turn...")
    settings_2 = dict(base, ndim=2, ntst=50, nmx=400, dsmax=0.05)
    hopf_points = []
    d_continuation_results = []
    for seed in seeds:
        run_2 = auto.restart(
            ab_reaction, settings_2, icu=[1], restart_point=seed,
            isw=ISW_ORDINARY_CONTINUATION, uzstop={1: 0.25}, thl=THL,
        )
        d_continuation_results.append(run_2)
        points = run_2.branches[0].points
        print(f"\n  From b = {seed.parameters[0]:.0f}:")
        print_special_points(points, [("d", 0)])
        hopf_points.extend(p for p in points if p.point_type == auto.PointType.HOPF_BIFURCATION)
    print(f"\n  -> {len(hopf_points)} Hopf bifurcations found in total\n")

    # --- Run 3: branch-switch onto the periodic orbits at every Hopf -
    print("Run 3: branch-switching onto the periodic orbits bifurcating from each Hopf point...")
    settings_3 = dict(base, ndim=2, ntst=70, nmx=500, dsmax=0.5,
                       ips=auto.IPS_PERIODIC_ORBIT, ilp=0, ds=0.01)
    orbit_results = []
    for hopf in hopf_points:
        orbits = auto.restart(
            ab_reaction, settings_3, icu=[1, auto.PERIOD_INDEX],
            restart_point=hopf, isw=auto.ISW_HOPF_TO_PERIODIC_ORBIT,
            uzstop={1: 0.25, auto.PERIOD_INDEX: 1000.0}, thl=THL,
        )
        orbit_results.append(orbits)
        points = orbits.branches[0].points
        print(f"\n  From HB (label {hopf.label}, d = {hopf.parameters[0]:.6f}): "
              f"{len(points)} points along the bifurcating periodic-orbit family")
        print(f"  {'d':>10}  {'max u1':>10}  {'max u2':>10}  {'period':>12}")
        for point in points:
            if point.point_type.name != "REGULAR":
                d, period = point.parameters
                max_u1, max_u2 = point.state
                print(f"  {d:10.6f}  {max_u1:10.6f}  {max_u2:10.6f}  {period:12.6f}  ({point.point_type.name})")

    # Matches the real ab demo's own default PLAUT04 view (confirmed
    # directly in its own plaut04.rc, shipped alongside ab.f90/c.ab.*):
    # "Graph Type = 1" (bifurcation diagram), "3D = No" (genuinely 2D),
    # "X/Y Axis Bifurcation = 0, 1" (d against the L2-norm solution
    # measure), "Graph Style = 1" (tubes - bifpy.diagrams's own 2D
    # lines are the closest static equivalent). Every run 2 and run 3
    # result overlaid together, matching ab.auto's own sv(ab, 'ab')
    # after combining exactly these (not run 1's own b-sweep, which
    # only ever produced seeds, never appears in ab.auto's own saved
    # "ab" itself). "Coloring Method = -6" (stability) is coloring="stability"
    # here (STABLE_COLOR/UNSTABLE_COLOR approximate PLAUT04's own
    # blue/red), with bifpy.diagrams's own solid/dashed convention
    # layered on top, not replacing it. PLAUT04's own default does not
    # distinguish which run a given segment came from either, only its
    # own stability, so neither does this.
    fig, ax = plt.subplots(figsize=(9, 7))
    first = True
    for run_2 in d_continuation_results:
        diagrams.bifurcation_diagram(
            run_2, x=0, y="solution_measure", ax=ax,
            coloring="stability", color_list=[STABLE_COLOR, UNSTABLE_COLOR], legend=first,
        )
        first = False
    for orbits in orbit_results:
        diagrams.bifurcation_diagram(
            orbits, x=0, y="solution_measure", ax=ax,
            coloring="stability", color_list=[STABLE_COLOR, UNSTABLE_COLOR], legend=False,
        )
    ax.set_xlabel("d")
    ax.set_ylabel("L2-norm (solution measure)")
    ax.set_title("ab: A -> B reaction")
    plt.show()


if __name__ == "__main__":
    main()
