"""Continuing the periodic orbits bifurcating from each of a
three-species food chain's own four Hopf bifurcations in turn, stopping
each run once a combined norm - computed inside pvls via Auto-07p's own
real GETP function, not approximated - crosses a bound, with bifpy's
Auto Python API (bifpy.auto).

This is a direct port of Auto-07p's own "pp3" demo (see
examples/auto/README.md for the full demo correspondence table) - same
model, parameter names/order, and settings as the real demo's own
pp3.f90/c.pp3. pp3 reuses the exact same three-species food chain
equations as the "ppp" demo (see
predator_prey_chain_hopf_continuation.py's own docstring for the
model's own biological motivation), with one parameter value genuinely
different: pp3.f90's own STPNT sets PAR(4) = 4.0, where ppp's own
STPNT sets it to 3.0. The same equations do not imply the same
starting parameters - each demo's own STPNT must be read directly
rather than reused from a similar-looking port, since the two produce
different equilibria, different Hopf locations, and a different
continuation path entirely.

The point of this particular port is Auto-07p's own PVLS/GETP
mechanism (bifpy.auto.PvlsExtras.getp) - pp3.f90's own PVLS is:

    r1 = GETP('NRM',1,U)
    r2 = GETP('NRM',2,U)
    r3 = GETP('NRM',3,U)
    PAR(9) = SQRT(r1**2 + r2**2 + r3**2)

a combined L2-norm across all three state variables, computed over the
*entire* periodic orbit (not just one point of it) via Auto-07p's own
real, weighted-quadrature norm function - reproduced below almost
verbatim as extras.getp('NRM', 1)/2/3. c.pp3's own UZSTOP bounds this
same PAR(9) at 1.20, stopping the continuation once the orbit's own
combined amplitude gets that large - not reached by any of the four
branches followed below, whose own shared UZSTOP=0.30 bound on PAR(1)
is what actually stops each of them first.

Run 1 continues the equilibrium in p1, and, exactly like
fish_harvest_hopf_continuation.py's own pp2 demo, Auto-07p's own
automatic branch-switching (settings["mxbf"]) follows every branch
point it finds onto a whole new branch in both directions - three
branches in total, carrying four Hopf bifurcations between them (two on
each of the two non-trivial branches). Run 2 then branch-switches from
each of those four Hopf points in turn (matching the real demo's own
"for solution in pp3('HB')" loop) onto its own bifurcating
periodic-orbit family, all four continued with identical settings.

Only two of the real pp3.auto script's three top-level runs are ported
here: the initial equilibrium continuation (Run 1 above) and the
periodic-orbit continuation loop that actually exercises PVLS/GETP (Run
2 above, covering every Hopf point Run 1 finds). The real demo's own
third run (continuing one specific Hopf bifurcation as a two-parameter
locus) does not use PVLS at all and is, model-equations-wise, identical
in structure to predator_prey_chain_hopf_continuation.py's own
already-ported run 3 - porting it again here would add no further
verification of anything new.

Ends by plotting Run 1 and all four of Run 2's own periodic-orbit
families together with bifpy.diagrams.bifurcation_diagram, matching the
real demo's own default PLAUT04 view (its own plaut04.rc: "Graph Type
= 1", "3D = No", "X/Y Axis Bifurcation = 0, 2" - PLAUT04's own raw
column 2 is U(1)/"max u1", not the L2-norm every other example in this
directory defaults to), colored by stability ("Coloring Method
Bifurcation = -6"). Its own final save(pp3,'pp3') combines every one of
these five branches into one file, matching this plot's own single
shared set of axes rather than several separate panels.

Run this example with:

    source .venv/bin/activate
    python examples/auto/food_chain_periodic_orbit_pvls_bound.py
"""

import math

import matplotlib.pyplot as plt

from bifpy import auto, diagrams

# PLAUT04's own default stable/unstable colors (see chemical_reaction_chain_hopf_continuation.py's own docstring)
STABLE_COLOR = "#012169"
UNSTABLE_COLOR = "#C8102E"

THL = {auto.PERIOD_INDEX: 0.0}  # see predator_prey_chain_hopf_continuation.py's own "A note on THL"


def food_chain(state, parameters):
    """The right-hand side of the three-species food chain's
    equations - see predator_prey_chain_hopf_continuation.py's own
    docstring for the model itself (identical equations; different
    parameter values - see this module's own docstring).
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
    p1 = 0 - exactly Auto-07p's own pp3 demo's own STPNT (PAR(4) = 4.0,
    not the 3.0 predator_prey_chain_hopf_continuation.py's own STPNT
    uses for the same-shaped equations - see this module's own
    docstring).
    """
    state[0] = 1.0
    state[1] = 0.0
    state[2] = 0.0
    parameters[0] = 0.0
    parameters[1] = 0.25
    parameters[2] = 0.5
    parameters[3] = 4.0
    parameters[4] = 3.0
    parameters[5] = 5.0


def combined_norm_pvls(state, parameters, extras):
    """Records PAR(9) = sqrt(r1^2 + r2^2 + r3^2), where each r is
    Auto-07p's own real GETP('NRM', ic, U) - the properly weighted
    L2-norm of state variable ic across the whole mesh (a single
    point's own value, for the equilibrium run below) - reproducing
    Auto-07p's own real pp3.f90's own PVLS subroutine exactly, via
    extras.getp rather than an independent Python reimplementation of
    GETP's own formula.
    """
    r1 = extras.getp("NRM", 1)
    r2 = extras.getp("NRM", 2)
    r3 = extras.getp("NRM", 3)
    parameters[8] = math.sqrt(r1 ** 2 + r2 ** 2 + r3 ** 2)


def main():
    equilibrium_settings = dict(
        ips=auto.IPS_EQUILIBRIUM,  # continuing equilibria of a system of ODEs
        ndim=3,                    # three state variables: u1, u2, u3
        npar=9,                    # the model has six own parameters, plus PAR(9) for the pvls-computed norm
        nmx=200,                   # stop after at most 200 computed points
        ntst=20, ncol=4, iad=3,    # matching the real demo's own c.pp3
        ilp=1,                     # detect folds
        isp=2,                     # detect every kind of special point Auto-07p knows about
        mxbf=2,                    # matching the real demo's own MXBF=2 exactly
        iads=1,                    # let Auto-07p adapt its step size automatically
        itmx=9, itnw=5, nwtn=3,    # Auto-07p's own Newton-iteration tuning constants
        jac=0,                     # let Auto-07p compute the equations' Jacobian itself
        ds=0.01,                   # initial step size along the branch
        dsmin=0.0001, dsmax=0.02,  # allowed range for the (adapted) step size
        rl0=-1e300, rl1=1e300,     # no bound beyond uzstop below - the real demo's own c.pp3 sets none either
        a0=-1e300, a1=1e300,       # no bound on the solution measure
        epsl=1e-8, epsu=1e-8, epss=1e-6,  # convergence tolerances
        iid=2,                     # write regular diagnostic output to fort.9
        iplt=0,                    # report the L2-norm as the solution measure (Auto-07p's own default)
    )

    print("Run 1: continuing the equilibrium in p1...")
    result = auto.run(
        food_chain, starting_point, equilibrium_settings, icu=[1],
        pvls=combined_norm_pvls, uzstop={1: [1.0, 0.0], 9: 1.2}, thl=THL,
    )
    all_points = [point for branch in result.branches for point in branch.points]
    for point in all_points:
        if point.point_type.name != "REGULAR":
            print(f"  {point.point_type.name:<22} label={point.label:<3} p1={point.parameters[0]:10.6f}  "
                  f"u1={point.state[0]:9.6f}  u2={point.state[1]:9.6f}  u3={point.state[2]:9.6f}")

    hopf_points = [point for point in all_points if point.point_type == auto.PointType.HOPF_BIFURCATION]
    print(f"\n  -> found {len(hopf_points)} Hopf bifurcations: "
          f"{', '.join(f'HB{n} (label {p.label}, p1={p.parameters[0]:.6f})' for n, p in enumerate(hopf_points, start=1))}\n")

    # --- Run 2: branch-switch onto each Hopf point's own bifurcating
    # periodic orbits in turn, stopping via a pvls-computed bound on
    # the combined norm - matching the real demo's own
    # "for solution in pp3('HB')" loop exactly (see this module's own
    # docstring: only run 3, structurally identical to ppp's own
    # already-ported one, is skipped) ---------------------------------
    periodic_orbit_settings = dict(equilibrium_settings)
    periodic_orbit_settings["ips"] = auto.IPS_PERIODIC_ORBIT
    periodic_orbit_settings["ilp"] = 0
    periodic_orbit_settings["nmx"] = 50
    periodic_orbit_settings["ds"] = 0.1
    periodic_orbit_settings["dsmax"] = 0.02
    orbit_results = []
    for n, hopf_point in enumerate(hopf_points, start=1):
        print(f"Run 2, from HB{n}: branch-switching onto its own bifurcating periodic orbits...")
        orbits = auto.restart(
            food_chain, periodic_orbit_settings, icu=[1, auto.PERIOD_INDEX],
            restart_point=hopf_point, isw=auto.ISW_HOPF_TO_PERIODIC_ORBIT,
            pvls=combined_norm_pvls, thl=THL,
            uzr={1: [0.15, 0.20, 0.25, 0.35, 0.40]},
            uzstop={1: [1.0, 0.0, 0.30], 9: 1.20},
        )
        orbit_results.append(orbits)
        branch = orbits.branches[0]
        print(f"Computed {len(branch.points)} points; labeled points:\n")
        print(f"{'p1':>10}  {'PAR(9)':>10}  {'max u1':>10}  {'max u2':>10}  {'period':>10}  {'type':<20}")
        for point in branch.labeled_points:
            p1 = point.parameters[0]
            combined_norm = point.all_parameters[8]  # PAR(9), 0-based
            max_u1, max_u2, _max_u3 = point.state
            period = point.parameters[1]
            print(f"{p1:10.6f}  {combined_norm:10.6f}  {max_u1:10.6f}  {max_u2:10.6f}  "
                  f"{period:10.6f}  {point.point_type.name:<20}")
        print()

    branches = list(result.branches) + [orbits.branches[0] for orbits in orbit_results]
    ax = diagrams.bifurcation_diagram(
        branches, x=0, y="U(1)",
        coloring="stability", color_list=[STABLE_COLOR, UNSTABLE_COLOR],
    )
    ax.set_xlabel("p1")
    ax.set_ylabel("u1")
    ax.set_title("pp3: three-species food chain, PVLS-bounded periodic orbits")
    plt.show()


if __name__ == "__main__":
    main()
