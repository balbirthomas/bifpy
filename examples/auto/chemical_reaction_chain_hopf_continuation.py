"""Continuing the stationary states of the A -> B -> C chemical
reaction, then branch-switching from every Hopf bifurcation found
along the way onto its own family of periodic orbits - with bifpy's
Auto Python API (bifpy.auto).

This is a direct port of Auto-07p's own "abc" demo (see
examples/auto/README.md for the full demo correspondence table) - same
model, parameter names/order, and continuation settings as the real
demo's own abc.f90/c.abc.1/c.abc.2 (Doedel and Heinemann, 1983).

The model is a continuously-stirred tank reactor running the A -> B ->
C reaction chain, in dimensionless concentration/temperature variables
(u1, u2, u3):

    u1' = -u1 + d*(1-u1)*e^u3
    u2' = -u2 + d*e^u3*(1 - u1 - s*u2)
    u3' = -u3 - beta*u3 + d*b*e^u3*(1 - u1 + alpha*s*u2)

d (the Damkohler number, a dimensionless residence time) is the free
parameter; alpha, beta, b and s are fixed. Unlike
hopf_branch_switching.py's own single Hopf point (a hand-picked
textbook normal form) or predator_prey_chain_hopf_continuation.py's
own single restart from one specific Hopf point, this real reactor
model's equilibrium branch crosses *four* separate Hopf bifurcations
as d increases - this example branch-switches from every one of them
in turn, the same "loop over every point of interest" idiom Auto-07p's
own abc.auto uses (a Python for loop over the labeled Hopf points the
first run found), each producing its own family of periodic orbits
(temperature/concentration oscillations) with its own fold (a point
where two periodic orbits of different amplitude merge).

Ends by plotting every run together with bifpy.diagrams.bifurcation_diagram,
matching the real demo's own default PLAUT04 view exactly (confirmed
directly in its own plaut04.rc, shipped alongside abc.f90/c.abc.*): a
2D bifurcation diagram (plaut04.rc's own "3D = No"), d against the
L2-norm solution measure ("X/Y Axis Bifurcation = 0, 1"), colored by
stability (coloring="stability" - plaut04.rc's own "Coloring
Method = -6"; STABLE_COLOR/UNSTABLE_COLOR below approximate PLAUT04's
own blue/red, confirmed directly against its own manual) - PLAUT04's
own tube style has no real 2D equivalent, so bifpy.diagrams draws
ordinary lines instead, solid/dashed by stability too (bifpy.diagrams's
own convention, layered on top of color here, not replacing it).

Run this example with:

    source .venv/bin/activate
    python examples/auto/chemical_reaction_chain_hopf_continuation.py
"""

import math

import matplotlib.pyplot as plt
import numpy

from bifpy import auto, diagrams

THL = {auto.PERIOD_INDEX: 0.0}  # see predator_prey_chain_hopf_continuation.py's own "A note on THL" for why this matters once the period is a free parameter

# PLAUT04's own default stable/unstable colors (confirmed directly
# against Auto-07p's own manual: "blue is stable, and red is unstable")
# - not pixel-identical to its own literal (0,0,1)/(1,0,0), but the
# same blue/red families.
STABLE_COLOR = "#012169"
UNSTABLE_COLOR = "#C8102E"


def reaction_chain(state, parameters):
    """The right-hand side of the A -> B -> C reaction's three
    equations, evaluated at the given state (containing u1, u2, u3)
    and parameters (containing d, alpha, beta, b, s, in that order -
    matching Auto-07p's own abc demo).
    """
    u1, u2, u3 = state[0], state[1], state[2]
    d, alpha, beta, b, s = parameters[0], parameters[1], parameters[2], parameters[3], parameters[4]
    e = math.exp(u3)
    unreacted = 1 - u1
    return [
        -u1 + d * unreacted * e,
        -u2 + d * e * (unreacted - s * u2),
        -u3 - beta * u3 + d * b * e * (unreacted + alpha * s * u2),
    ]


def starting_point(state, parameters, normalized_time):
    """Sets bifpy's starting point: the origin (the unreacted state),
    at d = 0 - exactly Auto-07p's own abc demo's own STPNT. beta and s
    are stored as their own nearest single-precision value widened back
    to double, matching abc.f90's own real STPNT exactly: its own
    literals "1.55" and "0.04" have no D0 suffix, so gfortran evaluates
    each as default REAL (32-bit) before ever assigning into the
    DOUBLE PRECISION PAR array - unlike 0.0, 1.0 and 8.0 (each exactly
    representable in single precision, so this rounding is a no-op for
    them), 1.55 and 0.04 are not, and the resulting few-significant-
    digit difference from their own "true" double-precision values is
    what a real Auto-07p run actually starts from (the same mechanism
    chemical_reaction_chain_limit_cycle_locus_continuation.py's own
    docstring describes at length). normalized_time is not meaningful
    for an equilibrium - this example does not use it.
    """
    parameters[0] = 0.0
    parameters[1] = 1.0
    parameters[2] = float(numpy.float32(1.55))
    parameters[3] = 8.0
    parameters[4] = float(numpy.float32(0.04))
    state[0] = 0.0
    state[1] = 0.0
    state[2] = 0.0


def main():
    equilibrium_settings = dict(
        ips=auto.IPS_EQUILIBRIUM,  # continuing equilibria of a system of ODEs
        ndim=3,                    # three state variables: u1, u2, u3
        npar=5,                    # the model has five parameters: d, alpha, beta, b, s
        nmx=130,                   # stop after at most 130 computed points
        ntst=15, ncol=4, iad=3,    # unused for an equilibrium; Auto-07p's own defaults
        ilp=1,                     # detect folds (this model has none along the way, but harmless to ask)
        isp=1,                     # detect ordinary special points, including Hopf bifurcations
        mxbf=10,                   # max branch points to auto-trace from a branch point; positive traces mxbf in both directions, negative traces abs(mxbf) in one
        iads=1,                    # let Auto-07p adapt its step size automatically
        itmx=8, itnw=5, nwtn=3,    # Auto-07p's own Newton-iteration tuning constants
        jac=0,                     # let Auto-07p compute the equations' Jacobian itself
        ds=0.02,                   # initial step size along the branch
        dsmin=0.001, dsmax=0.1,    # allowed range for the (adapted) step size
        rl0=-1e300, rl1=1e300,     # no bound beyond uzstop below
        a0=-1e300, a1=1e300,       # no bound on the solution measure
        epsl=1e-7, epsu=1e-7, epss=1e-4,  # convergence tolerances
        iid=2,                     # write regular diagnostic output to fort.9
        iplt=0,                    # report the L2-norm as the solution measure (Auto-07p's own default)
    )

    print("Run 1: continuing the equilibrium in d...")
    result = auto.run(
        reaction_chain, starting_point, equilibrium_settings, icu=[1],
        uzstop={1: 0.4}, thl=THL,
    )
    all_points = [point for branch in result.branches for point in branch.points]
    hopf_points = [point for point in all_points if point.point_type == auto.PointType.HOPF_BIFURCATION]
    print(f"Found {len(hopf_points)} Hopf bifurcations:")
    for point in hopf_points:
        print(f"  HB (label {point.label}) at d = {point.parameters[0]:.6f}, "
              f"u = ({point.state[0]:.6f}, {point.state[1]:.6f}, {point.state[2]:.6f})")

    print("\nRun 2: branch-switching onto the periodic orbits bifurcating from each Hopf point in turn...")
    periodic_orbit_settings = dict(equilibrium_settings)
    periodic_orbit_settings["ips"] = auto.IPS_PERIODIC_ORBIT
    periodic_orbit_settings["ntst"] = 25
    periodic_orbit_settings["nmx"] = 200

    orbit_results = []
    for hopf in hopf_points:
        orbits = auto.restart(
            reaction_chain, periodic_orbit_settings, icu=[1, auto.PERIOD_INDEX],
            restart_point=hopf, isw=auto.ISW_HOPF_TO_PERIODIC_ORBIT,
            uzstop={1: 0.25}, thl=THL,
        )
        orbit_results.append(orbits)
        points = orbits.branches[0].points
        print(f"\n  From HB (label {hopf.label}, d = {hopf.parameters[0]:.6f}): "
              f"{len(points)} points along the bifurcating periodic-orbit family")
        print(f"  {'d':>10}  {'max u1':>10}  {'max u2':>10}  {'max u3':>10}  {'period':>10}")
        for point in points:
            if point.point_type.name != "REGULAR":
                d, period = point.parameters
                max_u1, max_u2, max_u3 = point.state
                print(f"  {d:10.6f}  {max_u1:10.6f}  {max_u2:10.6f}  {max_u3:10.6f}  "
                      f"{period:10.6f}  ({point.point_type.name})")

    # Matches the real abc demo's own default PLAUT04 view (confirmed
    # directly in its own plaut04.rc, shipped alongside abc.f90/c.abc.*):
    # "Graph Type = 1" (bifurcation diagram, not a solution diagram),
    # "3D = No" (genuinely 2D), "X/Y Axis Bifurcation = 0, 1" (d against
    # the L2-norm solution measure), "Graph Style = 1" (tubes - bifpy.diagrams's
    # own 2D lines are the closest static equivalent), every run
    # (equilibrium plus all four bifurcating periodic-orbit families)
    # overlaid together with coloring="stability" (plaut04.rc's own
    # "Coloring Method = -6"): stable runs colored STABLE_COLOR, unstable
    # ones UNSTABLE_COLOR - PLAUT04's own default convention, confirmed
    # directly against its own manual ("blue is stable, and red is
    # unstable") - stability is still solid/dashed too, bifpy.diagrams's
    # own convention layered on top, not replaced by color. Matches
    # abc.auto's own save(abc, 'abc') after combining every run into
    # one - PLAUT04's own default does not distinguish which of these
    # runs a given segment came from at all, only its own stability, so
    # neither does this.
    fig, ax = plt.subplots(figsize=(9, 7))
    diagrams.bifurcation_diagram(
        result, x=0, y="solution_measure", ax=ax,
        coloring="stability", color_list=[STABLE_COLOR, UNSTABLE_COLOR],
    )
    for orbits in orbit_results:
        diagrams.bifurcation_diagram(
            orbits, x=0, y="solution_measure", ax=ax,
            coloring="stability", color_list=[STABLE_COLOR, UNSTABLE_COLOR], legend=False,
        )
    ax.set_xlabel("d")
    ax.set_ylabel("L2-norm (solution measure)")
    ax.set_title("abc: A -> B -> C reaction chain")
    plt.show()


if __name__ == "__main__":
    main()
