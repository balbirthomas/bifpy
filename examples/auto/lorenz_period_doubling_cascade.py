"""Continuing a large-amplitude periodic orbit of the Lorenz equations
directly from numerical starting data, then branch-switching twice in a
row at successive period-doubling bifurcations - with bifpy's Auto
Python API (bifpy.auto).

This is a direct port of Auto-07p's own "lor" demo (see
examples/auto/README.md for the full demo correspondence table) - same
model, parameter names/order, and continuation settings as the real
demo's own lor.f90/c.lor.1/c.lor.2/c.lor.3, following the real demo's
own lor.auto three-run structure, and using the same bundled numerical
starting data (lor.dat) the real demo itself ships.

The model is the same Lorenz equations
lorenz_equations_hopf_continuation.py (lrz) already ports elsewhere in
this directory:

    x' = sigma*(y - x)
    y' = rho*x - y - x*z
    z' = x*y - beta*z

but this example explores a genuinely different part of its own
bifurcation structure. lrz starts from the trivial equilibrium and
follows it to a Hopf bifurcation near rho = 24.7, well below the
classic chaotic regime; this example instead starts already on a large
periodic orbit at rho = 280 (deep in a periodic window found empirically
by the real demo's own author, far above where the Lorenz attractor is
usually studied), read in directly from lor.dat via run's own dat=
parameter - the same "Starting Strategies" mechanism (ii)
saddle_node_homoclinic_continuation.py (mtn) already establishes, used
here for an ordinary periodic orbit rather than a homoclinic one. As
rho decreases from 280, this orbit undergoes two period-doublings in a
row (period roughly doubling each time: about 0.43, then 0.98, then
2.0), branch-switched onto explicitly (isw=-1) exactly the same
"restart at a period-doubling point, continuing the new,
period-doubled family" technique
two_dimensional_map_period_doubling_cascade.py (dd2) already
establishes for a map's own period-doubling - this example is the first
in this directory to use that same technique for a periodic orbit of a
system of ODEs rather than a map's own fixed point.

Every value below matches the real installed Auto-07p (the auto-07p
Debian package) running lor.auto unmodified.

Ends by plotting all three runs together with bifpy.diagrams.bifurcation_diagram:
rho against the solution measure (the integral of x, IPLT=4 - see
periodically_forced_fitzhugh_nagumo_continuation.py's own docstring
for the general IPLT convention), colored by stability. lor ships no
plaut04.rc of its own - this matches abc's own axis choice (a plain 2D
bifurcation diagram, first icu entry against the solution measure),
the same default this directory already uses whenever a real demo has
no view of its own to match; all three runs share rho as their own
icu[0], so - unlike cir's or ffn's own two-panel layouts - they
overlay naturally on one shared axis here, the same abc/ab pattern.

Run this example with:

    source .venv/bin/activate
    python examples/auto/lorenz_period_doubling_cascade.py
"""

import pathlib

import matplotlib.pyplot as plt

from bifpy import auto, diagrams

LOR_DAT_PATH = pathlib.Path(__file__).parent / "data" / "lor.dat"

THL = {auto.PERIOD_INDEX: 0.0}  # see predator_prey_chain_hopf_continuation.py's own "A note on THL" for why this matters whenever the period is a free parameter

# PLAUT04's own default stable/unstable colors (see chemical_reaction_chain_hopf_continuation.py's own docstring)
STABLE_COLOR = "#012169"
UNSTABLE_COLOR = "#C8102E"


def lorenz_equations(state, parameters):
    """The right-hand side of the Lorenz equations, evaluated at the
    given state (containing x, y, z) and parameters (containing rho,
    beta and sigma, in that order - matching Auto-07p's own lor demo,
    the same convention lrz's own lorenz_equations_hopf_continuation.py
    already uses).
    """
    x, y, z = state[0], state[1], state[2]
    rho, beta, sigma = parameters[0], parameters[1], parameters[2]
    return [
        sigma * (y - x),
        rho * x - y - x * z,
        x * y - beta * z,
    ]


def starting_point(state, parameters, normalized_time):
    """Sets bifpy's starting parameter values: rho = 280, beta = 8/3,
    sigma = 10 - exactly Auto-07p's own lor demo's own STPNT. Leaves
    state untouched: lor.dat supplies the whole starting orbit's own
    shape instead, via run's own dat= parameter (see main() below) -
    the same convention saddle_node_homoclinic_continuation.py's own
    starting_point already establishes.
    """
    parameters[0] = 280.0
    parameters[1] = 8.0 / 3.0
    parameters[2] = 10.0


def base_settings():
    """The AUTO-constants common to every run below, matching
    Auto-07p's own c.lor.1/c.lor.2/c.lor.3 exactly except IRS/ISW/DS/
    NTST (set individually per run in main()).
    """
    return dict(
        ips=auto.IPS_PERIODIC_ORBIT,
        ndim=3,                    # three state variables: x, y, z
        npar=3,                    # the model has three parameters: rho, beta, sigma
        ncol=4, iad=3,             # 4 collocation points per mesh interval, re-adapted every 3 steps
        ilp=0,                     # folds are not exercised by this example
        isp=2,                     # detect every kind of special point Auto-07p knows about, including period-doubling
        mxbf=10,                   # max branch points to auto-trace from a branch point; positive traces mxbf in both directions, negative traces abs(mxbf) in one
        iads=1,                    # let Auto-07p adapt its step size automatically
        itmx=8, itnw=7, nwtn=3,    # Auto-07p's own Newton-iteration tuning constants
        jac=0,                     # let Auto-07p compute the equations' Jacobian itself
        dsmin=0.01, dsmax=25.0,    # allowed range for the (adapted) step size
        rl0=-1e300, rl1=1e300,     # no bound beyond uzstop below
        a0=-1e300, a1=1e300,       # no bound on the solution measure
        epsl=1e-7, epsu=1e-7, epss=1e-4,  # convergence tolerances
        iid=2,                     # write regular diagnostic output to fort.9
        iplt=4,                    # report the integral of x (NDIM + 1) as the solution measure, matching the real demo's own IPLT=4
    )


def print_branch(points):
    print(f"  {'TY':<18}  {'LAB':>4}  {'rho':>12}  {'integral x':>12}  "
          f"{'max x':>10}  {'max y':>10}  {'max z':>10}  {'period':>10}")
    for point in points:
        if point.point_type.name == "REGULAR":
            continue
        rho = point.parameters[0]
        max_x, max_y, max_z = point.state
        print(f"  {point.point_type.name:<18}  {point.label:4d}  {rho:12.5f}  "
              f"{point.solution_measure:12.5f}  {max_x:10.5f}  {max_y:10.5f}  "
              f"{max_z:10.5f}  {point.parameters[1]:10.5f}")


def main():
    base = base_settings()

    print("Run 1: a periodic orbit branch starting from lor.dat's own numerical data...")
    settings_1 = dict(base, ntst=20, ds=-0.5)
    run_1 = auto.run(
        lorenz_equations, starting_point, settings_1, icu=[1, auto.PERIOD_INDEX],
        uzstop={1: 200.0}, thl=THL, dat=LOR_DAT_PATH,
    )
    print_branch(run_1.branches[0].points)
    pd_1 = next(p for p in run_1.branches[0].points if p.point_type == auto.PointType.PERIOD_DOUBLING)

    print("\nRun 2: branch-switching (isw=-1) at that period-doubling point...")
    settings_2 = dict(base, ntst=40, ds=-0.1)
    run_2 = auto.restart(
        lorenz_equations, settings_2, icu=[1, auto.PERIOD_INDEX],
        restart_point=pd_1, isw=-1, uzstop={1: 200.0}, thl=THL,
    )
    print_branch(run_2.branches[0].points)
    pd_2 = next(p for p in run_2.branches[0].points if p.point_type == auto.PointType.PERIOD_DOUBLING)

    print("\nRun 3: branch-switching (isw=-1) again, at the second period-doubling point...")
    settings_3 = dict(base, ntst=60, ds=0.1)
    run_3 = auto.restart(
        lorenz_equations, settings_3, icu=[1, auto.PERIOD_INDEX],
        restart_point=pd_2, isw=-1, uzstop={1: 200.0}, thl=THL,
    )
    print_branch(run_3.branches[0].points)
    pd_3 = next(p for p in run_3.branches[0].points if p.point_type == auto.PointType.PERIOD_DOUBLING)

    print(
        "\nThe period roughly doubles at each step "
        f"({pd_1.parameters[1]:.4f} -> {pd_2.parameters[1]:.4f} -> "
        f"{pd_3.parameters[1]:.4f}), the start of the "
        "Lorenz system's own period-doubling route to chaos at this rho."
    )

    ax = diagrams.bifurcation_diagram(
        run_1, x=0, y="solution_measure",
        coloring="stability", color_list=[STABLE_COLOR, UNSTABLE_COLOR],
    )
    for run in (run_2, run_3):
        diagrams.bifurcation_diagram(
            run, x=0, y="solution_measure", ax=ax,
            coloring="stability", color_list=[STABLE_COLOR, UNSTABLE_COLOR], legend=False,
        )
    ax.set_xlabel("rho")
    ax.set_ylabel("integral of x (solution measure)")
    ax.set_title("lor: Lorenz equations period-doubling cascade")
    plt.show()


if __name__ == "__main__":
    main()
