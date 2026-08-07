"""Continuing coupled pendula's in-phase rotations to a period-doubling
bifurcation, branch-switching onto the out-of-phase family it
bifurcates into and two further secondary branches beyond that, then
continuing the original period-doubling bifurcation itself as a two-
parameter locus - with bifpy's Auto Python API (bifpy.auto).

This is a direct port of Auto-07p's own "pen" demo (see
examples/auto/README.md for the full demo correspondence table) - same
model, parameter names/order, and continuation settings as the real
demo's own pen.f90/c.pen.1-6, following the real demo's own pen.auto
six-run structure, and using the same bundled numerical starting data
(pen.dat) the real demo itself ships (the same run's own dat=
mechanism saddle_node_homoclinic_continuation.py (mtn) and
lorenz_period_doubling_cascade.py (lor) already establish).

The model is two identical pendula (or, equivalently, two coupled
Josephson junctions in rotation), each driven by a constant torque RI
and coupled to the other with strength GAMMA:

    ph1' = ps1
    ph2' = ps2
    ps1' = -EPS*ps1 - sin(ph1) + RI + GAMMA*(ph2 - ph1)
    ps2' = -EPS*ps2 - sin(ph2) + RI + GAMMA*(ph1 - ph2)

RI (PAR(3)) is continued in runs 1-4 below (with the period, PAR(11),
always free alongside it - the same two-parameter periodic-orbit
convention lorenz_equations_hopf_continuation.py's own restart already
establishes); EPS (PAR(2)) joins them in runs 5-6.

Run 1 starts already on a large-amplitude in-phase rotation (read in
from pen.dat) and finds a period-doubling bifurcation as RI decreases.
Run 2 branch-switches (ISW=-1) onto the out-of-phase family this
bifurcates into - itself crossing two further branch points. Runs 3
and 4 branch-switch onto each of those in turn, without further
bifurcation detection (matching the real demo's own comments almost
verbatim - ISP=1 does not detect branch points for periodic orbits,
only Floquet multipliers, the same convention
hopf_to_homoclinic_orbit_continuation.py's own docstring already
establishes for ISP=1's meaning there). Runs 5 and 6 instead return to
run 1's own period-doubling point and continue it directly as a two-
parameter locus (ISW=auto.ISW_SPECIAL_POINT_LOCUS, the same technique
cusp_fold_locus_continuation.py's own fold locus and
henon_map_bifurcation_continuation.py's own torus/fold/period-doubling
loci already establish - the first example in this directory to use it
for a period-doubling locus of a periodic orbit of a system of ODEs,
rather than of a map).

Every value below matches the real installed Auto-07p (the auto-07p
Debian package) running pen.auto unmodified - digit for digit through
run 1's own period-doubling point (label 2), whose state is exactly
ph1=ph2, ps1=ps2 on both sides. From run 2 onward there is one genuine,
narrow behavioural difference: the model has an exact ph1<->ph2
symmetry (swapping which pendulum is "first" leaves the equations
unchanged), and run 2's own branch-switch (ISW=-1) off that period-
doubling point lands on one of two equally-valid, mirror-image out-of-
phase branches - bifpy's own choice there is the other mirror image of
the real demo's own choice, under exactly a ph1<->ph2, ps1<->ps2
relabeling. Runs 3 and 4 each simply restart from one of run 2's own
two branch points, so they inherit that same relabeling automatically,
not as a second, independent choice of their own - each one's own
values match the real demo's own corresponding run (3 with 3, 4 with
4, not swapped with each other) under the same relabeling run 2
already shows. This choice is fully deterministic and reproducible on
both sides, not something that varies between separate invocations of
either implementation.

All six calls below run via transpile=True (see
docs/guide/native_execution.rst), including Run 1's own dat=PEN_DAT_PATH
numerical starting data and Runs 5-6's own period-doubling locus
(ISW_SPECIAL_POINT_LOCUS - the second port in this directory, after
chemical_reaction_chain_limit_cycle_locus_continuation.py's own fold/
branch-point loci, to exercise transpile=True's special-point-locus
support). Every value throughout all six runs matches the interpreted
path exactly. Completes in around three seconds.

This is not a wrong or missing solution - it is an unavoidable
consequence of restarting a genuinely symmetric bifurcation through
Auto-07p's own real restart-file format (WRTBV8's own
FORMAT(4X,7ES19.10E3), 11 significant digits - the same precision
floor chemical_reaction_chain_limit_cycle_locus_continuation.py's own
docstring describes). That precision floor already leaves run 1's own
period-doubling point matching the real demo to only about 10
significant digits in RI and period (rather than being bit-identical),
even though its state is otherwise exactly symmetric on both sides.
The branch-switching calculation run 2 performs has two equally valid
solutions when its own input is exactly symmetric; that last-digit
residual is enough to make the two solutions numerically
distinguishable, and each implementation's own last-digit rounding
favors a different one of the two.

pen ships no plaut04.rc of its own and its own pen.auto never calls
plot() either, so there is no official PLAUT04 view to match here -
ends instead by plotting two panels of bifpy.diagrams.bifurcation_
diagram: RI against the solution measure for runs 1-4 together
(stability-colored, Auto-07p's own usual default axes for a periodic-
orbit family), and EPS against RI for the period-doubling locus itself,
runs 5-6 together (one fixed color, the same two-parameter-locus idiom
limit_cycle_branch_point_locus_continuation.py's own p1-p2 panel
already establishes).

Run this example with:

    source .venv/bin/activate
    python examples/auto/coupled_pendula_period_doubling_locus.py
"""

import math
import pathlib

import matplotlib.pyplot as plt
import numpy

from bifpy import auto, diagrams

PEN_DAT_PATH = pathlib.Path(__file__).parent / "data" / "pen.dat"

THL = {auto.PERIOD_INDEX: 0.0}  # see predator_prey_chain_hopf_continuation.py's own "A note on THL" for why this matters whenever the period is a free parameter

STABLE_COLOR = "#012169"
UNSTABLE_COLOR = "#C8102E"


def coupled_pendula(state, parameters):
    """The coupled pendula's right-hand side, evaluated at the given
    state (containing ph1, ph2, ps1, ps2) and parameters (containing
    GAMMA, EPS, RI, in that order - matching Auto-07p's own pen demo).
    """
    ph1, ph2, ps1, ps2 = state[0], state[1], state[2], state[3]
    gamma, eps, ri = parameters[0], parameters[1], parameters[2]
    return [
        ps1,
        ps2,
        -eps * ps1 - math.sin(ph1) + ri + gamma * (ph2 - ph1),
        -eps * ps2 - math.sin(ph2) + ri + gamma * (ph1 - ph2),
    ]


def starting_point(state, parameters, normalized_time):
    """Sets bifpy's starting parameter values: GAMMA=0.175, EPS=0.1,
    RI=0.4 - exactly Auto-07p's own pen demo's own STPNT. Also sets
    parameters[auto.PERIOD_INDEX - 1] to 1.5738797205, the actual
    period matching pen.dat's own scaled time variable. Every one of
    these is stored as its own nearest single-precision value widened
    back to double, matching pen.f90's own real STPNT exactly: none of
    its own literals (including the 11-digit-looking "1.5738797205")
    has a D0 suffix, so gfortran evaluates each as default REAL
    (32-bit) - only accurate to about 7 significant digits regardless
    of how many were written - before ever assigning into the DOUBLE
    PRECISION PAR array. GAMMA is never itself continued in any of
    this demo's six runs, so its own few-significant-digit difference
    from 0.175's own "true" double-precision value persists throughout
    (EPS and RI do each eventually become free, in later runs, so only
    their own starting values here are affected; the period is
    corrected by Auto-07p's own first corrector step regardless).
    Leaves state untouched: pen.dat supplies the whole starting
    orbit's own shape instead, via run's own dat= parameter (see
    main() below) - the same convention
    saddle_node_homoclinic_continuation.py's own starting_point
    already establishes.
    """
    parameters[0] = float(numpy.float32(0.175))
    parameters[1] = float(numpy.float32(0.1))
    parameters[2] = float(numpy.float32(0.4))
    parameters[auto.PERIOD_INDEX - 1] = float(numpy.float32(1.5738797205))


def print_points(points, columns):
    """Prints every non-REGULAR point found along points, one line
    each - its own point type, label, state maxima, and parameter
    values (columns gives each printed parameter's own name and
    position in point.parameters, in print order - runs 1-4 continue
    (RI, period), while runs 5-6 continue (EPS, RI, period), so this
    cannot be a fixed pair of columns across every run below).
    """
    for point in points:
        if point.point_type.name == "REGULAR":
            continue
        max_ph1, max_ph2, max_ps1, max_ps2 = point.state
        parameter_values = "  ".join(f"{name}={point.parameters[index]:8.5f}" for name, index in columns)
        print(f"  {point.point_type.name:<15}  label={point.label:<3}  {parameter_values}  "
              f"max(ph1,ph2,ps1,ps2)=({max_ph1:7.4f}, {max_ph2:7.4f}, {max_ps1:7.4f}, {max_ps2:7.4f})")


def main():
    base = dict(
        ips=auto.IPS_PERIODIC_ORBIT,
        ndim=4,                    # four state variables: ph1, ph2, ps1, ps2
        npar=11,                   # the model has three own parameters, plus Auto-07p's own reserved PAR(11) for the period
        ncol=4, iad=3,             # 4 collocation points per mesh interval, re-adapted every 3 steps
        ilp=0,                     # folds are not exercised by this example
        mxbf=10,                   # max branch points to auto-trace from a branch point; positive traces mxbf in both directions, negative traces abs(mxbf) in one
        iads=1,                    # let Auto-07p adapt its step size automatically
        itmx=8, itnw=7, nwtn=3,    # Auto-07p's own Newton-iteration tuning constants
        jac=0,                     # let Auto-07p compute the equations' Jacobian itself
        rl0=-1e300, rl1=1e300,     # no bound beyond uzstop below
        a0=-1e300, a1=1e300,       # no bound on the solution measure
        epsl=1e-7, epsu=1e-7, epss=1e-4,  # convergence tolerances
        iid=2,                     # write regular diagnostic output to fort.9
        iplt=0,                    # report the L2-norm as the solution measure (Auto-07p's own default)
    )

    print("Run 1: a large-amplitude in-phase rotation starting from pen.dat's own numerical data...")
    settings_1 = dict(base, ntst=15, isp=2, nmx=200, dsmin=0.01, dsmax=0.1, ds=-0.1)
    result_1 = auto.run(
        coupled_pendula, starting_point, settings_1, icu=[3, auto.PERIOD_INDEX],
        uzstop={auto.PERIOD_INDEX: 30.0}, thl=THL, dat=PEN_DAT_PATH, transpile=True,
    )
    ri_period_columns = [("RI", 0), ("period", 1)]
    eps_ri_period_columns = [("EPS", 0), ("RI", 1), ("period", 2)]

    print_points(result_1.branches[0].points, ri_period_columns)
    pd_1 = next(p for p in result_1.branches[0].points if p.point_type == auto.PointType.PERIOD_DOUBLING)
    print(f"  -> period-doubling found at RI = {pd_1.parameters[0]:.6f}\n")

    print("Run 2: branch-switching (ISW=-1) onto the out-of-phase family...")
    settings_2 = dict(base, ntst=30, isp=2, nmx=200, dsmin=0.01, dsmax=0.5, ds=-0.1)
    result_2 = auto.restart(
        coupled_pendula, settings_2, icu=[3, auto.PERIOD_INDEX], restart_point=pd_1,
        isw=-1, uzstop={auto.PERIOD_INDEX: 30.0}, thl=THL, transpile=True,
    )
    print_points(result_2.branches[0].points, ri_period_columns)
    branch_points = [p for p in result_2.branches[0].points if p.point_type == auto.PointType.BRANCH_POINT]
    bp_1, bp_2 = branch_points[0], branch_points[1]
    print()

    settings_34 = dict(base, ntst=30, isp=1, nmx=200, dsmin=0.01, dsmax=0.5, ds=-0.1)
    print("Run 3: branch-switching (ISW=-1) onto a secondary branch from the first branch point...")
    result_3 = auto.restart(
        coupled_pendula, settings_34, icu=[3, auto.PERIOD_INDEX], restart_point=bp_1,
        isw=-1, uzstop={auto.PERIOD_INDEX: 30.0}, thl=THL, transpile=True,
    )
    print_points(result_3.branches[0].points, ri_period_columns)

    print("\nRun 4: branch-switching (ISW=-1) onto a secondary branch from the second branch point...")
    result_4 = auto.restart(
        coupled_pendula, settings_34, icu=[3, auto.PERIOD_INDEX], restart_point=bp_2,
        isw=-1, uzstop={auto.PERIOD_INDEX: 30.0}, thl=THL, transpile=True,
    )
    print_points(result_4.branches[0].points, ri_period_columns)

    print("\nRun 5: returning to run 1's own period-doubling point, starting its own two-parameter locus...")
    settings_56 = dict(base, ntst=15, isp=1, nmx=50, dsmin=0.01, dsmax=0.5, ds=0.1)
    result_5 = auto.restart(
        coupled_pendula, settings_56, icu=[2, 3, auto.PERIOD_INDEX], restart_point=pd_1,
        isw=auto.ISW_SPECIAL_POINT_LOCUS, uzstop={auto.PERIOD_INDEX: 30.0}, thl=THL, transpile=True,
    )
    print_points(result_5.branches[0].points, eps_ri_period_columns)
    seed = result_5.branches[0].points[-1]

    print("\nRun 6: continuing that same locus further, restarting from run 5's own endpoint...")
    result_6 = auto.restart(
        coupled_pendula, settings_56, icu=[2, 3, auto.PERIOD_INDEX], restart_point=seed,
        isw=auto.ISW_SPECIAL_POINT_LOCUS, uzstop={auto.PERIOD_INDEX: 30.0}, thl=THL, transpile=True,
    )
    print_points(result_6.branches[0].points, eps_ri_period_columns)

    fig, (rotation_axes, locus_axes) = plt.subplots(1, 2, figsize=(11, 5))

    rotation_branches = (
        list(result_1.branches) + list(result_2.branches)
        + list(result_3.branches) + list(result_4.branches)
    )
    diagrams.bifurcation_diagram(
        rotation_branches, x=0, y="solution_measure", ax=rotation_axes,
        coloring="stability", color_list=[STABLE_COLOR, UNSTABLE_COLOR],
    )
    rotation_axes.set_xlabel("RI")
    rotation_axes.set_ylabel("L2-norm (solution measure)")
    rotation_axes.set_title("Runs 1-4: in-phase rotation and its branch-switched families")

    locus_branches = list(result_5.branches) + list(result_6.branches)
    diagrams.bifurcation_diagram(
        locus_branches, x=0, y=1, ax=locus_axes, coloring=None, color_list=["#0072B2"],
    )
    locus_axes.set_xlabel("EPS")
    locus_axes.set_ylabel("RI")
    locus_axes.set_title("Runs 5-6: the period-doubling point's own locus")

    fig.suptitle("pen: coupled pendula, period-doubling locus")
    fig.tight_layout()
    plt.show()


if __name__ == "__main__":
    main()
