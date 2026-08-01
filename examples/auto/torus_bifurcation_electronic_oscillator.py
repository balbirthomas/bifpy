"""Continuing the equilibria of a three-transistor electronic
oscillator to a Hopf bifurcation, branch-switching onto its own
bifurcating periodic orbits and then again onto a secondary periodic-
orbit family, finding a torus bifurcation along the way, and finally
continuing that torus bifurcation directly as its own locus (in two,
then three, free parameters) - with bifpy's Auto Python API
(bifpy.auto).

This is a direct port of Auto-07p's own "tor" demo (see
examples/auto/README.md for the full demo correspondence table) - same
model, parameter names/order, and continuation settings as the real
demo's own tor.f90/c.tor, following the real demo's own tor.auto six-
run structure, including its own analytic Jacobian (JAC=1, make_jac
below). Auto-07p's own INITPS (auto/src/periodic.f90) reorders the
underlying ICP array for a torus-extended system regardless of what a
caller's own icu declares (inserting Auto-07p's own reserved PAR(12),
the torus's own second monitored angle, in the middle of it) - this
does not affect make_jac here, or any analytic-derivative callback
throughout this directory: bifpy's own trampoline always scatters a
callback's own return value by real parameter index, using the
caller's own icu directly, regardless of how Auto-07p's own internal
ICP array gets reordered or extended around it (see
limit_cycle_branch_point_locus_continuation.py's own docstring for the
one place this distinction actually matters - a callback that
mishandles it, not bifpy itself).

The model (Freire, Rodriguez-Luis, Gamero and Ponce, "A case study for
homoclinic chaos in an autonomous electronic circuit", Physica D, 1993)
is:

    x' = (-(be+rn)*x + be*y - a3*x^3 + b3*(y-x)^3) / r
    y' = be*x - (be+ga)*y - z - b3*(y-x)^3
    z' = y

rn (PAR(1)) is the free parameter continued below; be, ga, r, a3, b3
stay fixed. Continuing in rn from the origin (an equilibrium for every
rn) crosses a Hopf bifurcation, then - after branch-switching onto its
own bifurcating periodic-orbit family and again onto a secondary one
bifurcating from a branch point there - a torus bifurcation (a
periodic orbit's own multiplier pair crossing the unit circle as a
complex-conjugate pair, the same phenomenon
henon_map_bifurcation_continuation.py's own docstring already
describes for a map's fixed point, here for a periodic orbit instead).
Continuing that torus bifurcation directly as a locus (Auto-07p's own
ISW=2, the same ISW_SPECIAL_POINT_LOCUS mechanism already used
throughout this directory for a fold/Hopf/branch-point locus) - first
in two parameters (rn and be, with the period always free alongside
them), then in three (rn, be and ga) - uses the same two-stage restart
idiom bautin_fold_of_orbits_continuation.py's own docstring already
establishes (a short "generating starting data" restart, then the real
locus continuation from that seed) - unlike
branch_point_locus_continuation.py's (apbp) own BP-locus mechanism,
torus-locus continuation has no separate "generic" ISW=3 variant:
Auto-07p's own INITPS builds the identical extended system either way,
regardless of how many real model parameters end up free within it.

Every value below matches the real installed Auto-07p (the auto-07p
Debian package) running tor.auto unmodified - except Run 6's own final
point, whose period only reaches about 2900-3000 here rather than the
real demo's own 3039.52 before its corrector stops converging further.
Run 6 continues rn, be and ga together towards a genuine period-growth
singularity (the same kind of numerically delicate slowing-down
lorenz_period_doubling_cascade.py's own docstring already describes
for a different model); this specific three-parameter extended system
is acutely sensitive to unavoidable last-digit floating-point
differences there, independent of and well beyond the precision of
this module's own starting_point.

This is not a bifpy bug: c.tor's own AUTO-constants (EPSL/EPSU/EPSS,
ITMX/ITNW/NWTN, NTST/NCOL, DS/DSMIN/DSMAX) match settings_1 through
settings_6 above exactly. At the point each side's own corrector gives
up, rn/be/ga themselves already agree to about seven significant
digits - only the reported period differs by a large-looking margin,
because period grows logarithmically as rn/be/ga approach the
underlying homoclinic-like limit: d(period)/d(rn) itself grows without
bound approaching that limit, so the same ~1e-7 agreement in rn/be/ga
that holds throughout every earlier point in this directory is enough,
here alone, to produce a large difference in period specifically,
without either corrector's own converged state actually disagreeing.

Ends by plotting three panels with bifpy.diagrams.bifurcation_diagram,
matching the real demo's own three separately-saved files (r1+r2+r3 to
'1'; r5 to 'tor'; r6 to 'tor3'): the left panel shows Runs 1-3 together
(rn against the solution measure, colored by stability), the middle
panel shows Run 5's own 2-parameter torus-bifurcation locus (rn against
be), and the right panel shows Run 6's own 3-parameter locus (rn
against ga, the new third free parameter, rather than repeating rn
against be already shown in the middle panel). tor ships no plaut04.rc
of its own. The locus panels use coloring=None in one fixed color
rather than "stability": a torus-bifurcation locus like this is not
usefully "stable"/"unstable" the way an ordinary branch is, even though
settings["ips"] stays IPS_PERIODIC_ORBIT (stability-aware in general)
throughout every run, including these two.

Run this example with:

    source .venv/bin/activate
    python examples/auto/torus_bifurcation_electronic_oscillator.py
"""

import matplotlib.pyplot as plt
import numpy

from bifpy import auto, diagrams

# PLAUT04's own default stable/unstable colors (see chemical_reaction_chain_hopf_continuation.py's own docstring)
STABLE_COLOR = "#012169"
UNSTABLE_COLOR = "#C8102E"

THL = {auto.PERIOD_INDEX: 0.0}  # see predator_prey_chain_hopf_continuation.py's own "A note on THL" for why this matters once the period is a free parameter


def electronic_oscillator(state, parameters):
    """The oscillator's right-hand side, evaluated at the given state
    (containing x, y, z) and parameters (containing rn, be, ga, r, a3,
    b3, in that order - matching Auto-07p's own tor demo).
    """
    x, y, z = state[0], state[1], state[2]
    rn, be, ga, r, a3, b3 = parameters[0], parameters[1], parameters[2], parameters[3], parameters[4], parameters[5]
    return [
        (-(be + rn) * x + be * y - a3 * x ** 3 + b3 * (y - x) ** 3) / r,
        be * x - (be + ga) * y - z - b3 * (y - x) ** 3,
        y,
    ]


def make_jac(icu):
    """Builds the func/jac pair's own analytic-derivative half for the
    given icu, matching tor.f90's own DFDU/DFDP exactly. One column
    per icu entry, always, in the same order as icu itself - including
    an explicit all-zero column for auto.PERIOD_INDEX, which this
    model's own equations do not depend on (see this module's own
    docstring, and branch_point_locus_continuation.py's/
    limit_cycle_branch_point_locus_continuation.py's own make_jac for
    the same convention).
    """
    def jac(state, parameters):
        x, y = state[0], state[1]
        rn, be, ga, r, a3, b3 = parameters[0], parameters[1], parameters[2], parameters[3], parameters[4], parameters[5]
        f1 = (-(be + rn) * x + be * y - a3 * x ** 3 + b3 * (y - x) ** 3) / r
        d_equations_d_state = [
            [(-(be + rn) - 3 * a3 * x ** 2 - 3 * b3 * (y - x) ** 2) / r, (be + 3 * b3 * (y - x) ** 2) / r, 0.0],
            [be + 3 * b3 * (y - x) ** 2, -(be + ga) - 3 * b3 * (y - x) ** 2, -1.0],
            [0.0, 1.0, 0.0],
        ]
        column_by_index = {
            1: (-x / r, 0.0, 0.0),
            2: ((-x + y) / r, x - y, 0.0),
            3: (0.0, -y, 0.0),
            4: (-f1 / r, 0.0, 0.0),
            5: (x ** 3 / r, 0.0, 0.0),
            6: ((y - x) ** 3 / r, -(y - x) ** 3, 0.0),
        }
        zero = (0.0, 0.0, 0.0)
        d_equations_d_icu = [
            [column_by_index.get(index, zero)[row] for index in icu]
            for row in range(3)
        ]
        return d_equations_d_state, d_equations_d_icu
    return jac


def starting_point(state, parameters, normalized_time):
    """Sets bifpy's starting point: the origin (x=y=z=0) at
    rn=-0.9, be=0.5, ga=-0.6, r=0.6, a3=0.328578, b3=0.933578 - exactly
    Auto-07p's own tor demo's own STPNT. Every one of these except be
    (0.5, exact in single precision already) is stored as its own
    nearest single-precision value widened back to double, matching
    tor.f90's own real STPNT exactly: its own literals have no D0
    suffix, so gfortran evaluates them as default REAL (32-bit) before
    ever assigning into the DOUBLE PRECISION PAR array - r, a3 and b3
    are never themselves continued in any of this demo's six runs, so
    their own few-significant-digit difference from their "true"
    double-precision values persists throughout (rn and ga do
    eventually become free, so only their own starting values here are
    affected). normalized_time is not meaningful for an equilibrium -
    this example does not use it.
    """
    parameters[0] = float(numpy.float32(-0.9))
    parameters[1] = 0.5
    parameters[2] = float(numpy.float32(-0.6))
    parameters[3] = float(numpy.float32(0.6))
    parameters[4] = float(numpy.float32(0.328578))
    parameters[5] = float(numpy.float32(0.933578))
    state[0] = 0.0
    state[1] = 0.0
    state[2] = 0.0


def print_points(points, columns):
    for point in points:
        if point.point_type.name == "REGULAR":
            continue
        max_x, max_y, max_z = point.state
        parameter_values = "  ".join(f"{name}={point.parameters[index]:10.6f}" for name, index in columns)
        print(f"  {point.point_type.name:<18}  label={point.label:<3}  {parameter_values}  "
              f"max(x,y,z) = ({max_x:.6f}, {max_y:.6f}, {max_z:.6f})")


def main():
    base = dict(
        npar=6,                    # the model has six parameters: rn, be, ga, r, a3, b3
        ncol=4, iad=3,             # 4 collocation points per mesh interval, re-adapted every 3 steps
        iads=1,                    # let Auto-07p adapt its step size automatically
        itmx=8, nwtn=3,            # Auto-07p's own Newton-iteration tuning constants
        jac=1,                     # use the analytic Jacobian above (make_jac) - matches the real demo's own JAC=1
        rl0=-1e300, rl1=1e300,     # no bound beyond uzstop below
        a0=-1e300, a1=1e300,       # no bound on the solution measure
        epsl=1e-7, epsu=1e-7, epss=1e-5,  # convergence tolerances
        iid=2,                     # write regular diagnostic output to fort.9
        iplt=0,                    # report the L2-norm as the solution measure (Auto-07p's own default)
    )
    rn_column = [("rn", 0)]

    print("Run 1: continuing the equilibrium in rn...")
    settings_1 = dict(base, ips=auto.IPS_EQUILIBRIUM, ndim=3, ntst=25,
                       ilp=1, isp=2, isw=1, mxbf=10, itnw=5, nmx=125,
                       ds=0.001, dsmin=0.00001, dsmax=0.01)
    result_1 = auto.run(
        electronic_oscillator, starting_point, settings_1, icu=[1],
        jac=make_jac([1]), uzstop={1: [-0.9, -0.4]}, thl=THL,
    )
    all_points_1 = [p for branch in result_1.branches for p in branch.points]
    print_points(all_points_1, rn_column)
    hopf = next(p for p in all_points_1 if p.point_type == auto.PointType.HOPF_BIFURCATION)
    print(f"  -> Hopf bifurcation at rn = {hopf.parameters[0]:.6f}\n")

    print("Run 2: branch-switching onto the periodic orbits bifurcating from that Hopf point...")
    settings_2 = dict(settings_1, ips=auto.IPS_PERIODIC_ORBIT, ndim=3)
    result_2 = auto.restart(
        electronic_oscillator, settings_2, icu=[1, auto.PERIOD_INDEX],
        jac=make_jac([1, auto.PERIOD_INDEX]),
        restart_point=hopf, isw=auto.ISW_HOPF_TO_PERIODIC_ORBIT, thl=THL,
    )
    print_points(result_2.branches[0].points, rn_column)
    branch_point = next(p for p in result_2.branches[0].points if p.point_type == auto.PointType.BRANCH_POINT)
    print()

    print("Run 3: branch-switching (ISW=-1) onto a secondary periodic-orbit family...")
    settings_3 = dict(settings_2, nmx=90)
    result_3 = auto.restart(
        electronic_oscillator, settings_3, icu=[1, auto.PERIOD_INDEX],
        jac=make_jac([1, auto.PERIOD_INDEX]),
        restart_point=branch_point, isw=-1, thl=THL,
    )
    print_points(result_3.branches[0].points, rn_column)
    torus = next(p for p in result_3.branches[0].points if p.point_type == auto.PointType.TORUS)
    print(f"  -> torus bifurcation at rn = {torus.parameters[0]:.6f}\n")

    print("Run 4: starting the torus bifurcation's own locus (ISW=2, rn and be free)...")
    settings_4 = dict(settings_2, ilp=0, isp=0, nmx=100, ds=0.05, dsmax=0.1)
    starting_data = auto.restart(
        electronic_oscillator, settings_4, icu=[1, 2, auto.PERIOD_INDEX],
        jac=make_jac([1, 2, auto.PERIOD_INDEX]),
        restart_point=torus, isw=auto.ISW_SPECIAL_POINT_LOCUS, thl=THL,
    )
    rn_be_columns = [("rn", 0), ("be", 1)]
    print_points(starting_data.branches[0].points, rn_be_columns)
    seed = starting_data.branches[0].points[-1]

    print("\nRun 5: continuing that same locus further...")
    settings_5 = dict(settings_4, itnw=7)
    locus_2param = auto.restart(
        electronic_oscillator, settings_5, icu=[1, 2, auto.PERIOD_INDEX],
        jac=make_jac([1, 2, auto.PERIOD_INDEX]),
        restart_point=seed, isw=auto.ISW_SPECIAL_POINT_LOCUS, thl=THL,
    )
    print_points(locus_2param.branches[0].points, rn_be_columns)

    print("\nRun 6: continuing the same locus again, now with a third parameter (ga) also free...")
    settings_6 = dict(settings_5)
    locus_3param = auto.restart(
        electronic_oscillator, settings_6, icu=[1, 2, 3, auto.PERIOD_INDEX],
        jac=make_jac([1, 2, 3, auto.PERIOD_INDEX]),
        restart_point=seed, isw=auto.ISW_SPECIAL_POINT_LOCUS,
        uzstop={auto.PERIOD_INDEX: 3000.0}, thl=THL,
    )
    rn_be_ga_columns = [("rn", 0), ("be", 1), ("ga", 2)]
    print_points(locus_3param.branches[0].points, rn_be_ga_columns)

    fig, (equilibrium_axes, locus_2param_axes, locus_3param_axes) = plt.subplots(1, 3, figsize=(18, 7))
    branches = list(result_1.branches) + list(result_2.branches) + list(result_3.branches)
    diagrams.bifurcation_diagram(
        branches, x=0, y="solution_measure", ax=equilibrium_axes,
        coloring="stability", color_list=[STABLE_COLOR, UNSTABLE_COLOR],
    )
    equilibrium_axes.set_xlabel("rn")
    equilibrium_axes.set_title("Runs 1-3: equilibrium and its own periodic-orbit families")

    diagrams.bifurcation_diagram(locus_2param, x=0, y=1, ax=locus_2param_axes, coloring=None, color_list=["#0072B2"])
    locus_2param_axes.set_xlabel("rn")
    locus_2param_axes.set_ylabel("be")
    locus_2param_axes.set_title("Run 5: torus locus (rn, be free)")

    diagrams.bifurcation_diagram(locus_3param, x=0, y=2, ax=locus_3param_axes, coloring=None, color_list=["#D55E00"])
    locus_3param_axes.set_xlabel("rn")
    locus_3param_axes.set_ylabel("ga")
    locus_3param_axes.set_title("Run 6: torus locus (rn, be, ga free)")

    fig.suptitle("tor: torus bifurcation, three-transistor electronic oscillator")
    plt.show()


if __name__ == "__main__":
    main()
