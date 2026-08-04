"""Continuing the equilibria of a two-facilitator metabolic model to a
Hopf bifurcation, branch-switching onto its own bifurcating periodic
orbits, continuing a branch-point locus of those orbits in two
directions (one of them far enough to show unbounded period growth),
restarting that locus with different step settings, tracing an isola
of periodic orbits at fixed period, and finally continuing a second
branch-point locus discovered along that isola - with bifpy's Auto
Python API (bifpy.auto).

This is a direct port of Auto-07p's own "tfc" demo (see
examples/auto/README.md for the full demo correspondence table) - same
model, parameters, settings, and JAC=1 analytic Jacobian (make_jac
below, transcribed from tfc.f90's own DFDU/DFDP, matching
finite-difference derivatives of the same equations) as the real
demo's own six-run script.

tfc.f90 itself never names the model or its two facilitators; the
right-hand side (with x = exp(u1), y = exp(u2), both log-transformed
to stay positive automatically - the same technique
saddle_node_homoclinic_continuation.py's own q1/q2 do not need, since
that model's own state is already sign-unconstrained) is:

    u1' = (1 + b1*x - x - b1*x^2 - a1*y) / (1 + b1*x)
    u2' = (a1*x + a1*x*b2*y - d1 - d1*b2*y - d1*b1*x - d1*b1*x*b2*y
           - a2*u3 - a2*u3*b1*x) / ((1 + b1*x)*(1 + b2*y))
    u3' = u3*(a2*y - d2 - d2*b2*y) / (1 + b2*y)

Run 1 continues the equilibrium in d1 (PAR(3)) from the real demo's
own starting point, crossing a Hopf bifurcation. Run 2 branch-switches
onto the bifurcating periodic-orbit family, widening icu to also
monitor PAR(7)/PAR(8) - two auxiliary quantities pvls below computes
via extras.getp('MIN', ic) (the whole orbit's own minimum of u1/u2,
exponentiated back out of log-space - the same extras.getp mechanism
food_chain_periodic_orbit_pvls_bound.py's own docstring introduces),
labeling a point at d1 = 0.75. Run 3 restarts from there, continuing
in d2 (PAR(6)) instead, holding d1 fixed - findings a branch point.

Run 4 continues that branch point's own locus (Auto-07p's own
ISW=2/BPCONT mechanism, the same one branch_point_locus_continuation.py's
own docstring explains at length) in d1 and d2 together, in both
directions from a shared "generating starting data" seed - one
direction quickly reaches a fold, the other genuinely diverges (the
period growing past 5000, unboundedly, in the real demo's own NMX=300
steps) - then restarts the forward direction again with different step
settings, from the real demo's own NPR-triggered point (see
bifpy.auto.run's own npr= setting) rather than any special/labeled one,
to demonstrate restarting from an arbitrary already-computed point
converges back onto the exact same locus.

Run 5 restarts from run 3's own labeled point, continuing in d1 and a1
(PAR(1)) together with *neither* PERIOD_INDEX included in icu - so the
period stays fixed throughout (see bifpy.auto.run's own docstring for
this - it is not left to Auto-07p's own default, it is exactly what
omitting PERIOD_INDEX from icu does), tracing an isola of periodic
orbits all sharing that one period, crossing two more branch points
along the way. Run 6 continues the second of those as its own locus
(d1, a1 and d2 together, PERIOD_INDEX still excluded - the real demo's
own fort.7 output for this run confirms directly that no PERIOD column
ever appears, the same fixed-period convention as Run 5), again in
both directions from a shared seed, then restarts from an
NPR-triggered point of the forward direction, the same demonstration
Run 4's own restart makes.

Every value below matches the real installed Auto-07p (the auto-07p
Debian package) running tfc.auto unmodified, digit-for-digit
throughout - including right at one exceptionally degenerate point in
Run 4: the fold Run 4's own locus reaches sits at exactly the same
state (MAX U(1)=-1.09861, MAX U(2)=-1.32176) as Run 1's own Hopf
bifurcation, a genuine coincidence in this model, not a bifpy artifact.
Both this run and the real demo's own STOP=['LP1','BP1'] run classify
this point as a FOLD, and restarting past it (Run 4's own second
restart) reaches an abnormal termination immediately past that same
fold, matching the real demo's own run stopping at exactly the same
point rather than continuing on to a different one.

tfc ships no plaut04.rc of its own and its own tfc.auto never calls
plot() either, so there is no official PLAUT04 view to match here -
ends instead by plotting five bifpy.diagrams.bifurcation_diagram
panels: d1 against the solution measure for runs 1+2 together
(stability-colored, the equilibrium and its own periodic-orbit
family); d2 against the solution measure for run 3 (stability-colored,
continuing that family further); run 4's own branch-point locus (fw +
bw + the NPR restart, together) directly in the (d2, d1) plane it
lives in (one fixed color, the same two-parameter-locus idiom
limit_cycle_branch_point_locus_continuation.py's own p1-p2 panel
already establishes); run 5's own isola directly in the (d1, a1) plane
it lives in (stability-colored, still meaningful here since these are
still periodic orbits with real Floquet multipliers even though the
period itself is held fixed); and run 6's own second branch-point
locus (fw + bw + the restart, together), also in the (d1, a1) plane,
one fixed color, showing where it threads across the isola's own
plane.

Run this example with:

    source .venv/bin/activate
    python examples/auto/two_facilitator_metabolism_continuation.py
"""

import math

import matplotlib.pyplot as plt
import numpy

from bifpy import auto, diagrams, results

STABLE_COLOR = "#012169"
UNSTABLE_COLOR = "#C8102E"


def metabolism(state, parameters):
    """The model's own right-hand side, evaluated at the given state
    (containing u1, u2, u3) and parameters (containing a1, b1, d1, a2,
    b2, d2, in that order - matching Auto-07p's own tfc demo). x =
    exp(u1) and y = exp(u2) are the model's own true, sign-constrained
    quantities - see this module's own docstring.
    """
    u1, u2, u3 = state[0], state[1], state[2]
    a1, b1, d1, a2, b2, d2 = parameters[0], parameters[1], parameters[2], parameters[3], parameters[4], parameters[5]
    x = math.exp(u1)
    y = math.exp(u2)
    f1 = (1.0 + b1 * x - x - b1 * x ** 2 - a1 * y) / (1.0 + b1 * x)
    f2 = (
        a1 * x + a1 * x * b2 * y - d1 - d1 * b2 * y - d1 * b1 * x - d1 * b1 * x * b2 * y - a2 * u3 - a2 * u3 * b1 * x
    ) / ((1.0 + b1 * x) * (1.0 + b2 * y))
    f3 = u3 * (a2 * y - d2 - d2 * b2 * y) / (1.0 + b2 * y)
    return [f1, f2, f3]


def make_jac(icu):
    """Builds the metabolism/jac pair's own analytic-derivative half
    for the given icu, matching tfc.f90's own DFDU/DFDP exactly -
    matches the real demo's own JAC=1. icu entries 7/8 (PAR(7)/PAR(8),
    pvls's own computed outputs below) and auto.PERIOD_INDEX get an
    all-zero column - the model's own equations do not depend on any
    of the three, the same convention every other example's own
    make_jac already uses for an icu entry outside what the real
    demo's own DFDP supplies.
    """
    def jac(state, parameters):
        u1, u2, u3 = state[0], state[1], state[2]
        a1, b1, d1, a2, b2, d2 = (
            parameters[0], parameters[1], parameters[2], parameters[3], parameters[4], parameters[5],
        )
        x = math.exp(u1)
        y = math.exp(u2)
        one_b1x = 1.0 + b1 * x
        one_b2y = 1.0 + b2 * y
        d_equations_d_state = [
            [x * (-1.0 - 2.0 * b1 * x - b1 ** 2 * x ** 2 + b1 * a1 * y) / one_b1x ** 2, -a1 * y / one_b1x, 0.0],
            [a1 * x / one_b1x ** 2, b2 * a2 * u3 * y / one_b2y ** 2, -a2 / one_b2y],
            [0.0, a2 * u3 * y / one_b2y ** 2, (a2 * y - d2 - d2 * b2 * y) / one_b2y],
        ]
        column_by_index = {
            1: (-y / one_b1x, x / one_b1x, 0.0),
            2: (a1 * x * y / one_b1x ** 2, -a1 * x ** 2 / one_b1x ** 2, 0.0),
            3: (0.0, -1.0, 0.0),
            4: (0.0, -u3 / one_b2y, u3 * y / one_b2y),
            5: (0.0, a2 * u3 * y / one_b2y ** 2, -u3 * y ** 2 * a2 / one_b2y ** 2),
            6: (0.0, 0.0, -u3),
        }
        zero = (0.0, 0.0, 0.0)
        d_equations_d_icu = [
            [column_by_index.get(index, zero)[row] for index in icu]
            for row in range(3)
        ]
        return d_equations_d_state, d_equations_d_icu
    return jac


def starting_point(state, parameters, normalized_time):
    """Sets the model's own parameter values (a1=5, b1=3, d1=1.10830,
    a2=0.1, b2=2, d2=0.01) and starting equilibrium (u1=ln(0.66163),
    u2=ln(0.20199), u3=0) - exactly Auto-07p's own tfc demo's own
    STPNT. d1, a2 and d2 are each stored as their own nearest single-
    precision value widened back to double, matching tfc.f90's own
    real STPNT exactly: its own literals for these ("1.10830E+00",
    "0.1", "0.01") have no D0 suffix, so gfortran evaluates each as
    default REAL (32-bit) before ever assigning into the DOUBLE
    PRECISION PAR array - a2 is never itself continued in any of this
    demo's six runs, so its own few-significant-digit difference from
    0.1's own "true" double-precision value persists throughout (d1
    and d2 do each eventually become free, so only their own starting
    values here are affected). The starting equilibrium itself needs
    no such correction: LOG(0.66163D0)/LOG(0.20199D0) in the real
    STPNT are each already double precision, D0 suffix included.
    """
    parameters[0] = 5.0
    parameters[1] = 3.0
    parameters[2] = float(numpy.float32(1.10830))
    parameters[3] = float(numpy.float32(0.1))
    parameters[4] = 2.0
    parameters[5] = float(numpy.float32(0.01))
    state[0] = math.log(0.66163)
    state[1] = math.log(0.20199)
    state[2] = 0.0


def pvls(state, parameters, extras):
    """Sets parameters[6]/parameters[7] (PAR(7)/PAR(8)) to the whole
    orbit's own minimum of u1/u2, exponentiated back out of log-space
    - exactly Auto-07p's own tfc demo's own PVLS
    ("PAR(7)=EXP(GETP('MIN',1,U))", "PAR(8)=EXP(GETP('MIN',2,U))").
    """
    parameters[6] = math.exp(extras.getp("MIN", 1))
    parameters[7] = math.exp(extras.getp("MIN", 2))


def print_points(points, columns):
    for point in points:
        if point.point_type.name == "REGULAR":
            continue
        parameter_values = "  ".join(f"{name}={point.parameters[index]:12.6f}" for name, index in columns)
        print(f"  {point.point_type.name:<18}  label={point.label:<3}  {parameter_values}")


def main():
    # thl matters for runs 1-4 (the period is a free parameter there -
    # see predator_prey_chain_hopf_continuation.py's own "A note on
    # THL"), not runs 5-6 (which hold it fixed instead - see this
    # module's own docstring). Every settings_N dict below is built
    # from the *previous* run's own settings_(N-1), matching Auto-07p's
    # own real inheritance semantics exactly (each run in tfc.auto only
    # ever gives the settings that specific run changes, inheriting
    # everything else from whatever the restart point's own run last
    # used) - deliberately not rebuilt from a common "base" partway
    # through, since real Auto-07p's own ILP=1 (set once, in c.tfc
    # itself) is never touched again by any of the six runs below and
    # must therefore still be in effect throughout every one of them.
    thl = {auto.PERIOD_INDEX: 0.0}

    print("Run 1: continuing the equilibrium in d1...")
    settings_1 = dict(
        ips=auto.IPS_EQUILIBRIUM,
        ndim=3,                    # three state variables: u1, u2, u3
        npar=8,                    # the model has six parameters plus pvls's own two computed outputs, PAR(7)/PAR(8)
        nbc=0, nint=0,
        ilp=1,                     # detect folds along the equilibrium branch
        ntst=50, ncol=4, iad=3,    # mesh: 50 intervals, 4 collocation points each, re-adapted every 3 steps
        isp=2,                     # detect every kind of special point Auto-07p knows about
        npr=10,                    # save the current solution every 10 steps too, in addition to special/labeled points - matches the real demo's own NPR=10
        mxbf=0,                    # no automatic branch tracing - matches the real demo's own MXBF=0
        iid=2,                     # write regular diagnostic output to fort.9
        iads=1,                    # let Auto-07p adapt its step size automatically
        itmx=8, itnw=7, nwtn=5,    # Auto-07p's own Newton-iteration tuning constants
        jac=1,                     # use the analytic Jacobian above (make_jac) - matches the real demo's own JAC=1
        epsl=1e-8, epsu=1e-8, epss=1e-6,  # convergence tolerances
        ds=-0.01, dsmin=1e-10, dsmax=0.1,  # initial step size, and allowed range for the (adapted) step size
        rl0=-1e300, rl1=1e300,     # no bound beyond uzstop/uzr below
        a0=-1e300, a1=1e300,       # no bound on the solution measure
        iplt=0,                    # report the L2-norm as the solution measure (Auto-07p's own default)
        nmx=50,
    )
    result_1 = auto.run(
        metabolism, starting_point, settings_1, icu=[3], jac=make_jac([3]),
    )
    hopf = next(p for p in result_1.branches[0].points if p.point_type == results.PointType.HOPF_BIFURCATION)
    print(f"  -> Hopf bifurcation at d1 = {hopf.parameters[0]:.6f}\n")

    print("Run 2: branch-switching onto the periodic orbits bifurcating from that Hopf point...")
    icu_2 = [3, auto.PERIOD_INDEX, 7, 8]
    settings_2 = dict(settings_1, ips=auto.IPS_PERIODIC_ORBIT, iplt=1, itmx=12, epsl=1e-9, epsu=1e-9, epss=1e-7)
    result_2 = auto.restart(
        metabolism, settings_2, icu=icu_2, jac=make_jac(icu_2),
        restart_point=hopf, isw=auto.ISW_HOPF_TO_PERIODIC_ORBIT,
        uzr={3: 0.75}, thl=thl, pvls=pvls,
    )
    uz1_2 = next(p for p in result_2.branches[0].points if p.point_type == results.PointType.USER_SPECIFIED_VALUE)
    print(f"  -> UZ1 at d1 = {uz1_2.parameters[0]:.6f}, period = {uz1_2.parameters[1]:.6f}\n")

    print("Run 3: continuing in d2 instead (d1 held fixed)...")
    icu_3 = [6, auto.PERIOD_INDEX, 7, 8]
    settings_3 = dict(settings_2, ds=0.001, dsmax=0.01)
    result_3 = auto.restart(
        metabolism, settings_3, icu=icu_3, jac=make_jac(icu_3),
        restart_point=uz1_2, isw=1, uzr={6: 0.013}, thl=thl, pvls=pvls,
    )
    uz1_3 = next(p for p in result_3.branches[0].points if p.point_type == results.PointType.USER_SPECIFIED_VALUE)
    branch_point_3 = next(p for p in result_3.branches[0].points if p.point_type == results.PointType.BRANCH_POINT)
    print(f"  -> branch point at d2 = {branch_point_3.parameters[0]:.6f}\n")

    print("Run 4: continuing that branch point's own locus in d1 and d2...")
    icu_4 = [6, 3, auto.PERIOD_INDEX, 7, 8]
    settings_4 = dict(settings_3, ds=0.01, dsmax=0.1, uzr={})
    seed_4 = auto.restart(
        metabolism, settings_4, icu=icu_4, jac=make_jac(icu_4),
        restart_point=branch_point_3, isw=auto.ISW_SPECIAL_POINT_LOCUS, thl=thl, pvls=pvls,
    ).branches[0].points[-1]

    fw_4 = auto.restart(
        metabolism, settings_4, icu=icu_4, jac=make_jac(icu_4),
        restart_point=seed_4, isw=auto.ISW_SPECIAL_POINT_LOCUS,
        stop=["LP1", "BP1"], thl=thl, pvls=pvls,
    )
    d1_d2_columns = [("d2", 0), ("d1", 1)]
    print("  Forward direction (reaches a fold quickly):")
    print_points(fw_4.branches[0].points, d1_d2_columns)

    settings_4bw = dict(settings_4, ds=-0.01, nmx=300, npr=50, ntst=70, dsmax=10.0)
    bw_4 = auto.restart(
        metabolism, settings_4bw, icu=icu_4, jac=make_jac(icu_4),
        restart_point=seed_4, isw=auto.ISW_SPECIAL_POINT_LOCUS,
        stop=["LP1"], thl=thl, pvls=pvls,
    )
    print("  Backward direction (period grows without bound):")
    last_bw_4 = bw_4.branches[0].points[-1]
    print(f"    {len(bw_4.branches[0].points)} points; last one: d2={last_bw_4.parameters[0]:.6g}, "
          f"d1={last_bw_4.parameters[1]:.6f}, period={last_bw_4.parameters[2]:.4f}\n")

    print("Run 4 (restart): continuing the forward direction further, from its own first NPR-triggered point...")
    first_npr_4 = next(p for p in fw_4.branches[0].points if p.point_type == results.PointType.USER_SPECIFIED_OUTPUT)
    settings_4rs = dict(settings_4, nmx=50, npr=10, dsmax=0.1)
    rs_4 = auto.restart(
        metabolism, settings_4rs, icu=icu_4, jac=make_jac(icu_4),
        restart_point=first_npr_4, isw=auto.ISW_SPECIAL_POINT_LOCUS, thl=thl, pvls=pvls,
    )
    print_points(rs_4.branches[0].points, d1_d2_columns)
    print()

    print("Run 5: continuing an isola of periodic orbits at fixed period, in d1 and a1...")
    icu_5 = [3, 1]
    settings_5 = dict(settings_3, ilp=0, nmx=100, npr=20, ds=-0.01, dsmax=0.1)
    result_5 = auto.restart(
        metabolism, settings_5, icu=icu_5, jac=make_jac(icu_5),
        restart_point=uz1_3, isw=1, thl={}, pvls=pvls,
    )
    d1_a1_columns = [("d1", 0), ("a1", 1)]
    print_points(result_5.branches[0].points, d1_a1_columns)
    branch_points_5 = [p for p in result_5.branches[0].points if p.point_type == results.PointType.BRANCH_POINT]
    print(f"  -> two branch points found, at d1={branch_points_5[0].parameters[0]:.6f} "
          f"and d1={branch_points_5[1].parameters[0]:.6f}\n")

    print("Run 6: continuing the second branch point's own locus, in d1, a1 and d2 (period still fixed)...")
    icu_6 = [3, 1, 6]
    settings_6 = dict(settings_5, ds=0.01, dsmax=0.1, nmx=50, npr=10)
    seed_6 = auto.restart(
        metabolism, settings_6, icu=icu_6, jac=make_jac(icu_6),
        restart_point=branch_points_5[1], isw=auto.ISW_SPECIAL_POINT_LOCUS, pvls=pvls,
    ).branches[0].points[-1]

    fw_6 = auto.restart(
        metabolism, settings_6, icu=icu_6, jac=make_jac(icu_6),
        restart_point=seed_6, isw=auto.ISW_SPECIAL_POINT_LOCUS, pvls=pvls,
    )
    d1_a1_d2_columns = [("d1", 0), ("a1", 1), ("d2", 2)]
    print("  Forward direction:")
    print_points(fw_6.branches[0].points, d1_a1_d2_columns)

    settings_6bw = dict(settings_6, ds=-0.01)
    bw_6 = auto.restart(
        metabolism, settings_6bw, icu=icu_6, jac=make_jac(icu_6),
        restart_point=seed_6, isw=auto.ISW_SPECIAL_POINT_LOCUS,
        stop=["LP1", "BP1"], pvls=pvls,
    )
    print("  Backward direction:")
    print_points(bw_6.branches[0].points, d1_a1_d2_columns)

    print("Run 6 (restart): continuing further, from the forward direction's own second labeled point...")
    npr_points_6 = [p for p in fw_6.branches[0].points if p.point_type == results.PointType.USER_SPECIFIED_OUTPUT]
    rs_6 = auto.restart(
        metabolism, settings_6, icu=icu_6, jac=make_jac(icu_6),
        restart_point=npr_points_6[1], isw=auto.ISW_SPECIAL_POINT_LOCUS, pvls=pvls,
    )
    print_points(rs_6.branches[0].points, d1_a1_d2_columns)

    fig, axes = plt.subplots(2, 3, figsize=(18, 10))
    (eq_axes, d2_axes, locus_4_axes), (iso_axes, locus_6_axes, unused_axes) = axes
    unused_axes.set_axis_off()

    diagrams.bifurcation_diagram(
        list(result_1.branches) + list(result_2.branches), x=0, y="solution_measure", ax=eq_axes,
        coloring="stability", color_list=[STABLE_COLOR, UNSTABLE_COLOR],
    )
    eq_axes.set_xlabel("d1")
    eq_axes.set_title("Runs 1+2: equilibrium and its periodic-orbit family")

    diagrams.bifurcation_diagram(
        result_3, x=0, y="solution_measure", ax=d2_axes,
        coloring="stability", color_list=[STABLE_COLOR, UNSTABLE_COLOR],
    )
    d2_axes.set_xlabel("d2")
    d2_axes.set_title("Run 3: continuing in d2")

    locus_4_branches = list(fw_4.branches) + list(bw_4.branches) + list(rs_4.branches)
    diagrams.bifurcation_diagram(
        locus_4_branches, x=0, y=1, ax=locus_4_axes, coloring=None, color_list=["#0072B2"],
    )
    locus_4_axes.set_xlabel("d2")
    locus_4_axes.set_ylabel("d1")
    locus_4_axes.set_title("Run 4: the branch point's own locus")

    diagrams.bifurcation_diagram(
        result_5, x=0, y=1, ax=iso_axes,
        coloring="stability", color_list=[STABLE_COLOR, UNSTABLE_COLOR],
    )
    iso_axes.set_xlabel("d1")
    iso_axes.set_ylabel("a1")
    iso_axes.set_title("Run 5: the isola of periodic orbits (fixed period)")

    locus_6_branches = list(fw_6.branches) + list(bw_6.branches) + list(rs_6.branches)
    diagrams.bifurcation_diagram(
        locus_6_branches, x=0, y=1, ax=locus_6_axes, coloring=None, color_list=["#D55E00"],
    )
    locus_6_axes.set_xlabel("d1")
    locus_6_axes.set_ylabel("a1")
    locus_6_axes.set_title("Run 6: the second branch point's own locus")

    fig.suptitle("tfc: two-facilitator metabolism, branch-point loci and an isola")
    fig.tight_layout()
    plt.show()


if __name__ == "__main__":
    main()
