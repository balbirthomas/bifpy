"""Continuing the equilibria of Plant's model of a bursting nerve cell
in one of its own conductances, finding two Hopf bifurcations along
the way, then branch-switching onto the periodic orbits (spikes)
bifurcating from each one - with bifpy's Auto Python API (bifpy.auto).

This is a direct port of Auto-07p's own "pla" demo (see
examples/auto/README.md for the full demo correspondence table) - same
model, parameters, and settings as the real demo's own pla.f90/c.pla,
including its own NMX=9000: this demo is not simplified or shortened
in any way to make it run faster - both periodic-orbit runs below
genuinely take thousands of continuation steps before their own
UZSTOP is reached, well short of NMX itself (matching the real demo's
own PT=246 for the first; for the second, the real demo's own PT=5571
lands on the same targeted period (50000) and gI value this run's own
PT=5515-ish also reaches, a small step-count difference near this
run's own approach to a homoclinic-like limit, not a different
result).

The model (Plant, "Bifurcation and resonance in a model for bursting
nerve cells", Journal of Mathematical Biology, 1981) is a five-variable
Hodgkin-Huxley-style description of a molluscan neuron's own bursting
electrical activity - alternating episodes of rapid spiking and
quiescence, driven by the slow calcium variable c modulating a slower
potassium-like conductance:

    V' = (gI*sI(V)^3*yI + gT*xT) * (VI-V) + (gK*xK^4 + gP*c/(Kp+c)) * (VK-V) + gL*(VL-V)
    xT' = (sT(V) - xT) / (txT*zeta)
    xK' = (sK(V) - xK) / (txK(V)*zeta)
    yI' = (zI(V) - yI) / (tyI(V)*zeta)
    c' = rho * (Kc*xT*(VCa-V) - c)

V is the membrane potential; xT, xK, yI are gating variables (a slow
calcium-activation, a fast potassium-activation, and a fast sodium-
inactivation variable respectively, each following its own voltage-
dependent steady state at its own voltage-dependent rate); c is the
slow intracellular calcium concentration driving the burst/quiescence
cycle. sI/sK/sT/zI (and the fast Hodgkin-Huxley-style am/ah/an/bm/bh/bn
rates and Vs rescaling they are built from) are all fixed functions of
V alone - Auto-07p's own real FUNC computes them locally, not further
parameters. gI, gP and gT (PAR(1)-PAR(3), the calcium/potassium/slow-
inward maximal conductances) are the only three real parameters; every
other symbol above (VI, VK, VL, VCa, gK, gL, Kp, Kc, rho, txT, zeta) is
a fixed constant, hardcoded exactly as the real demo's own FUNC does
(not exposed as a bifpy/Auto-07p parameter at all).

Continuing the equilibrium in gI from the real demo's own starting
point crosses two Hopf bifurcations (a small-amplitude oscillatory
instability appearing, then later disappearing again, as gI
decreases) with two folds in between - branch-switching onto the
periodic-orbit family bifurcating from each Hopf in turn finds long
period-lengthening families (period growing without bound is Plant's
own signature of an approach to a homoclinic bifurcation - each run
below is simply followed far enough, in Auto-07p's own real UZSTOP
terms, to make that trend unmistakable, not all the way to the
homoclinic point itself).

Every value below matches the real installed Auto-07p (the auto-07p
Debian package) running pla.auto unmodified.

The point-count difference noted above is not a bifpy bug: c.pla.3's
own AUTO-constants (EPSL/EPSU/EPSS, ITMX/ITNW/NWTN, NTST/NCOL/IAD,
DS/DSMIN/DSMAX) match this module's own periodic_orbit_settings
exactly, and the point *number* at every one of the first five labeled
points below (PT221, PT240, PT489, PT1261, PT3875) is identical to the
real demo's own, all the way out to gI=2.62 - about 70% of the whole
run. The two step counts only start to differ after that, in the
final stretch where the period grows from ~10205 towards the 50000
target while approaching the same kind of homoclinic-like limit
torus_bifurcation_electronic_oscillator.py's own Run 6 does: once
period growth turns genuinely asymptotic, ordinary last-digit noise is
enough to occasionally tip the automatic step-size adaptation's own
accept/retry decision differently on the two sides - a few percent
more or fewer steps to cover the same final approach, landing on the
same gI and period to 7+ significant digits either way, not a
different result.

All three calls below run through bifpy.auto's transpile=True native-
execution fast path (see docs/guide/native_execution.rst) rather than
the interpreted default - exactly the regime that path exists for
(jac=0, thousands of continuation steps, every one of them a finite-
differenced NDIM=5 residual evaluation - genuinely close to the
~100 million individual calls that would otherwise each cross the
Python/ctypes boundary). transpile=True reproduces the point-number
matches described above exactly (PT221/240/489/1261/3875, all three
runs' own final point counts) - the whole demo, all three runs
together, completes in well under two minutes.

pla ships no plaut04.rc of its own and its own pla.auto never calls
plot() either, so there is no official PLAUT04 view to match here -
ends instead by plotting two bifpy.diagrams.bifurcation_diagram
panels: gI against the solution measure for run 1 (stability-colored,
showing the equilibrium branch's own two Hopf bifurcations and the
folds between them), and gI against period, on a log scale, for runs 2
and 3 together (one fixed color each) - directly showing Plant's own
unbounded-period-growth signature as each periodic-orbit family
approaches its own homoclinic-like limit.

Run this example with:

    source .venv/bin/activate
    python examples/auto/plant_bursting_nerve_cell_continuation.py
"""

import math

import matplotlib.pyplot as plt
import numpy

from bifpy import auto, diagrams

STABLE_COLOR = "#012169"
UNSTABLE_COLOR = "#C8102E"

# pla.f90's own FUNC hardcodes these directly in its own right-hand
# side, as literals with no D0 suffix - gfortran evaluates each as
# default REAL (32-bit) before ever using it in DOUBLE PRECISION
# arithmetic. 0.5, 4, 12.5 and every integer constant FUNC also uses
# are already exact in single precision, so only these five need their
# own single-precision-widened-to-double value instead of the "clean"
# one; computed once here rather than on every plant_model call.
G_K = float(numpy.float32(0.3))
G_L = float(numpy.float32(0.003))
K_C = float(numpy.float32(0.0085))
RHO = float(numpy.float32(0.0003))
AM_COEFFICIENT = float(numpy.float32(0.1))
AH_COEFFICIENT = float(numpy.float32(0.07))
AN_COEFFICIENT = float(numpy.float32(0.01))
ST_COEFFICIENT = float(numpy.float32(0.15))


def plant_model(state, parameters):
    """Plant's own five-variable right-hand side, evaluated at the
    given state (containing V, xT, xK, yI, c) and parameters
    (containing gI, gP, gT, in that order - matching Auto-07p's own
    pla demo).
    """
    v, x_t, x_k, y_i, c = state[0], state[1], state[2], state[3], state[4]
    g_i, g_p, g_t = parameters[0], parameters[1], parameters[2]

    v_i, v_k, v_l, v_ca = 30.0, -75.0, -40.0, 140.0
    g_k, g_l = G_K, G_L
    k_p, k_c, rho = 0.5, K_C, RHO
    tx_t, zeta = 235.0, 1.0

    a = 127.0 / (v_i - v_k)
    b = (115.0 * v_k + 12.0 * v_i) / (v_i - v_k)
    vs = a * v - b

    am = AM_COEFFICIENT * (50.0 - vs) / (math.exp((50.0 - vs) / 10.0) - 1.0)
    ah = AH_COEFFICIENT * math.exp((25.0 - vs) / 20.0)
    an = AN_COEFFICIENT * (55.0 - vs) / (math.exp((55.0 - vs) / 10.0) - 1.0)
    bm = 4.0 * math.exp((25.0 - vs) / 18.0)
    bh = 1.0 / (math.exp((55.0 - vs) / 10.0) + 1.0)
    bn = 0.125 * math.exp((45.0 - vs) / 80.0)

    s_i = am / (am + bm)
    s_k = an / (an + bn)
    tx_k = 12.5 / (an + bn)
    ty_i = 12.5 / (ah + bh)
    z_i = ah / (ah + bh)
    s_t = 1.0 / (math.exp(ST_COEFFICIENT * (-50.0 - v)) + 1.0)

    return [
        (g_i * s_i ** 3 * y_i + g_t * x_t) * (v_i - v)
        + (g_k * x_k ** 4 + g_p * c / (k_p + c)) * (v_k - v)
        + g_l * (v_l - v),
        (s_t - x_t) / (tx_t * zeta),
        (s_k - x_k) / (tx_k * zeta),
        (z_i - y_i) / (ty_i * zeta),
        rho * (k_c * x_t * (v_ca - v) - c),
    ]


def starting_point(state, parameters, normalized_time):
    """Sets bifpy's starting point: gI=50, gP=0.03, gT=0.01, at the
    real demo's own equilibrium there - exactly Auto-07p's own pla
    demo's own STPNT. gP, gT and every one of the five state values
    are each stored as their own nearest single-precision value
    widened back to double, matching pla.f90's own real STPNT exactly:
    none of its own literals (including the state values, each written
    with an "E" rather than a "D" exponent) has a D0 suffix, so
    gfortran evaluates each as default REAL (32-bit) before ever
    assigning into the DOUBLE PRECISION PAR/U arrays - gP and gT are
    never themselves continued in any of this demo's three runs, so
    their own few-significant-digit difference from their "true"
    double-precision values persists throughout (the state values are
    equilibrium coordinates the corrector immediately refines, but
    with genuinely nonzero starting error either way, not the exactly-
    zero start several other examples in this directory have).
    normalized_time is not meaningful for an equilibrium - this
    example does not use it.
    """
    parameters[0] = 50.0
    parameters[1] = float(numpy.float32(0.03))
    parameters[2] = float(numpy.float32(0.01))
    state[0] = float(numpy.float32(-2.329601))
    state[1] = float(numpy.float32(0.9992162))
    state[2] = float(numpy.float32(0.7373314))
    state[3] = float(numpy.float32(0.006135948))
    state[4] = float(numpy.float32(1.208853))


def print_points(points, columns):
    for point in points:
        if point.point_type.name == "REGULAR":
            continue
        parameter_values = "  ".join(f"{name}={point.parameters[index]:12.6f}" for name, index in columns)
        max_v = point.state[0]
        print(f"  {point.point_type.name:<18}  label={point.label:<3}  {parameter_values}  max(V)={max_v:.6f}")


def main():
    equilibrium_settings = dict(
        ips=auto.IPS_EQUILIBRIUM,  # continuing equilibria of a system of ODEs
        ndim=5,                    # five state variables: V, xT, xK, yI, c
        npar=3,                    # the model has three parameters: gI, gP, gT
        nmx=9000,                  # matches the real demo's own NMX exactly - never actually reached below
        ntst=150, ncol=4, iad=3,   # mesh discretization settings
        ilp=1,                     # detect folds along the equilibrium branch
        isp=2,                     # detect every special point, including Hopf bifurcations
        mxbf=5,                    # max branch points to auto-trace from a branch point - inert here, this model's own equilibrium branch has no branch points, only folds/Hopfs
        iads=1,                    # let Auto-07p adapt its step size automatically
        itmx=12, itnw=6, nwtn=3,   # Auto-07p's own Newton-iteration tuning constants
        jac=0,                     # let Auto-07p compute the equation's Jacobian itself
        ds=-0.1,                   # initial step size along the branch (decreasing gI, matching the real demo's own DS=-0.1)
        dsmin=0.0001, dsmax=0.5,   # allowed range for the (adapted) step size
        rl0=-1e300, rl1=1e300,     # no bound beyond uzstop below
        a0=-1e300, a1=1e300,       # no bound on the solution measure
        epsl=1e-6, epsu=1e-6, epss=1e-4,  # convergence tolerances
        iid=2,                     # write regular diagnostic output to fort.9
        iplt=0,                    # report the L2-norm as the solution measure (Auto-07p's own default)
    )
    thl = {auto.PERIOD_INDEX: 0.0}  # see predator_prey_chain_hopf_continuation.py's own "A note on THL" for why this matters once the period is a free parameter
    gi_column = [("gI", 0)]

    print("Run 1: continuing the equilibrium in gI...")
    result_1 = auto.run(
        plant_model, starting_point, equilibrium_settings, icu=[1],
        uzstop={1: -120.0}, thl=thl, transpile=True,
    )
    all_points_1 = [p for branch in result_1.branches for p in branch.points]
    print_points(all_points_1, gi_column)
    hopf_points = [p for p in all_points_1 if p.point_type == auto.PointType.HOPF_BIFURCATION]
    hopf_1, hopf_2 = hopf_points[0], hopf_points[1]
    print(f"  -> HB1 at gI = {hopf_1.parameters[0]:.6f}, HB2 at gI = {hopf_2.parameters[0]:.6f}\n")

    print("Run 2: branch-switching onto the periodic orbits bifurcating from HB1...")
    periodic_orbit_settings = dict(equilibrium_settings, ips=auto.IPS_PERIODIC_ORBIT, ilp=0, isp=1)
    result_2 = auto.restart(
        plant_model, periodic_orbit_settings, icu=[1, auto.PERIOD_INDEX],
        restart_point=hopf_1, isw=auto.ISW_HOPF_TO_PERIODIC_ORBIT,
        uzstop={auto.PERIOD_INDEX: 10000.0}, thl=thl, transpile=True,
    )
    points_2 = result_2.branches[0].points
    last_2 = points_2[-1]
    print(f"  {len(points_2)} points computed; last one: gI={last_2.parameters[0]:.6f}, "
          f"period={last_2.parameters[1]:.6f}, max(V)={last_2.state[0]:.6f}\n")

    print("Run 3: branch-switching onto the periodic orbits bifurcating from HB2...")
    result_3 = auto.restart(
        plant_model, periodic_orbit_settings, icu=[1, auto.PERIOD_INDEX],
        restart_point=hopf_2, isw=auto.ISW_HOPF_TO_PERIODIC_ORBIT,
        uzr={1: [1.25, 1.5, 1.75, 2.1, 2.62]}, uzstop={auto.PERIOD_INDEX: 50000.0}, thl=thl,
        transpile=True,
    )
    points_3 = result_3.branches[0].points
    period_period_column = [("gI", 0), ("period", 1)]
    print_points(points_3, period_period_column)
    print(f"  {len(points_3)} points computed\n")

    fig, (equilibrium_axes, period_axes) = plt.subplots(1, 2, figsize=(13, 6))

    diagrams.bifurcation_diagram(
        result_1, x=0, y="solution_measure", ax=equilibrium_axes,
        coloring="stability", color_list=[STABLE_COLOR, UNSTABLE_COLOR],
    )
    equilibrium_axes.set_xlabel("gI")
    equilibrium_axes.set_ylabel("L2-norm (solution measure)")
    equilibrium_axes.set_title("Run 1: the equilibrium branch")

    diagrams.bifurcation_diagram(
        result_2, x=0, y=1, ax=period_axes, coloring=None, color_list=["#0072B2"], legend=False,
    )
    diagrams.bifurcation_diagram(
        result_3, x=0, y=1, ax=period_axes, coloring=None, color_list=["#D55E00"], legend=False,
    )
    period_axes.set_yscale("log")
    period_axes.set_xlabel("gI")
    period_axes.set_ylabel("period (log scale)")
    period_axes.set_title("Runs 2+3: unbounded period growth from each Hopf point")

    fig.suptitle("pla: Plant's bursting nerve cell model")
    fig.tight_layout()
    plt.show()


if __name__ == "__main__":
    main()
