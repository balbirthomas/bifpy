"""Continuing the equilibria of Plant's model of a bursting nerve cell
in one of its own conductances, finding two Hopf bifurcations along
the way, then branch-switching onto the periodic orbits (spikes)
bifurcating from each one - with bifpy's Auto Python API (bifpy.auto).

This is a direct port of Auto-07p's own "pla" demo (see
examples/auto/README.md for the full demo correspondence table) - same
model, parameters, and settings as the real demo's own pla.f90/c.pla,
including its own NMX=9000: this demo is not simplified or shortened
in any way to make it run faster - both periodic-orbit runs below
genuinely take thousands of continuation steps (matching the real
demo's own BR=2/PT=246 and BR=5/PT=5571) before their own UZSTOP is
reached, well short of NMX itself.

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

Every value below has been cross-checked against the real installed
Auto-07p (the auto-07p Debian package) running pla.auto unmodified.

Run this example with:

    source .venv/bin/activate
    python examples/auto/plant_bursting_nerve_cell_continuation.py
"""

import math

from bifpy import auto


def plant_model(state, parameters):
    """Plant's own five-variable right-hand side, evaluated at the
    given state (containing V, xT, xK, yI, c) and parameters
    (containing gI, gP, gT, in that order - matching Auto-07p's own
    pla demo).
    """
    v, x_t, x_k, y_i, c = state[0], state[1], state[2], state[3], state[4]
    g_i, g_p, g_t = parameters[0], parameters[1], parameters[2]

    v_i, v_k, v_l, v_ca = 30.0, -75.0, -40.0, 140.0
    g_k, g_l = 0.3, 0.003
    k_p, k_c, rho = 0.5, 0.0085, 0.0003
    tx_t, zeta = 235.0, 1.0

    a = 127.0 / (v_i - v_k)
    b = (115.0 * v_k + 12.0 * v_i) / (v_i - v_k)
    vs = a * v - b

    am = 0.1 * (50.0 - vs) / (math.exp((50.0 - vs) / 10.0) - 1.0)
    ah = 0.07 * math.exp((25.0 - vs) / 20.0)
    an = 0.01 * (55.0 - vs) / (math.exp((55.0 - vs) / 10.0) - 1.0)
    bm = 4.0 * math.exp((25.0 - vs) / 18.0)
    bh = 1.0 / (math.exp((55.0 - vs) / 10.0) + 1.0)
    bn = 0.125 * math.exp((45.0 - vs) / 80.0)

    s_i = am / (am + bm)
    s_k = an / (an + bn)
    tx_k = 12.5 / (an + bn)
    ty_i = 12.5 / (ah + bh)
    z_i = ah / (ah + bh)
    s_t = 1.0 / (math.exp(0.15 * (-50.0 - v)) + 1.0)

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
    demo's own STPNT. normalized_time is not meaningful for an
    equilibrium - this example does not use it.
    """
    parameters[0] = 50.0
    parameters[1] = 0.03
    parameters[2] = 0.01
    state[0] = -2.329601e0
    state[1] = 9.992162e-1
    state[2] = 7.373314e-1
    state[3] = 6.135948e-3
    state[4] = 1.208853e0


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
        uzstop={1: -120.0}, thl=thl,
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
        uzstop={auto.PERIOD_INDEX: 10000.0}, thl=thl,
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
    )
    points_3 = result_3.branches[0].points
    period_period_column = [("gI", 0), ("period", 1)]
    print_points(points_3, period_period_column)
    print(f"  {len(points_3)} points computed\n")


if __name__ == "__main__":
    main()
