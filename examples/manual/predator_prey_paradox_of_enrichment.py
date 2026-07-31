"""The Rosenzweig-MacArthur predator-prey model, and the "paradox of
enrichment": increasing a prey population's own carrying capacity can
*destabilize* the predator-prey equilibrium, producing large,
extinction-risking oscillations instead of a calmer coexistence - the
opposite of what "enrichment" suggests.

Builds on hopf_bifurcation.py and periodic_orbit_from_hopf.py - this
example follows the same equilibrium-then-branch-switch structure, on
a real, cited ecological model instead of a normal form, and combines
both diagrams into a single multi-panel figure.

THE MODEL
=========

    x' = x*(1 - x/K) - x*y/(1 + x)
    y' = c*y*(x/(1 + x) - d)

(a nondimensionalized Rosenzweig-MacArthur model: x is prey density, y
is predator density, K is the prey's own carrying capacity in the
absence of predation, and c, d are fixed positive constants - c a
predator efficiency/timescale parameter, d a predator mortality
parameter. The x/(1+x) term is a saturating ("Holling type II")
predation rate: at low prey density predation grows roughly linearly
with x, but saturates as x grows, since a predator can only eat so
much.) See M. L. Rosenzweig, "Paradox of enrichment: destabilization
of exploitation ecosystems in ecological time", Science,
171(3969):385-387, 1971, for the original observation this example
reproduces: raising K, ordinarily read as "a richer environment", can
push a stable coexistence equilibrium into a large-amplitude
oscillation instead - large swings that (in a real, finite population)
can drive the prey, and then the predator, to extinction during the
low part of the cycle, even though the *average* population level over
the cycle is not obviously worse than before.

THE CLOSED FORM BEHIND THIS EXAMPLE'S OWN CHECKS
==================================================

Setting y' = 0 (for y != 0) gives x/(1+x) = d, so the coexistence
equilibrium's own x* = d/(1-d) - independent of K entirely. Setting
x' = 0 then gives y* = (1 - x*/K)*(1 + x*), which does depend on K.
Linearizing at (x*, y*), the Jacobian's own (2,2) entry is
c*(x*/(1+x*) - d) = 0 exactly at equilibrium (from the y* = 0
condition above) - so the trace of the Jacobian is just its own (1,1)
entry, and setting that to zero (the condition for a Hopf bifurcation
in a two-variable system) and solving for K gives, after simplifying:

    K_critical = 1 + 2*x*

With d = 0.5 (this example's own choice), x* = 1 and K_critical = 3
exactly - bifpy is never told any of this, only the two equations
above, so recovering this same value numerically, along with x*(K) and
y*(K) at every single computed point (not just the Hopf point itself),
is this example's own check that everything is working correctly.

Run this example with:

    source .venv/bin/activate
    python examples/manual/predator_prey_paradox_of_enrichment.py
"""

import matplotlib.pyplot as plt
from scipy.integrate import solve_ivp

from bifpy import auto, diagrams

PREDATOR_TIMESCALE = 2.0  # c
PREDATOR_MORTALITY = 0.5  # d
STARTING_CAPACITY = 1.5   # K, well below K_critical = 3 - see this module's own docstring


def equation(state, parameters):
    """The right-hand side of the Rosenzweig-MacArthur model, evaluated
    at the given state (containing prey x and predator y) and
    parameters (containing the carrying capacity K)."""
    x, y = state[0], state[1]
    k = parameters[0]
    return [
        x * (1 - x / k) - x * y / (1 + x),
        PREDATOR_TIMESCALE * y * (x / (1 + x) - PREDATOR_MORTALITY),
    ]


def _equilibrium(k):
    """The exact closed-form coexistence equilibrium at a given K -
    see this module's own docstring for the derivation - used both as
    bifpy's own starting guess and as this example's own check on
    every computed point."""
    x_star = PREDATOR_MORTALITY / (1 - PREDATOR_MORTALITY)
    y_star = (1 - x_star / k) * (1 + x_star)
    return x_star, y_star


def starting_point(state, parameters, normalized_time):
    """Starts at the exact coexistence equilibrium at K = STARTING_CAPACITY
    (well below the critical K = 3 found below, so it starts stable)."""
    x_star, y_star = _equilibrium(STARTING_CAPACITY)
    state[0] = x_star
    state[1] = y_star
    parameters[0] = STARTING_CAPACITY


def main():
    equilibrium_settings = dict(
        ips=auto.IPS_EQUILIBRIUM,
        ndim=2, npar=1, nmx=50,
        ntst=20, ncol=4, iad=3,
        ilp=1, isp=2, mxbf=10, iads=1, itmx=9, itnw=5, nwtn=3, jac=0,
        ds=0.05, dsmin=0.001, dsmax=0.2,
        rl0=0.5, rl1=6.0,       # continue K from 0.5 to 6 - crossing K_critical = 3 well before either bound
        a0=-1e300, a1=1e300,
        epsl=1e-7, epsu=1e-7, epss=1e-5,
    )

    equilibrium = auto.run(
        equation, starting_point, equilibrium_settings, icu=[1],
        unames={1: "x", 2: "y"}, parnames={1: "K"},
    )
    branch = equilibrium.branches[0]

    print(f"Computed {len(branch.points)} equilibria as K varies:")
    print()
    print(f"{'K':>8}  {'x (bifpy)':>10}  {'x* (exact)':>10}  {'y (bifpy)':>10}  {'y* (exact)':>10}  {'point type':<18}")
    for point in branch.points:
        k = point.parameters["K"]
        x, y = point.state["x"], point.state["y"]
        exact_x, exact_y = _equilibrium(k)
        print(
            f"{k:8.4f}  {x:10.6f}  {exact_x:10.6f}  {y:10.6f}  {exact_y:10.6f}  "
            f"{point.point_type.name:<18}"
        )

    hopf = next(point for point in branch.points if point.point_type == auto.PointType.HOPF_BIFURCATION)
    print()
    print(f"Hopf bifurcation found at K = {hopf.parameters['K']:.6f} (exact: K_critical = 3)")

    print("\nBranch-switching onto the emerging predator-prey cycles...")
    periodic_orbit_settings = dict(equilibrium_settings)
    periodic_orbit_settings["ips"] = auto.IPS_PERIODIC_ORBIT
    periodic_orbit_settings["dsmax"] = 0.1  # a finer step size - these cycles grow steeply just past the Hopf point
    periodic_orbit_settings["npr"] = 5      # save (label) a point's own full orbit shape every 5 steps, not just the first/last
    cycles = auto.restart(
        equation, periodic_orbit_settings, icu=[1, auto.PERIOD_INDEX],
        restart_point=hopf, isw=auto.ISW_HOPF_TO_PERIODIC_ORBIT,
        unames={1: "x", 2: "y"}, parnames={1: "K", auto.PERIOD_INDEX: "period"},
    )
    cycle_branch = cycles.branches[0]
    print(f"Computed {len(cycle_branch.points)} periodic orbits, K from "
          f"{cycle_branch.points[0].parameters['K']:.4f} to {cycle_branch.points[-1].parameters['K']:.4f}")
    print()
    print(f"{'K':>8}  {'max(prey x)':>12}  {'min(prey x)':>12}  {'period':>10}")
    for point in cycle_branch.labeled_points:
        # point.state['x'] is prey's own largest value anywhere on the
        # mesh (see periodic_orbit_continuation.py); the labeled
        # point's own full mesh (point.periodic_orbit.state) also has
        # the smallest value, showing just how wide these swings get as
        # K grows past K_critical - the "paradox of enrichment" itself.
        prey_values = [row["x"] for row in point.periodic_orbit.state]
        print(
            f"{point.parameters['K']:8.4f}  {point.state['x']:12.6f}  "
            f"{min(prey_values):12.6f}  {point.parameters['period']:10.4f}"
        )

    # Cross-check the largest-K cycle above against direct numerical
    # integration (Scipy, entirely independent of Auto-07p) - the same
    # kind of check van_der_pol_periodic_orbit.py uses, since (like
    # that model) no closed form exists for this cycle's own shape once
    # it is no longer infinitesimally small.
    last_point = cycle_branch.labeled_points[-1]
    orbit = last_point.periodic_orbit
    k = last_point.parameters["K"]
    initial_state = [orbit.state[0]["x"], orbit.state[0]["y"]]
    integration = solve_ivp(
        lambda t, state: equation(state, [k]),
        t_span=(0.0, orbit.period), y0=initial_state, rtol=1e-9, atol=1e-9,
    )
    print()
    print(f"Cross-check at K={k:.4f} (period={orbit.period:.4f}), via direct Scipy integration:")
    print(f"  orbit's own starting point:                     x={initial_state[0]:.6f}  y={initial_state[1]:.6f}")
    print(f"  same point, integrated forward one full period: x={integration.y[0, -1]:.6f}  y={integration.y[1, -1]:.6f}")

    # Three panels: the equilibrium's own amplitude collapsing to zero
    # variation once past the Hopf point is not visible on the
    # equilibrium branch itself (an equilibrium does not oscillate at
    # all) - instead, compare the equilibrium branch and the emerging
    # cycles' own prey range on one bifurcation diagram, then look at
    # the smallest and largest cycles' own shape directly.
    fig, (amplitude_axes, small_cycle_axes, large_cycle_axes) = plt.subplots(1, 3, figsize=(14, 4))

    diagrams.bifurcation_diagram(equilibrium, x="K", y="x", ax=amplitude_axes, color_list=["tab:blue"])
    diagrams.bifurcation_diagram(cycles, x="K", y="x", ax=amplitude_axes, color_list=["tab:orange"])
    amplitude_axes.set_ylabel("prey x (equilibrium: exact value; cycle: its own max)")
    amplitude_axes.set_title("Equilibrium (blue) vs. emerging cycles (orange)")
    amplitude_axes.axvline(3.0, color="gray", linestyle=":", label="K_critical (exact)")
    amplitude_axes.legend()

    first_cycle = cycle_branch.labeled_points[0]
    diagrams.solution_diagram(first_cycle, x="x", y="y", ax=small_cycle_axes)
    small_cycle_axes.set_title(f"Smallest cycle (K={first_cycle.parameters['K']:.3f})")

    diagrams.solution_diagram(last_point, x="x", y="y", ax=large_cycle_axes)
    large_cycle_axes.set_title(f"Largest cycle (K={last_point.parameters['K']:.3f})")

    fig.tight_layout()
    plt.show()


if __name__ == "__main__":
    main()
