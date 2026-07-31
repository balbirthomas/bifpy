"""The van der Pol oscillator: a periodic-orbit continuation of a real,
historically significant model, rather than a normal form invented
purely to illustrate one bifurcation - and a cross-check against
direct numerical integration (Scipy) instead of a closed-form formula,
for when no closed form exists.

Builds on periodic_orbit_continuation.py and periodic_orbit_from_hopf.py
- read at least one of those first. This example continues multiple
orbits and overlays them with solution_diagram, and shows a 3D
solution_diagram for the first time.

THE MODEL
=========

    x1' = x2
    x2' = mu*(1 - x1**2)*x2 - x1

(the van der Pol equation, x1'' - mu*(1-x1**2)*x1' + x1 = 0, written as
a first-order system - x1 is the original equation's own displacement,
x2 its own velocity). First studied by Balthasar van der Pol in the
context of vacuum-tube electrical circuits exhibiting self-sustained
oscillation - see B. van der Pol, "On relaxation-oscillations", The
London, Edinburgh and Dublin Philosophical Magazine, 2(11):978-992,
1926, and B. van der Pol and J. van der Mark, "Frequency
demultiplication", Nature, 120(3019):363-364, 1927 - among the earliest
studied examples of a nonlinear system with a stable limit cycle that
is not simply a Hopf bifurcation's own small-amplitude oscillation, and
the origin of the term "relaxation oscillation" for the sharply
non-sinusoidal shape this orbit takes for large mu (not reached in this
particular example - see below).

For every mu > 0, this system has exactly one stable periodic orbit
(a consequence of Lienard's theorem - see, for example, Strogatz,
"Nonlinear Dynamics and Chaos", section 7.5). Two well-known limits
bound its own behaviour: as mu -> 0+, the orbit approaches a circle of
radius exactly 2 with period exactly 2*pi (the weakly-nonlinear,
near-sinusoidal regime); as mu becomes large, the orbit becomes sharply
non-sinusoidal (alternating slow and fast phases - the "relaxation"
regime the model is named for), with its own period growing without
bound. This example only continues mu across a modest range, enough to
see the orbit's shape begin to distort away from a circle - not into
the full relaxation regime, which needs a much longer, finer
computation to resolve accurately.

Unlike every earlier periodic-orbit example
(periodic_orbit_continuation.py's circle, periodic_orbit_from_hopf.py's
circle-of-radius-sqrt(p)), this orbit has no closed-form shape or
period at any mu - so instead of comparing against a formula, this
example cross-checks bifpy's own computed orbit against direct
numerical integration (using Scipy's own solve_ivp, entirely independent
of Auto-07p): starting exactly from a point bifpy's own continuation
found, integrating forward for exactly bifpy's own computed period
ought to return to (very nearly) the same point - the defining property
of a periodic orbit, checked directly rather than assumed.

Run this example with:

    source .venv/bin/activate
    python examples/manual/van_der_pol_periodic_orbit.py
"""

import math

import matplotlib.pyplot as plt
from scipy.integrate import solve_ivp

from bifpy import auto, diagrams

STARTING_MU = 0.1


def equation(state, parameters):
    """The right-hand side of the van der Pol equation, evaluated at
    the given state (containing x1 and x2) and parameters (containing
    mu)."""
    x1, x2 = state[0], state[1]
    mu = parameters[0]
    return [
        x2,
        mu * (1 - x1 ** 2) * x2 - x1,
    ]


def starting_point(state, parameters, normalized_time):
    """A circle of radius 2, period 2*pi - the exact shape and period
    this orbit approaches as mu -> 0+ (see this module's own
    docstring), used as bifpy's own starting guess at a small but
    nonzero mu (STARTING_MU) where that approximation is already good.
    Only needs to be roughly right - Auto-07p's own solver refines it
    into the true orbit.
    """
    parameters[0] = STARTING_MU
    parameters[auto.PERIOD_INDEX - 1] = 2 * math.pi
    state[0] = 2 * math.cos(2 * math.pi * normalized_time)
    state[1] = -2 * math.sin(2 * math.pi * normalized_time)


def main():
    settings = dict(
        ips=auto.IPS_PERIODIC_ORBIT,
        ndim=2, npar=1, nmx=40,
        ntst=40, ncol=4, iad=3,   # a finer mesh (ntst=40, vs. 20 elsewhere in this manual) than a circular orbit needs, since this orbit's own shape is no longer exactly circular
        ilp=1, isp=2, mxbf=10, iads=1, itmx=9, itnw=5, nwtn=3, jac=0,
        ds=0.1, dsmin=0.001, dsmax=0.3,
        rl0=0.05, rl1=4.0,        # continue mu from just above 0 up to 4 - see this module's own docstring for why this stops well short of the full relaxation-oscillation regime
        a0=-1e300, a1=1e300,
        epsl=1e-7, epsu=1e-7, epss=1e-5,
        iid=2, iplt=0,
        npr=5,                    # save (label) a point's own full orbit shape every 5 steps, not just the first/last - without this, only the two ends of the branch would be labeled, giving nothing to overlay in the plot below
    )
    icu = [1, auto.PERIOD_INDEX]

    result = auto.run(
        equation, starting_point, settings, icu=icu,
        unames={1: "x1", 2: "x2"}, parnames={1: "mu", auto.PERIOD_INDEX: "period"},
    )
    branch = result.branches[0]

    print(f"Computed {len(branch.points)} orbits, mu from {branch.points[0].parameters[0]:.3f} "
          f"to {branch.points[-1].parameters[0]:.3f}:")
    print()
    print(f"{'mu':>8}  {'amplitude (max x1)':>19}  {'period':>10}")
    for point in branch.points:
        mu = point.parameters[0]
        amplitude = point.state["x1"]
        period = point.parameters["period"]
        print(f"{mu:8.4f}  {amplitude:19.6f}  {period:10.6f}")

    first_point = branch.labeled_points[0]
    print()
    print(
        f"At mu={first_point.parameters[0]:.4f} (close to the mu -> 0+ limit): "
        f"amplitude={first_point.state['x1']:.4f} (textbook limit: 2), "
        f"period={first_point.parameters['period']:.4f} (textbook limit: {2 * math.pi:.4f})"
    )

    # --- Cross-check against direct numerical integration --------------
    #
    # No closed form exists for this orbit at a general mu, so instead
    # of comparing to a formula (as every earlier periodic-orbit example
    # in this manual did), this integrates the same equation directly
    # with Scipy - a tool entirely independent of Auto-07p - starting
    # from bifpy's own computed orbit's own first mesh point, for
    # exactly bifpy's own computed period. A genuinely periodic orbit
    # must return to (very nearly) its own starting point after exactly
    # one period; this checks that directly, rather than assuming
    # Auto-07p's own convergence was correct.
    last_point = branch.labeled_points[-1]
    orbit = last_point.periodic_orbit
    mu = last_point.parameters["mu"]
    initial_state = [orbit.state[0]["x1"], orbit.state[0]["x2"]]
    integration = solve_ivp(
        lambda t, state: equation(state, [mu]),
        t_span=(0.0, orbit.period),
        y0=initial_state,
        rtol=1e-9, atol=1e-9,
    )
    final_state = integration.y[:, -1]
    print()
    print(f"Cross-check at mu={mu:.4f} (period={orbit.period:.6f}), via direct Scipy integration:")
    print(f"  orbit's own starting point:            x1={initial_state[0]:+.6f}  x2={initial_state[1]:+.6f}")
    print(f"  same point, integrated forward one full period:  x1={final_state[0]:+.6f}  x2={final_state[1]:+.6f}")

    # --- Plots -----------------------------------------------------------
    #
    # Left: several labeled orbits overlaid in the phase plane
    # (solution_diagram, given a branch and a specific set of labels,
    # rather than a single orbit - see periodic_orbit_from_hopf.py for
    # the single-orbit case), coloring="label" so each one gets its own
    # color - watch the shape flatten away from a circle as mu grows.
    # Right: the same last orbit as the cross-check above, but in 3D
    # (x1, x2, and t together - z="t" selects Auto-07p's own
    # normalized-to-[0, 1] independent variable, not real time scaled
    # by the period - see solution_diagram's own docstring) - a
    # periodic orbit traced out as a helix, one full turn per period.
    fig = plt.figure(figsize=(10, 4.5))
    overlay_axes = fig.add_subplot(1, 2, 1)
    labels_to_show = [point.label for point in branch.labeled_points]
    diagrams.solution_diagram(
        branch, labels=labels_to_show, coloring="label", ax=overlay_axes,
        x="x1", y="x2",
    )
    overlay_axes.set_aspect("equal")
    overlay_axes.set_title("Orbit shape at each labeled mu")

    helix_axes = fig.add_subplot(1, 2, 2, projection="3d")
    diagrams.solution_diagram(last_point, x="x1", y="x2", z="t", ax=helix_axes)
    helix_axes.set_title(f"One orbit in 3D (x1, x2, t) at mu={mu:.3f}")

    fig.tight_layout()
    plt.show()


if __name__ == "__main__":
    main()
