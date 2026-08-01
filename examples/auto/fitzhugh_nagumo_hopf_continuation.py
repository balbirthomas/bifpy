"""Continuing the FitzHugh-Nagumo equation's equilibrium to find a
Hopf bifurcation, branch-switching onto the periodic orbits (spikes)
bifurcating from it, then continuing that same Hopf bifurcation as a
locus in two parameters, in both directions - with bifpy's Auto Python
API (bifpy.auto).

This is a direct port of Auto-07p's own "fhn" demo (see
examples/auto/README.md for the full demo correspondence table) - same
model, parameter names/order, and continuation settings as the real
demo's own fhn.f90/c.fhn/c.fhn.1-4. Every technique used below is
already established elsewhere in this directory for a different model,
combined here for the first time on a single, real, and famous one:
Hopf-to-periodic-orbit branch switching (see
hopf_branch_switching.py) and Hopf locus continuation (see
brusselator_hopf_locus_continuation.py), the latter run in both
directions this time (see henon_map_bifurcation_continuation.py's own
run_locus_both_directions - not reused verbatim here, since this
model needs no codimension-2 detection along the way, but the same
"restart once each way from the same point" idea).

The FitzHugh-Nagumo equation (FitzHugh, "Impulses and Physiological
States in Theoretical Models of Nerve Membrane", Biophysical Journal,
1961; Nagumo, Arimoto and Yoshizawa, 1962) is a two-variable
simplification of the Hodgkin-Huxley equations for a neuron's own
electrical excitability - a textbook model of an excitable/oscillatory
system throughout dynamical systems theory (see, e.g., Kuznetsov's
"Elements of Applied Bifurcation Theory", section 1.4, or Strogatz's
"Nonlinear Dynamics and Chaos" for the closely related van der Pol
oscillator):

    x' = c*(x - x^3/3 + y)
    y' = -(x - a + b*y) / c

x is the membrane potential, y a slow "recovery" variable, a a constant
input current, b and c fixed timescale/shape constants. Depending on
a, the single equilibrium is either a stable resting state or unstable,
surrounded by a stable limit cycle of repeated spikes - the same
excitable-to-oscillatory transition real neurons undergo as injected
current increases, here located and followed numerically via Auto-07p
rather than merely simulated forward in time.

Ends by plotting two panels with bifpy.diagrams.bifurcation_diagram,
matching the real demo's own default PLAUT04 view exactly (confirmed
directly in its own plaut04.rc, shipped alongside fhn.f90/c.fhn.*): a
2D bifurcation diagram ("3D = No"), "X/Y Axis Bifurcation = 0, 2" - a
against x (Auto-07p's own raw bifurcation-diagram column 2 is the
state variable U(1), i.e. x here; this demo's own c.fhn registers no
parnames/unames, so bifpy's own auto-generated placeholder name
"U(1)" is used to reach it, exactly as real Auto-07p's own manual
names it), colored by stability (coloring="stability" - plaut04.rc's
own "Coloring Method = -6"; STABLE_COLOR/UNSTABLE_COLOR below
approximate PLAUT04's own blue/red). fhn.auto saves the equilibrium
and periodic-orbit runs to one file ("fhn") and the Hopf locus (both
directions) to a separate one ("hb") - the left panel matches the
former, the right panel the latter.

Run this example with:

    source .venv/bin/activate
    python examples/auto/fitzhugh_nagumo_hopf_continuation.py
"""

import matplotlib.pyplot as plt
import numpy

from bifpy import auto, diagrams

# PLAUT04's own default stable/unstable colors (see chemical_reaction_chain_hopf_continuation.py's own docstring)
STABLE_COLOR = "#012169"
UNSTABLE_COLOR = "#C8102E"


def fitzhugh_nagumo(state, parameters):
    """The right-hand side of the FitzHugh-Nagumo equation, evaluated
    at the given state (containing x, y) and parameters (containing
    a, b, c, in that order - matching Auto-07p's own fhn demo).
    """
    x, y = state[0], state[1]
    a, b, c = parameters[0], parameters[1], parameters[2]
    return [
        c * (x - x ** 3 / 3 + y),
        -(x - a + b * y) / c,
    ]


def starting_point(state, parameters, normalized_time):
    """Sets bifpy's starting point: the equilibrium (0, 0), exact at
    a = 0 (b, c fixed at their classic values) - exactly Auto-07p's
    own fhn demo's own STPNT. b is stored as its own nearest single-
    precision value widened back to double, matching fhn.f90's own
    real STPNT exactly: its literal "0.8" has no D0 suffix, so
    gfortran evaluates it as default REAL (32-bit) before ever
    assigning into the DOUBLE PRECISION PAR array - b is never itself
    continued in any of this demo's three runs, so this few-
    significant-digit difference from 0.8's own "true" double-
    precision value persists throughout. normalized_time is not
    meaningful for an equilibrium - this example does not use it.
    """
    parameters[0] = 0.0
    parameters[1] = float(numpy.float32(0.8))
    parameters[2] = 3.0
    state[0] = 0.0
    state[1] = 0.0


def main():
    equilibrium_settings = dict(
        ips=auto.IPS_EQUILIBRIUM,  # continuing equilibria of a system of ODEs
        ndim=2,                    # two state variables: x and y
        npar=3,                    # the model has three parameters: a, b, c
        nmx=100,                   # stop after at most 100 computed points
        ntst=20, ncol=4, iad=3,    # unused for an equilibrium; Auto-07p's own defaults
        ilp=0,                     # this model's own equilibrium branch has no folds
        isp=1,                     # detect ordinary special points, including Hopf bifurcations
        mxbf=10,                   # max branch points to auto-trace from a branch point; positive traces mxbf in both directions, negative traces abs(mxbf) in one
        iads=1,                    # let Auto-07p adapt its step size automatically
        itmx=8, itnw=5, nwtn=3,    # Auto-07p's own Newton-iteration tuning constants
        jac=0,                     # let Auto-07p compute the equation's Jacobian itself
        ds=0.01,                   # initial step size along the branch
        dsmin=0.001, dsmax=0.05,   # allowed range for the (adapted) step size
        rl0=-1e300, rl1=1e300,     # no bound beyond uzstop below
        a0=-1e300, a1=1e300,       # no bound on the solution measure
        epsl=1e-6, epsu=1e-6, epss=1e-4,  # convergence tolerances
        iid=2,                     # write regular diagnostic output to fort.9
        iplt=0,                    # report the L2-norm as the solution measure (Auto-07p's own default)
    )

    print("Continuing the equilibrium in a to find a Hopf bifurcation...")
    result = auto.run(
        fitzhugh_nagumo, starting_point, equilibrium_settings, icu=[1], uzstop={1: 1.0},
    )
    hopf = next(
        point for branch in result.branches for point in branch.points
        if point.point_type == auto.PointType.HOPF_BIFURCATION
    )
    print(f"Found a Hopf bifurcation at a = {hopf.parameters[0]:.6f}\n")

    # --- Branch-switch onto the bifurcating periodic orbits (spikes) -
    print("Branch-switching onto the periodic orbits (spikes) bifurcating from it...")
    periodic_orbit_settings = dict(equilibrium_settings)
    periodic_orbit_settings["ips"] = auto.IPS_PERIODIC_ORBIT
    periodic_orbit_settings["nmx"] = 500
    periodic_orbit_settings["ds"] = 0.05
    orbits = auto.restart(
        fitzhugh_nagumo, periodic_orbit_settings, icu=[1, auto.PERIOD_INDEX],
        restart_point=hopf, isw=auto.ISW_HOPF_TO_PERIODIC_ORBIT, uzstop={1: 0.0},
    )
    points = orbits.branches[0].points
    print(f"Computed {len(points)} points as a decreases from the Hopf point towards 0:\n")
    print(f"{'a':>12}  {'max x':>10}  {'max y':>10}  {'period':>10}")
    for point in list(points[::40]) + [points[-1]]:
        a, period = point.parameters
        max_x, max_y = point.state
        print(f"{a:12.6f}  {max_x:10.6f}  {max_y:10.6f}  {period:10.6f}")
    print()

    # --- Continue the same Hopf bifurcation as a locus in (a, c) -----
    print("Restarting from the same Hopf point, with a and c free, to trace its own locus...")
    locus_settings = dict(equilibrium_settings)
    locus_settings["nmx"] = 200

    locus_branches = []
    for ds, direction in [(0.01, "increasing c"), (-0.01, "decreasing c")]:
        locus_settings["ds"] = ds
        locus = auto.restart(
            fitzhugh_nagumo, locus_settings, icu=[1, 3], restart_point=hopf,
            uzstop={1: 0.0, 3: 10.0},
        )
        locus_branches.extend(locus.branches)
        points = locus.branches[0].points
        print(f"  {direction}: {len(points)} points along the Hopf locus")
        print(f"  {'a':>12}  {'c':>12}")
        for point in points[::20]:
            a, c = point.parameters
            print(f"  {a:12.6f}  {c:12.6f}")
        print()

    fig, (left_axes, right_axes) = plt.subplots(1, 2, figsize=(14, 7))
    diagrams.bifurcation_diagram(
        result, x=0, y="U(1)", ax=left_axes,
        coloring="stability", color_list=[STABLE_COLOR, UNSTABLE_COLOR],
    )
    diagrams.bifurcation_diagram(
        orbits, x=0, y="U(1)", ax=left_axes,
        coloring="stability", color_list=[STABLE_COLOR, UNSTABLE_COLOR], legend=False,
    )
    left_axes.set_xlabel("a")
    left_axes.set_ylabel("x")
    left_axes.set_title("Equilibrium + periodic orbits")

    diagrams.bifurcation_diagram(
        locus_branches, x=0, y="U(1)", ax=right_axes,
        coloring="stability", color_list=[STABLE_COLOR, UNSTABLE_COLOR],
    )
    right_axes.set_xlabel("a")
    right_axes.set_ylabel("x")
    right_axes.set_title("Hopf locus (a, c)")

    fig.suptitle("fhn: FitzHugh-Nagumo Hopf continuation")
    plt.show()


if __name__ == "__main__":
    main()
