"""Continuing the equilibria of Chua's circuit, letting Auto-07p
automatically switch onto every bifurcating branch it finds along the
way, then branch-switching from the Hopf bifurcation found onto its
own family of periodic orbits - with bifpy's Auto Python API
(bifpy.auto).

This is a direct port of Auto-07p's own "chu" demo (see
examples/auto/README.md for the full demo correspondence table) - same
model, parameter names/order, and continuation settings as the real
demo's own chu.f90/c.chu.1/c.chu.2.

Chua's circuit (Chua, Komuro and Matsumoto, "The Double Scroll Family",
1986) is a classic three-variable electronic-circuit model, famous for
its own chaotic "double scroll" attractor. Its equations use a
piecewise-nonlinear resistor characteristic h(x); this example instead
uses the same smoothed, everywhere-differentiable approximation the
real demo's own chu.f90 uses (built from arctan rather than Auto-07p's
own genuinely piecewise h(x), so ordinary finite-differenced
derivatives stay well-defined throughout):

    ab(x) = (2/pi) * x * arctan(k*x)
    h(x) = a1*x + 0.5*(a0-a1) * (ab(x+1) - ab(x-1))

    x' = alpha * (y - h(x))
    y' = x - y + z
    z' = -beta * y

alpha and beta are the circuit's own free parameters (continued below);
k, a0, a1 shape h's own smoothed approximation and stay fixed.

Continuing in alpha from the trivial equilibrium (x=y=z=0) crosses a
branch point near alpha=0, where Auto-07p's own automatic
branch-switching (settings["mxbf"], the same mechanism
enzyme_two_cell_branch_switching.py's own docstring already
establishes) follows onto a whole one-parameter family of *further*
equilibria that exists at exactly alpha=0 (chu's own smoothed h(x) is
not one-to-one there), which itself has its own branch point, switched
onto again automatically within the same run() call - MXBF=-2 here
traces up to two such branch points in turn, each in one direction
only. The third and final branch this uncovers crosses a genuine Hopf
bifurcation, branch-switched onto explicitly (run 2, matching
chu.f90's own c.chu.2) to find the bifurcating family of periodic
orbits - the beginning of Chua's circuit's own famous route to chaos.

Every value below matches the real installed Auto-07p (the auto-07p
Debian package) running chu.auto unmodified.

Ends by plotting every branch together with bifpy.diagrams.bifurcation_diagram:
alpha against the L2-norm solution measure, colored by stability
(coloring="stability" - STABLE_COLOR/UNSTABLE_COLOR below approximate
PLAUT04's own blue/red). chu's own real demo ships no plaut04.rc of its
own - this matches abc's own (a plain 2D bifurcation diagram, alpha/
L2-norm, stability-colored), the same default this directory already
uses whenever a real demo has no view of its own to match.

Run this example with:

    source .venv/bin/activate
    python examples/auto/chuas_circuit_hopf_continuation.py
"""

import math

import matplotlib.pyplot as plt
import numpy

from bifpy import auto, diagrams

THL = {auto.PERIOD_INDEX: 0.0}  # see predator_prey_chain_hopf_continuation.py's own "A note on THL" for why this matters once the period is a free parameter

# PLAUT04's own default stable/unstable colors (see chemical_reaction_chain_hopf_continuation.py's own docstring)
STABLE_COLOR = "#012169"
UNSTABLE_COLOR = "#C8102E"


def _smoothed_negative_resistor(x, k, a0, a1):
    def ab(value):
        return (2 / math.pi) * value * math.atan(k * value)
    return a1 * x + 0.5 * (a0 - a1) * (ab(x + 1) - ab(x - 1))


def chuas_circuit(state, parameters):
    """Chua's circuit's right-hand side, evaluated at the given state
    (containing x, y, z) and parameters (containing alpha, beta, k, a0,
    a1, in that order - matching Auto-07p's own chu demo).
    """
    x, y, z = state[0], state[1], state[2]
    alpha, beta, k, a0, a1 = parameters[0], parameters[1], parameters[2], parameters[3], parameters[4]
    h = _smoothed_negative_resistor(x, k, a0, a1)
    return [
        alpha * (y - h),
        x - y + z,
        -beta * y,
    ]


def starting_point(state, parameters, normalized_time):
    """Sets bifpy's starting point: the trivial equilibrium (x=y=z=0)
    at alpha=-1, beta=14.3, k=10, a0=-1/7, a1=2/7 - exactly Auto-07p's
    own chu demo's own STPNT. beta, a0 and a1 are each stored as their
    own nearest single-precision value widened back to double,
    matching chu.f90's own real STPNT exactly: its literals "14.3",
    "-1./7." and "2./7." have no D0 suffix, so gfortran evaluates them
    (and, for a0/a1, the division itself) in default REAL (32-bit)
    before ever assigning into the DOUBLE PRECISION PAR array - none
    of beta/a0/a1 is ever continued in either of this demo's two runs,
    so this few-significant-digit difference from their own "true"
    double-precision values persists throughout. normalized_time is
    not meaningful for an equilibrium - this example does not use it.
    """
    parameters[0] = -1.0
    parameters[1] = float(numpy.float32(14.3))
    parameters[2] = 10.0
    parameters[3] = float(numpy.float32(-1.0) / numpy.float32(7.0))
    parameters[4] = float(numpy.float32(2.0) / numpy.float32(7.0))
    state[0] = 0.0
    state[1] = 0.0
    state[2] = 0.0


def print_branch(points, extra_columns=()):
    header = "  ".join(f"{name:>10}" for name in ("alpha", *extra_columns))
    print(f"  {'TY':<14}  {'LAB':>4}  {header}")
    for point in points:
        if point.point_type.name == "REGULAR":
            continue
        values = "  ".join(f"{value:10.5f}" for value in (point.parameters[0], *(point.state[i] for i in range(len(extra_columns)))))
        print(f"  {point.point_type.name:<14}  {point.label:4d}  {values}")


def main():
    equilibrium_settings = dict(
        ips=auto.IPS_EQUILIBRIUM,  # continuing equilibria of a system of ODEs
        ndim=3,                    # three state variables: x, y, z
        npar=5,                    # the model has five parameters: alpha, beta, k, a0, a1
        nmx=100,                   # stop after at most 100 computed points (per branch)
        ntst=25, ncol=4, iad=3,    # mesh: 25 intervals, 4 collocation points each, re-adapted every 3 steps
        ilp=0,                     # this model's own bifurcations along the way are branch/Hopf points, not folds
        isp=2,                     # detect every kind of special point Auto-07p knows about
        mxbf=-2,                   # auto-trace up to 2 branch points found, each in one direction only (see this module's own docstring)
        iads=1,                    # let Auto-07p adapt its step size automatically
        itmx=8, itnw=7, nwtn=3,    # Auto-07p's own Newton-iteration tuning constants
        jac=0,                     # let Auto-07p compute the equations' Jacobian itself
        ds=0.01,                   # initial step size along the branch
        dsmin=0.0001, dsmax=0.1,   # allowed range for the (adapted) step size
        rl0=-1e300, rl1=1e300,     # no bound on alpha - Auto-07p's own defaults, matching the real demo
        a0=-1e300, a1=5.0,         # upper bound on the solution measure (Auto-07p's own A1)
        epsl=1e-7, epsu=1e-7, epss=1e-4,  # convergence tolerances
        iid=2,                     # write regular diagnostic output to fort.9
        iplt=0,                    # report the L2-norm as the solution measure (Auto-07p's own default)
    )

    print("Run 1: continuing the equilibrium in alpha, following every automatic branch switch...")
    result = auto.run(
        chuas_circuit, starting_point, equilibrium_settings, icu=[1], thl=THL,
    )
    print(f"Auto-07p found {len(result.branches)} branch(es) in this one run() call:\n")
    for branch in result.branches:
        print(f"Branch {branch.branch_number} ({len(branch.points)} points):")
        print_branch(branch.points, extra_columns=("x", "y", "z"))
        print()

    all_points = [point for branch in result.branches for point in branch.points]
    hopf = next(point for point in all_points if point.point_type == auto.PointType.HOPF_BIFURCATION)
    print(f"Hopf bifurcation found at alpha = {hopf.parameters[0]:.6f}\n")

    print("Run 2: branch-switching onto the periodic orbits bifurcating from that Hopf point...")
    periodic_orbit_settings = dict(equilibrium_settings)
    periodic_orbit_settings["ips"] = auto.IPS_PERIODIC_ORBIT
    orbits = auto.restart(
        chuas_circuit, periodic_orbit_settings, icu=[1, auto.PERIOD_INDEX],
        restart_point=hopf, isw=auto.ISW_HOPF_TO_PERIODIC_ORBIT, thl=THL,
    )
    print(f"Computed {len(orbits.branches[0].points)} points along the bifurcating periodic-orbit family:\n")
    print_branch(orbits.branches[0].points, extra_columns=("max x", "max y", "max z"))

    fig, ax = plt.subplots(figsize=(9, 7))
    diagrams.bifurcation_diagram(
        result, x=0, y="solution_measure", ax=ax,
        coloring="stability", color_list=[STABLE_COLOR, UNSTABLE_COLOR],
    )
    diagrams.bifurcation_diagram(
        orbits, x=0, y="solution_measure", ax=ax,
        coloring="stability", color_list=[STABLE_COLOR, UNSTABLE_COLOR], legend=False,
    )
    ax.set_xlabel("alpha")
    ax.set_ylabel("L2-norm (solution measure)")
    ax.set_title("chu: Chua's circuit")
    plt.show()


if __name__ == "__main__":
    main()
