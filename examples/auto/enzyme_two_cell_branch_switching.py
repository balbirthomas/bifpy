"""Continuing the steady states of a two-cell, one-substrate enzyme
model with bifpy's Auto Python API (bifpy.auto), and letting Auto-07p
automatically switch onto every bifurcating branch it finds along the
way, using bifpy.auto's own mxbf setting.

This is a direct port of Auto-07p's own "enz" demo (see
examples/auto/README.md for the full demo correspondence table) - same
model, parameter names/order, and settings as the real demo's own
enz.f90/c.enz, including c.enz's own parnames/unames AUTO-constants
(so icu, uzr and every parameter/state value below is addressed by
name - "s0", "mu", "rho", "kappa", "s1", "s2").

The model (Kernevez & Thomas, a classic two-compartment enzyme-kinetics
example also used throughout the bifurcation-theory literature) is two
coupled cells, each containing the same substrate-consuming enzyme
reaction, diffusively coupled to each other and to a shared external
substrate reservoir:

    s1' = (s0 - s1) + (s2 - s1) - rho * R(s1)
    s2' = (s0 + mu - s2) + (s1 - s2) - rho * R(s2)

    R(s) = s / (1 + s + kappa * s**2)

s1, s2 are the two cells' own substrate concentrations (the state);
s0, mu, rho, kappa are parameters - s0 the shared external substrate
level (the primary continuation parameter), mu an asymmetry between
the two cells' own effective substrate supply, rho the reaction rate,
kappa a saturation constant in the Michaelis-Menten-like rate R.

Starting from the trivial steady state (s0 = mu = 0, s1 = s2 = 0,
rho = 100, kappa = 1 - the model's own STPNT), continuing s0 finds two
FOLD points and two BP (branch) points along the symmetric
(s1 = s2) branch. With mxbf=-1, Auto-07p automatically switches onto
the bifurcating asymmetric (s1 != s2) family at the first branch point
it reaches, in one direction only, and continues that new branch too,
within this same run() call - producing a second bifpy.results
SolutionBranch with no further code needed to ask for it. stop=['LP3']
(Auto-07p's own STOP AUTO-constant) halts each traced branch as soon
as its own third FOLD point is found - the symmetric branch never
finds a third fold before running out of continuation parameter range,
so it ends naturally instead (via nmx); the asymmetric branch does,
and stops there.

Ends by plotting both branches together with bifpy.diagrams.bifurcation_diagram:
s0 against the L2-norm solution measure, colored by stability
(coloring="stability" - STABLE_COLOR/UNSTABLE_COLOR below approximate
PLAUT04's own blue/red). enz ships no plaut04.rc of its own - this
matches abc's own (a plain 2D bifurcation diagram, its first icu entry
against the L2-norm, stability-colored), the same default this
directory already uses whenever a real demo has no view of its own to
match.

Run this example with:

    source .venv/bin/activate
    python examples/auto/enzyme_two_cell_branch_switching.py
"""

import matplotlib.pyplot as plt

from bifpy import auto, diagrams

# PLAUT04's own default stable/unstable colors (see chemical_reaction_chain_hopf_continuation.py's own docstring)
STABLE_COLOR = "#012169"
UNSTABLE_COLOR = "#C8102E"


def enzyme_cells(state, parameters):
    """The two-cell enzyme model's right-hand side: state holds
    (s1, s2), parameters holds (s0, mu, rho, kappa), matching Auto-07p's
    own enz demo's own PAR ordering exactly.
    """
    s1, s2 = state[0], state[1]
    s0, mu, rho, kappa = parameters[0], parameters[1], parameters[2], parameters[3]

    def R(s):
        return s / (1 + s + kappa * s ** 2)

    return [
        (s0 - s1) + (s2 - s1) - rho * R(s1),
        (s0 + mu - s2) + (s1 - s2) - rho * R(s2),
    ]


def starting_point(state, parameters, normalized_time):
    """Sets bifpy's starting point: the trivial steady state s1 = s2 = 0
    at s0 = mu = 0, rho = 100, kappa = 1 (matching Auto-07p's own enz
    demo's own STPNT exactly).
    """
    parameters[0] = 0.0
    parameters[1] = 0.0
    parameters[2] = 100.0
    parameters[3] = 1.0
    state[0] = 0.0
    state[1] = 0.0


def main():
    # Matches the real demo's own c.enz: parnames = {1:'s0', 2:'mu',
    # 3:'rho', 4:'kappa'}, unames = {1:'s1', 2:'s2'}.
    parnames = {1: "s0", 2: "mu", 3: "rho", 4: "kappa"}
    unames = {1: "s1", 2: "s2"}

    settings = dict(
        ips=auto.IPS_EQUILIBRIUM,  # continuing steady states of a system of ODEs
        ndim=2,                    # two state variables: s1, s2
        npar=4,                    # the model has four parameters: s0, mu, rho, kappa
        nmx=250,                   # stop after at most 250 computed points (per branch)
        ntst=15, ncol=4, iad=3,    # unused for an equilibrium; Auto-07p's own settings for this demo
        ilp=1,                     # detect folds (turning points)
        isp=1,                     # detect branch points and folds (not Hopf-style points)
        mxbf=-1,                   # automatically trace the first bifurcating branch found, in one direction only
        iads=1,                    # let Auto-07p adapt its step size automatically
        itmx=8, itnw=5, nwtn=3,    # Auto-07p's own Newton-iteration tuning constants
        jac=0,                     # let Auto-07p compute the equations' Jacobian itself
        ds=0.1,                    # initial step size along the branch
        dsmin=0.01, dsmax=0.25,    # allowed range for the (adapted) step size
        rl0=-1e300, rl1=1e300,     # no bound on s0 - the real demo's own c.enz sets none either
        a0=-1e300, a1=1e300,       # no bound on the solution measure
        epsl=1e-7, epsu=1e-7, epss=1e-5,  # convergence tolerances
        iid=2,                     # write regular diagnostic output to fort.9 (matching the real demo's own IID=2)
    )

    result = auto.run(
        enzyme_cells, starting_point, settings, icu=["s0"],
        uzr={"mu": [1.0, 5.0]},  # label mu = 1 and mu = 5 without stopping there
        stop=["LP3"],            # stop each traced branch at its own third fold
        parnames=parnames, unames=unames,
    )

    print(f"Auto-07p found {len(result.branches)} branch(es) in this one run() call:")
    print()
    for branch in result.branches:
        print(f"Branch {branch.branch_number} ({len(branch.points)} points):")
        print(f"  {'PT':>4}  {'TY':<22}  {'LAB':>4}  {'s0':>12}  {'s1':>12}  {'s2':>12}")
        for point in branch.points:
            if point.point_type.name == "REGULAR":
                continue
            print(
                f"  {point.point_number:4d}  {point.point_type.name:<22}  "
                f"{point.label:4d}  {point.parameters['s0']:12.5f}  "
                f"{point.state['s1']:12.5f}  {point.state['s2']:12.5f}"
            )
        print()

    ax = diagrams.bifurcation_diagram(
        result, x="s0", y="solution_measure",
        coloring="stability", color_list=[STABLE_COLOR, UNSTABLE_COLOR],
    )
    ax.set_xlabel("s0")
    ax.set_ylabel("L2-norm (solution measure)")
    ax.set_title("enz: two-cell enzyme model")
    plt.show()


if __name__ == "__main__":
    main()
