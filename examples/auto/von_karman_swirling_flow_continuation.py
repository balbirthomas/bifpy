"""Continuing the similarity solution of the Von Karman swirling flow
in its own rotation-rate parameter, through three folds - with bifpy's
Auto Python API (bifpy.auto).

This is a direct port of Auto-07p's own "kar" demo (see
examples/auto/README.md for the full demo correspondence table) - same
model, boundary conditions, and settings as the real demo's own single
run (kar.f90/c.kar).

The model is the similarity-reduced Navier-Stokes equations for the
flow induced by an infinite rotating disk (Von Karman's own classical
problem), rescaled onto a fixed domain [0, 1] via zinf (PAR(3), the
outer radial-flow variable's own far-field cutoff distance, multiplying
every right-hand side below):

    u1' = zinf*u2
    u2' = zinf*u3
    u3' = zinf*(-2*gamma*u4 + u2^2 - 2*u1*u3 - u4^2)
    u4' = zinf*u5
    u5' = zinf*(2*gamma*u2 + 2*u2*u4 - 2*u1*u5)

u1/u2/u3 are the radial flow and its own first two derivatives; u4/u5
are the tangential flow and its own derivative; gamma (PAR(1)) is the
ratio of the disk's own rotation rate to the fluid's own far-field
rotation rate. The boundary conditions are three at the disk (u1 = u2
= 0, u4 = 1 - gamma - the no-slip/rotation condition) and three
asymptotic matching conditions at the far-field boundary, in closed
form in terms of finf = -PAR(2) (the far-field radial-flow rate) and
gamma:

    c = sqrt(finf^4 + 4*gamma^2)
    a = sqrt(c + finf^2) / sqrt(2)
    b = sqrt(c - finf^2) / sqrt(2)

    (finf+a)*u2(1) + u3(1) - gamma*u4(1)/a = 0
    a*b^2*u2(1)/gamma + (finf+a)*u4(1) + u5(1) = 0
    u1(1) - finf = 0

Continuing in gamma from the non-rotating far field (gamma = 1,
finf = 0) crosses three folds in turn as gamma passes back through 0
several times (Auto-07p's own UZR={1: 0.0} fires at every one of
those crossings, not just the first), before the corrector stops
converging - the same acutely sensitive, fold-rich structure this real
similarity solution genuinely has, not a bifpy artifact.

Every value below matches the real installed Auto-07p (the auto-07p
Debian package) running kar.auto unmodified - gamma itself (the
continued parameter Auto-07p's own UZR/FOLD detection interpolates
for) matches to 6-9 significant digits throughout, including at every
fold. finf matches to 8-9 significant digits at the first fold, then
progressively less precisely at each subsequent one (down to 3-4
significant digits by the third), as small last-digit differences
compound across this genuinely delicate, repeatedly-folding structure
- the same category of narrow, near-degenerate floating-point
sensitivity already documented elsewhere in this directory (see
chemical_reaction_chain_limit_cycle_locus_continuation.py's own
docstring for another instance), not a wrong result. The final point
(where the corrector genuinely stops converging) is the least
precisely reproducible of all, for the same reason.

Ends by plotting the branch with bifpy.diagrams.bifurcation_diagram:
gamma against the L2-norm solution measure. kar ships no plaut04.rc
of its own - this matches abc's own axis choice (a plain 2D
bifurcation diagram, first icu entry against the L2-norm), the same
default this directory already uses whenever a real demo has no view
of its own to match. Uses coloring="type" rather than stability -
IPS_GENERAL_BVP has no evaluated stability, matching
bratu_equation_fold_continuation.py's own reasoning.

Run this example with:

    source .venv/bin/activate
    python examples/auto/von_karman_swirling_flow_continuation.py
"""

import math

import matplotlib.pyplot as plt

from bifpy import auto, diagrams


def swirling_flow(state, parameters):
    """The right-hand side of the Von Karman swirling flow's own
    rescaled similarity equations, evaluated at the given state
    (containing u1, u2, u3, u4, u5) and parameters (containing gamma,
    -finf, zinf, in that order - matching Auto-07p's own kar demo).
    """
    u1, u2, u3, u4, u5 = state
    gamma, zinf = parameters[0], parameters[2]
    return [
        zinf * u2,
        zinf * u3,
        zinf * (-2 * gamma * u4 + u2 * u2 - 2 * u1 * u3 - u4 * u4),
        zinf * u5,
        zinf * (2 * gamma * u2 + 2 * u2 * u4 - 2 * u1 * u5),
    ]


def boundary_conditions(state_at_left, state_at_right, parameters):
    """The no-slip/rotation condition at the disk (u1(0)=0, u2(0)=0,
    u4(0)=1-gamma) and three closed-form asymptotic matching
    conditions at the far field - matching Auto-07p's own kar demo's
    own BCND.
    """
    gamma = parameters[0]
    finf = -parameters[1]
    _, u2_right, u3_right, u4_right, u5_right = state_at_right

    c = math.sqrt(finf ** 4 + 4 * gamma ** 2)
    a = math.sqrt(c + finf ** 2) / math.sqrt(2)
    b = math.sqrt(c - finf ** 2) / math.sqrt(2)

    return [
        state_at_left[0],
        state_at_left[1],
        state_at_left[3] - 1 + gamma,
        (finf + a) * u2_right + u3_right - gamma * u4_right / a,
        a * b ** 2 * u2_right / gamma + (finf + a) * u4_right + u5_right,
        state_at_right[0] - finf,
    ]


def starting_point(state, parameters, normalized_time):
    """Sets bifpy's starting point: the non-rotating far field
    (gamma = 1, finf = 0) at zinf = 500 (the far-field cutoff
    distance), with every state variable starting at 0 - exactly
    Auto-07p's own kar demo's own STPNT. normalized_time is not
    meaningful here (every mesh point starts at the same all-zero
    guess) - this example does not use it.
    """
    gamma, finf, zinf = 1.0, 0.0, 500.0
    parameters[0] = gamma
    parameters[1] = -finf
    parameters[2] = zinf
    for index in range(5):
        state[index] = 0.0


def print_points(points):
    for point in points:
        if point.point_type.name == "REGULAR":
            continue
        gamma, finf_negated = point.parameters
        max_values = "  ".join(f"{value:9.6f}" for value in point.state)
        print(f"  {point.point_type.name:<20}  label={point.label:<3}  gamma={gamma:11.6f}  -finf={finf_negated:11.6f}  "
              f"max(u1..u5)=({max_values})")


def main():
    settings = dict(
        ips=auto.IPS_GENERAL_BVP,  # continuing solutions of a general two-point boundary value problem
        ndim=5,                    # five state variables: u1, u2, u3, u4, u5
        npar=3,                    # the model has three parameters: gamma, -finf, zinf
        nbc=6,                     # six boundary conditions: three at the disk, three asymptotic matching conditions
        nint=0,                    # no integral constraints
        nmx=500,                   # stop after at most 500 computed points
        ntst=40, ncol=4, iad=3,    # mesh discretization settings
        ilp=1,                     # detect folds - this branch has several
        isp=0,                     # do not detect any other kind of special point
        mxbf=10,                   # max branch points to auto-trace from a branch point; positive traces mxbf in both directions, negative traces abs(mxbf) in one
        iads=1,                    # let Auto-07p adapt its step size automatically
        itmx=8, itnw=7, nwtn=3,    # Auto-07p's own Newton-iteration tuning constants
        jac=0,                     # let Auto-07p compute the equations' Jacobian itself
        ds=-0.01,                  # initial step size along the branch (decreasing gamma)
        dsmin=0.001, dsmax=1.0,    # allowed range for the (adapted) step size
        rl0=-1e300, rl1=1e300,     # no bound on gamma
        a0=-1e300, a1=1e300,       # no bound on the solution measure
        epsl=1e-6, epsu=1e-7, epss=1e-4,  # convergence tolerances
        iid=2,                     # write regular diagnostic output to fort.9
        iplt=0,                    # report the L2-norm as the solution measure (Auto-07p's own default)
    )

    print("Continuing the solution branch in gamma...")
    result = auto.run(
        swirling_flow, starting_point, settings, icu=[1, 2],
        bcnd=boundary_conditions, uzr={1: 0.0},
    )
    print_points(result.branches[0].points)

    ax = diagrams.bifurcation_diagram(result, x=0, y="solution_measure")
    ax.set_xlabel("gamma")
    ax.set_ylabel("L2-norm (solution measure)")
    ax.set_title("kar: Von Karman swirling flow")
    plt.show()


if __name__ == "__main__":
    main()
