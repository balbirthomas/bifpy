"""Continuing fixed points of a two-dimensional map, branch-switching
explicitly at successive period-doubling bifurcations to follow the
period-1 -> period-2 -> period-4 cascade, and separately continuing
the period-1 -> period-2 threshold itself as a locus in two
parameters - with bifpy's Auto Python API (bifpy.auto).

This is a direct port of Auto-07p's own "dd2" demo (see
examples/auto/README.md for the full demo correspondence table) - same
model, parameter names/order, continuation settings, and JAC=1 analytic
Jacobian (make_jac below) as the real demo's own dd2.f90/c.dd2/c.dd2.2.
It also uses c.dd2's own parnames/unames AUTO-constants (p1/p2 and
u1/u2 - p3 has no registered name, matching the real demo's own c.dd2
exactly), so icu and every named parameter/state value below is
addressed by name. dd2.f90's own DFDP only ever supplies derivatives
for PAR(1)/PAR(2) (p3 is never one of icu's own entries in any run
below either, so this is complete, not an omission - see
bifpy.auto._worker's own module docstring for why a derivative
callback only ever needs to cover icu's own entries).

Unlike logistic_map_period_doubling.py (where Auto-07p's own automatic
branch-switching machinery finds the period-doubling route to chaos
within a *single* run call, by following the model's own
transcritical bifurcation onto a new family automatically), this
example switches onto each successive period-doubled family
*explicitly*, the same restart/ISW=-1 technique
hopf_branch_switching.py already establishes for a Hopf point - just
at a PERIOD_DOUBLING point instead of a HOPF_BIFURCATION one, and for
IPS_MAP instead of IPS_EQUILIBRIUM.

The model is a two-dimensional map (a logistic-map species, u1,
weakly coupled to a second, linearly-decaying one, u2):

    u1^(k+1) = p1*u1^(k)*(1 - u1^(k)) - p2*u1^(k)*u2^(k)
    u2^(k+1) = (1 - p3)*u2^(k) + p2*u1^(k)*u2^(k)

Setting u2 = 0 makes u1's own equation reduce to exactly
logistic_map_period_doubling.py's own model (u1^(k+1) = p1*u1*(1-u1)),
so the u2 = 0 line is itself a genuine, invariant sub-family, with the
same p1 = 1 (transcritical) and p1 = 3 (period-doubling) thresholds as
that simpler example - this example's own first run below rediscovers
both exactly, plus a second branch point at p1 = 2 where a genuinely
2-dimensional family (u2 != 0) branches off.

**How Auto-07p represents a period-doubled orbit.** A period-k orbit
of a map is not represented by doubling the state dimension (unlike a
Hopf-to-periodic-orbit branch switch, where the target problem is
genuinely a different kind of object - a whole periodic orbit's mesh,
not a single point). Instead, Auto-07p keeps the same state dimension
and internally reapplies the model's own func k times in a row before
subtracting u (an internal counter, not part of this model's own three
parameters, tracks k) - so a period-k orbit is represented by a single
one of its own k points, satisfying func^(k)(u) = u; the rest of the
cycle is recovered by applying func to it repeatedly, exactly as
verified numerically below. This is why every restart
call in this example still uses ndim=2 and icu=["p1"], never a larger
state - the branch switch itself, not any explicit dimension change,
is what moves onto the next period-doubled family.

Ends by plotting Runs 1, 3 and 4 together with bifpy.diagrams.bifurcation_diagram:
p1 against the L2-norm solution measure, colored by stability
(coloring="stability" - STABLE_COLOR/UNSTABLE_COLOR below approximate
PLAUT04's own blue/red). dd2 ships no plaut04.rc of its own - this
matches abc's own (a plain 2D bifurcation diagram, its first icu entry
against the L2-norm, stability-colored), the same default this
directory already uses whenever a real demo has no view of its own to
match; it also matches the real demo's own dd2.auto exactly in which
runs share a single saved file (Run 1 saved as "dd2", Runs 3 and 4
each appended to it - matching this plot's own three overlaid calls),
leaving Run 2's own period-doubling locus (saved separately, as "pd",
since it is a curve in two parameters rather than a branch in one) out
of this particular plot, exactly as the real demo's own file layout
does.

Run this example with:

    source .venv/bin/activate
    python examples/auto/two_dimensional_map_period_doubling_cascade.py
"""

import matplotlib.pyplot as plt
import numpy

from bifpy import auto, diagrams

# PLAUT04's own default stable/unstable colors (see chemical_reaction_chain_hopf_continuation.py's own docstring)
STABLE_COLOR = "#012169"
UNSTABLE_COLOR = "#C8102E"

UZSTOP = {"p1": [0.0, 5.0]}  # Auto-07p's own c.dd2 UZSTOP bound on p1, reused for every run

# Matches the real demo's own c.dd2: parnames = {1:"p1", 2:"p2"},
# unames = {1:"u1", 2:"u2"} (p3 has no registered name there either).
PARNAMES = {1: "p1", 2: "p2"}
UNAMES = {1: "u1", 2: "u2"}


def coupled_map(state, parameters):
    """The map's next iterate, (u1^(k+1), u2^(k+1)), evaluated at the
    given state (containing u1^(k), u2^(k)) and parameters (containing
    p1, p2, p3, in that order - matching Auto-07p's own dd2 demo) -
    returned directly, not as a residual (see
    logistic_map_period_doubling.py's own docstring for why that is
    still correct for IPS_MAP).
    """
    u1, u2 = state[0], state[1]
    p1, p2, p3 = parameters[0], parameters[1], parameters[2]
    return [
        p1 * u1 * (1 - u1) - p2 * u1 * u2,
        (1 - p3) * u2 + p2 * u1 * u2,
    ]


def make_jac(icu):
    """Builds the coupled_map/jac pair's own analytic-derivative half
    for the given icu (resolved, 1-based indices - 1 for p1, 2 for
    p2), matching dd2.f90's own DFDU/DFDP exactly - matches the real
    demo's own JAC=1. icu here is never p3 (index 3) in any run below
    - see this module's own docstring for why that is complete, not an
    omission.
    """
    def jac(state, parameters):
        u1, u2 = state[0], state[1]
        p1, p2, p3 = parameters[0], parameters[1], parameters[2]
        d_equations_d_state = [
            [p1 * (1 - 2 * u1) - p2 * u2, -p2 * u1],
            [p2 * u2, 1.0 - p3 + p2 * u1],
        ]
        column_by_index = {
            1: (u1 * (1 - u1), 0.0),
            2: (-u1 * u2, u1 * u2),
        }
        d_equations_d_icu = [
            [column_by_index[index][row] for index in icu]
            for row in range(2)
        ]
        return d_equations_d_state, d_equations_d_icu
    return jac


def starting_point(state, parameters, normalized_time):
    """Sets bifpy's starting point: the origin, at p1 = 0 (p2, p3
    fixed at their classic values) - exactly Auto-07p's own dd2 demo's
    own STPNT. p2 and p3 are each stored as their own nearest single-
    precision value widened back to double, matching dd2.f90's own
    real STPNT exactly: its literals "0.2" and "0.1" have no D0
    suffix, so gfortran evaluates them as default REAL (32-bit) before
    ever assigning into the DOUBLE PRECISION PAR array - p3 is never
    itself continued in any of this demo's four runs, so this few-
    significant-digit difference from its own "true" double-precision
    value persists throughout (p2 does become free in Run 2, so only
    its own starting value here is affected). normalized_time is not
    meaningful for a fixed point (see logistic_map_period_doubling.py's
    own starting_point) and is not used here.
    """
    parameters[0] = 0.0
    parameters[1] = float(numpy.float32(0.2))
    parameters[2] = float(numpy.float32(0.1))
    state[0] = 0.0
    state[1] = 0.0


def base_settings():
    """The AUTO-constants common to every run below, matching
    Auto-07p's own c.dd2 exactly (NICU/ISW/DS are set individually per
    run in main()) - including its own A1 = 5.0 (an upper bound on the
    solution measure, not just on p1 itself; see UZSTOP's own [0, 5]
    range above for the latter).
    """
    return dict(
        ips=auto.IPS_MAP,
        ndim=2,                    # two state variables: u1, u2
        npar=3,                    # the model has three parameters: p1, p2, p3
        nmx=100,                   # stop after at most 100 computed points (per run)
        ntst=10, ncol=4, iad=3,    # unused for a map; Auto-07p's own defaults
        ilp=0,                     # this model's own bifurcations are all branch/period-doubling points, not folds
        isp=1,                     # detect ordinary special points, including period-doubling
        mxbf=10,                   # max branch points to auto-trace from a branch point; positive traces mxbf in both directions, negative traces abs(mxbf) in one
        iads=1,                    # let Auto-07p adapt its step size automatically
        itmx=8, itnw=5, nwtn=3,    # Auto-07p's own Newton-iteration tuning constants
        jac=1,                     # use the analytic Jacobian above (make_jac) - matches the real demo's own JAC=1
        ds=0.02,                   # initial step size along the branch
        dsmin=0.01, dsmax=0.1,     # allowed range for the (adapted) step size
        rl0=-1e300, rl1=1e300,     # no bound beyond uzstop
        a0=-1e300, a1=5.0,         # upper bound on the solution measure (Auto-07p's own A1)
        epsl=1e-6, epsu=1e-6, epss=1e-4,  # convergence tolerances
        iid=2,                     # write regular diagnostic output to fort.9
        iplt=0,                    # report the L2-norm as the solution measure (Auto-07p's own default)
    )


def print_cycle(state, parameters, iterations):
    """Prints the full period-k cycle a single representative point
    (state) belongs to, by repeatedly applying coupled_map to it -
    the direct numerical demonstration that Auto-07p's own single-
    point representation (see this module's own docstring) really
    does close up after `iterations` applications.
    """
    point = list(state)
    print(f"    u1={point[0]:.6f}  u2={point[1]:.6f}  (iteration 0)")
    for step in range(1, iterations + 1):
        point = coupled_map(point, parameters)
        print(f"    u1={point[0]:.6f}  u2={point[1]:.6f}  (iteration {step})")


def main():
    base = base_settings()

    # --- Run 1: fixed point solution branches for p1 ----------------
    print("Run 1: continuing in p1 (p2, p3 fixed at their classic values)...")
    settings_1 = dict(base)
    run_1 = auto.run(
        coupled_map, starting_point, settings_1, icu=["p1"], uzstop=UZSTOP,
        jac=make_jac([1]), parnames=PARNAMES, unames=UNAMES,
    )
    all_points_1 = [point for branch in run_1.branches for point in branch.points]
    for point in all_points_1:
        if point.point_type.name != "REGULAR":
            print(f"  {point.point_type.name:<22} p1={point.parameters['p1']:10.6f}  "
                  f"u1={point.state['u1']:10.6f}  u2={point.state['u2']:10.6f}")
    period_doubling_1 = next(
        point for point in all_points_1 if point.point_type == auto.PointType.PERIOD_DOUBLING
    )
    print(f"  -> period-doubling at p1 = {period_doubling_1.parameters['p1']:.6f} (exact: 3, matching "
          f"logistic_map_period_doubling.py's own mu=3 result along this model's own u2=0 sub-family)\n")

    # --- Run 2: the period-doubling locus in two parameters ---------
    print("Run 2: restarting from the period-doubling point, p1 and p2 both free (locus continuation)...")
    settings_2 = dict(base)
    locus = auto.restart(
        coupled_map, settings_2, icu=["p1", "p2"], restart_point=period_doubling_1, uzstop=UZSTOP,
        jac=make_jac([1, 2]), parnames=PARNAMES, unames=UNAMES,
    )
    points_2 = locus.branches[0].points
    print(f"  Computed {len(points_2)} points; p1 stays pinned at 3 throughout "
          f"(this model's own period-doubling condition does not depend on p2):")
    print(f"  {'p1':>10}  {'p2':>10}")
    for point in list(points_2[::20]) + [points_2[-1]]:
        print(f"  {point.parameters['p1']:10.6f}  {point.parameters['p2']:10.6f}")
    print()

    # --- Run 3: branch-switch onto the period-2 family ---------------
    print("Run 3: branch-switching (ISW=-1) from the period-doubling point onto the period-2 family...")
    settings_3 = dict(base)
    period_2 = auto.restart(
        coupled_map, settings_3, icu=["p1"], restart_point=period_doubling_1, isw=-1, uzstop=UZSTOP,
        jac=make_jac([1]), parnames=PARNAMES, unames=UNAMES,
    )
    points_3 = period_2.branches[0].points
    for point in points_3:
        if point.point_type.name != "REGULAR":
            print(f"  {point.point_type.name:<22} p1={point.parameters['p1']:10.6f}  "
                  f"u1={point.state['u1']:10.6f}  u2={point.state['u2']:10.6f}")
    period_doubling_2 = next(
        point for point in points_3 if point.point_type == auto.PointType.PERIOD_DOUBLING
    )
    print(f"  -> a second period-doubling (period-2 -> period-4) at "
          f"p1 = {period_doubling_2.parameters['p1']:.6f}")
    print("  The period-doubling point just found is one point of the genuine period-2 cycle:")
    print_cycle(period_doubling_2.state, period_doubling_2.all_parameters, iterations=2)
    print()

    # --- Run 4: branch-switch again, onto the period-4 family --------
    print("Run 4: branch-switching (ISW=-1) again, from that point onto the period-4 family...")
    settings_4 = dict(base)
    period_4 = auto.restart(
        coupled_map, settings_4, icu=["p1"], restart_point=period_doubling_2, isw=-1, uzstop=UZSTOP,
        jac=make_jac([1]), parnames=PARNAMES, unames=UNAMES,
    )
    points_4 = period_4.branches[0].points
    for point in points_4:
        if point.point_type.name != "REGULAR":
            print(f"  {point.point_type.name:<22} p1={point.parameters['p1']:10.6f}  "
                  f"u1={point.state['u1']:10.6f}  u2={point.state['u2']:10.6f}")
    user_specified = next(
        point for point in points_4 if point.point_type == auto.PointType.USER_SPECIFIED_VALUE
    )
    print("  This branch's own final point is one point of the genuine period-4 cycle:")
    print_cycle(user_specified.state, user_specified.all_parameters, iterations=4)

    ax = diagrams.bifurcation_diagram(
        run_1, x="p1", y="solution_measure",
        coloring="stability", color_list=[STABLE_COLOR, UNSTABLE_COLOR],
    )
    for run in (period_2, period_4):
        diagrams.bifurcation_diagram(
            run, x="p1", y="solution_measure", ax=ax,
            coloring="stability", color_list=[STABLE_COLOR, UNSTABLE_COLOR], legend=False,
        )
    ax.set_xlabel("p1")
    ax.set_ylabel("L2-norm (solution measure)")
    ax.set_title("dd2: two-dimensional map period-doubling cascade")
    plt.show()


if __name__ == "__main__":
    main()
