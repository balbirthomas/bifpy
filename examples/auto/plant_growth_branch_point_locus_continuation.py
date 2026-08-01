"""Continuing the trivial solution of a size-structured plant-growth
model, finding a branch point where a nontrivial solution crosses it,
branch-switching there, then continuing that same branch point
directly as its own two-parameter locus in both directions - with
bifpy's Auto Python API (bifpy.auto).

This is a direct port of Auto-07p's own "sspg" demo (see
examples/auto/README.md for the full demo correspondence table) - same
model, boundary conditions, `JAC=1` analytic Jacobian, and settings as
the real demo's own sspg.f90/c.sspg, following its own sspg.auto run
structure exactly. The real demo's own header comment names this
"BPCONT for non-generic non-periodic BVP" - the same `ISW=2`/`ISW=3`
branch-point-locus technique branch_point_locus_continuation.py's own
apbp demo already establishes for an equilibrium, and
limit_cycle_branch_point_locus_continuation.py's own lcbp demo already
establishes for a periodic orbit, demonstrated here for a general
boundary value problem instead.

The model is:

    u1' = -u2
    u2' = -u1*u2 - m*u2

on [0, 1], with boundary conditions u1(1) = 0 and s*u1(0) - u2(0) = 0
(m and s are PAR(1)/PAR(2)).

u1 = u2 = 0 solves this exactly for any m - Run 1 continues this
trivial solution in m, finding one branch point (a nontrivial solution
crosses it at m ~= 3.92069). A standalone branch-switch there (Auto-07p's
own ISW=-1, five steps only, matching its own NMX=5) shows the
nontrivial family growing away from 0, without being restarted from
further - the real demo's own way of demonstrating the ordinary
branch-switch works here too, before moving on to the branch point's
own locus instead.

Run 2 restarts from that same branch point again (not from the
standalone branch-switch above), switching to branch-point-locus
continuation (`ISW=2`, a short "generating starting data" restart
first, matching bautin_fold_of_orbits_continuation.py's own two-stage
restart idiom - see its own docstring for why) with icu widened to a
genuine second free parameter (s, PAR(2)), then continues the branch
point's own locus in both directions from that seed.

Every value below matches the real installed Auto-07p (the auto-07p
Debian package) running sspg.auto unmodified.

Ends by plotting two panels with bifpy.diagrams.bifurcation_diagram,
the same layout branch_point_locus_continuation.py's own apbp demo
already establishes: the left panel shows Run 1's own crossing (m
against the solution measure) together with the standalone branch
switch's own five steps onto the nontrivial family, both colored by
type; the right panel shows Run 2's own locus (both directions) in
(m, s). sspg ships no plaut04.rc of its own, and its own real Auto-07p
workflow never merges these runs into one file either (sspg.auto's own
five separate sv(...) calls, inspected individually) - so there is no
single official view to match here, the same situation apbp's own
docstring already covers.

Run this example with:

    source .venv/bin/activate
    python examples/auto/plant_growth_branch_point_locus_continuation.py
"""

import matplotlib.pyplot as plt

from bifpy import auto, diagrams


def plant_growth_model(state, parameters):
    """The right-hand side of the size-structured plant-growth model,
    evaluated at the given state (containing u1, u2) and parameters
    (containing m, s, in that order - matching Auto-07p's own sspg
    demo).
    """
    u1, u2 = state[0], state[1]
    m = parameters[0]
    return [-u2, -u1 * u2 - m * u2]


def make_jac(icu):
    """Builds the plant_growth_model/jac pair's own analytic-derivative
    half for the given icu, matching sspg.f90's own DFDU/DFDP exactly.
    Only m's own icu column (if present) is ever nonzero - the
    equations never depend on s.
    """
    def jac(state, parameters):
        u1, u2 = state[0], state[1]
        m = parameters[0]
        d_equations_d_state = [[0.0, -1.0], [-u2, -u1 - m]]
        d_equations_d_icu = [
            [0.0 for _ in icu],
            [-u2 if index == 1 else 0.0 for index in icu],
        ]
        return d_equations_d_state, d_equations_d_icu
    return jac


def boundary_conditions(state_at_left, state_at_right, parameters):
    """u1(1) = 0 and s*u1(0) - u2(0) = 0 - matching Auto-07p's own
    sspg demo's own BCND.
    """
    s = parameters[1]
    return [state_at_right[0], s * state_at_left[0] - state_at_left[1]]


def make_bcnd_jac(icu):
    """boundary_conditions's own analytic derivative, matching
    sspg.f90's own DBC exactly - only s's own icu column (if present)
    is ever nonzero, since the boundary residual depends on s alone
    (not m).
    """
    def bcnd_jac(state_at_left, state_at_right, parameters):
        s = parameters[1]
        d_state_at_left = [[0.0, 0.0], [s, -1.0]]
        d_state_at_right = [[1.0, 0.0], [0.0, 0.0]]
        d_icu = [
            [0.0 for _ in icu],
            [state_at_left[0] if index == 2 else 0.0 for index in icu],
        ]
        return d_state_at_left, d_state_at_right, d_icu
    return bcnd_jac


def starting_point(state, parameters, normalized_time):
    """Sets bifpy's starting point: the trivial solution u1 = u2 = 0,
    at m = 1, s = 4 - exactly Auto-07p's own sspg demo's own STPNT.
    normalized_time is not used directly here (the trivial solution is
    the same, 0, everywhere on the domain).
    """
    parameters[0] = 1.0
    parameters[1] = 4.0
    state[0] = 0.0
    state[1] = 0.0


def print_points(points, columns):
    for point in points:
        if point.point_type.name == "REGULAR":
            continue
        parameter_values = "  ".join(f"{name}={point.parameters[index]:10.6f}" for name, index in columns)
        print(f"  {point.point_type.name:<15}  label={point.label:<3}  {parameter_values}  "
              f"max(u1,u2)=({point.state[0]:.6f}, {point.state[1]:.6f})")


def main():
    base = dict(
        ips=auto.IPS_GENERAL_BVP,  # continuing solutions of a general two-point boundary value problem
        ndim=2,                    # two state variables: u1, u2
        npar=2,                    # the model has two parameters: m, s
        nbc=2,                     # two boundary conditions: u1(1)=0, s*u1(0)-u2(0)=0
        nint=0,                    # no integral constraints
        ntst=100, ncol=4, iad=3,   # mesh discretization settings
        ilp=1,                     # detect folds (this branch has none, but harmless to ask)
        isp=2,                     # detect every kind of special point Auto-07p knows about, including branch points
        mxbf=0,                    # no automatic branch-switching - matches the real demo's own MXBF=0 exactly
        iads=1,                    # let Auto-07p adapt its step size automatically
        itmx=8, itnw=7, nwtn=5,    # Auto-07p's own Newton-iteration tuning constants
        jac=1,                     # use the analytic Jacobian above - matches the real demo's own JAC=1
        ds=0.01,                   # initial step size along the branch
        dsmin=1e-10, dsmax=0.1,    # allowed range for the (adapted) step size
        rl0=-1e300, rl1=1e300,     # no bound on m
        a0=-1e300, a1=1e300,       # no bound on the solution measure
        epsl=1e-8, epsu=1e-8, epss=1e-6,  # convergence tolerances
        iid=2,                     # write regular diagnostic output to fort.9
        iplt=0,                    # report the L2-norm as the solution measure (Auto-07p's own default)
    )

    print("Run 1: continuing the trivial solution in m...")
    settings_1 = dict(base, nmx=50, npr=10)
    icu_1 = [1]
    result_1 = auto.run(
        plant_growth_model, starting_point, settings_1, icu=icu_1,
        jac=make_jac(icu_1), bcnd=boundary_conditions, bcnd_jac=make_bcnd_jac(icu_1),
    )
    print_points(result_1.branches[0].points, [("m", 0)])
    branch_point = next(p for p in result_1.branches[0].points if p.point_type == auto.PointType.BRANCH_POINT)
    print(f"  -> branch point at m = {branch_point.parameters[0]:.6f}\n")

    print("Run 1 (branch switch): five steps onto the nontrivial family...")
    settings_1sw = dict(settings_1, nmx=5, npr=1)
    result_1sw = auto.restart(
        plant_growth_model, settings_1sw, icu=icu_1, restart_point=branch_point,
        isw=-1, jac=make_jac(icu_1), bcnd=boundary_conditions, bcnd_jac=make_bcnd_jac(icu_1),
    )
    print_points(result_1sw.branches[0].points, [("m", 0)])

    print("\nRun 2: switching to branch-point-locus continuation (m and s free)...")
    icu_2 = [1, 2]
    settings_2 = dict(base, nmx=50, npr=10)
    starting_data_2 = auto.restart(
        plant_growth_model, settings_2, icu=icu_2, restart_point=branch_point,
        isw=auto.ISW_SPECIAL_POINT_LOCUS, jac=make_jac(icu_2), bcnd=boundary_conditions,
        bcnd_jac=make_bcnd_jac(icu_2),
    )
    seed_2 = starting_data_2.branches[0].points[-1]

    print("  forward:")
    forward_2 = auto.restart(
        plant_growth_model, settings_2, icu=icu_2, restart_point=seed_2,
        isw=auto.ISW_SPECIAL_POINT_LOCUS, jac=make_jac(icu_2), bcnd=boundary_conditions,
        bcnd_jac=make_bcnd_jac(icu_2),
    )
    print_points(forward_2.branches[0].points, [("m", 0), ("s", 1)])

    print("  backward:")
    settings_2bw = dict(settings_2, ds=-settings_2["ds"])
    backward_2 = auto.restart(
        plant_growth_model, settings_2bw, icu=icu_2, restart_point=seed_2,
        isw=auto.ISW_SPECIAL_POINT_LOCUS, jac=make_jac(icu_2), bcnd=boundary_conditions,
        bcnd_jac=make_bcnd_jac(icu_2),
    )
    print_points(backward_2.branches[0].points, [("m", 0), ("s", 1)])

    fig, (crossing_axes, locus_axes) = plt.subplots(1, 2, figsize=(14, 7))
    diagrams.bifurcation_diagram(result_1, x=0, y="solution_measure", ax=crossing_axes, coloring="type")
    diagrams.bifurcation_diagram(
        result_1sw, x=0, y="solution_measure", ax=crossing_axes, coloring="type", legend=False,
    )
    crossing_axes.set_xlabel("m")
    crossing_axes.set_title("Run 1: trivial solution and its own branch switch")

    locus = list(forward_2.branches) + list(backward_2.branches)
    diagrams.bifurcation_diagram(locus, x=0, y=1, ax=locus_axes, coloring=None, color_list=["#0072B2"])
    locus_axes.set_xlabel("m")
    locus_axes.set_ylabel("s")
    locus_axes.set_title("Run 2: the branch point's own locus")

    fig.suptitle("sspg: size-structured plant-growth model")
    plt.show()


if __name__ == "__main__":
    main()
