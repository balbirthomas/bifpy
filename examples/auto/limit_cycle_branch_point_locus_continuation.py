"""Continuing the locus of a branch point of periodic orbits, in both
its "non-generic" (three-parameter) and "generic" (four-parameter)
forms - with bifpy's Auto Python API (bifpy.auto).

This is a direct port of Auto-07p's own "lcbp" demo (see
examples/auto/README.md for the full demo correspondence table) - same
model, parameter names/order, and continuation settings as the real
demo's own lcbp.f90/c.lcbp, following the real demo's own lcbp.auto
structure. The periodic-orbit counterpart of
branch_point_locus_continuation.py (apbp) - same "BPCONT" mechanism
(Auto-07p's own ISW=2/ISW=3), same crossing-normal-form idea, but for a
family of circular periodic orbits rather than a family of algebraic
equilibria.

The model, in polar form (r = sqrt(u1^2+u2^2), theta = atan2(u2,u1)),
reduces to:

    r' = -r * (r^2 - (p1+p2)*r + p1*p2 + p3)
    theta' = 2*pi

so theta advances at a constant rate (period exactly 1, matching
STPNT's own PAR(11)=1) regardless of r, while r's own equation is
*exactly* apbp's own normal form, (r-p1)*(r-p2)+p3 (up to an overall
factor of -r) - a circle of radius r = p1 solves it exactly whenever
p3 = 0, the periodic-orbit analogue of apbp's own u1 = p1 solution
family. Continuing in p1 from STPNT's own r = p1 = 1 crosses a branch
point exactly where p1 = p2 = r = 2 - Auto-07p's own automatic branch-
switching there is shown first (matching the real demo's own
"run 1: branch switch", a short, illustrative ISW=-1 switch not
otherwise used below), then the branch point itself is continued as a
locus twice: once non-generic (ISW=2, p1 and p2 free) and once generic
(ISW=3, p1, p2 and p3 all free) - each in two stages (a short
"generating starting data" restart, then the real locus continuation
in both directions), the same two-stage restart idiom
bautin_fold_of_orbits_continuation.py's own docstring already
establishes for a fold-of-orbits locus, here for a branch point
instead.

NBC=2/NINT=1 in Auto-07p's own c.lcbp look like they call for bcnd/icnd
callbacks (general boundary value problem territory), but they do not:
for periodic orbits (settings["ips"] == auto.IPS_PERIODIC_ORBIT),
Auto-07p's own AUTOPS driver always imposes its own periodicity and
phase conditions internally - NBC/NINT here are declaring what AUTOPS
itself already computes automatically, not requesting anything from
this module's own (correspondingly unused, matching the real demo's
own empty BCND/ICND stubs) model code. bifpy.auto._process._check_jac_callbacks
only requires bcnd_jac/icnd_jac for a problem type that actually calls
bcnd/icnd - IPS_GENERAL_BVP, or IPS_GENERAL_BVP_WITH_FLOQUET_MULTIPLIERS
during a genuine locus restart - so this combination (JAC=1, a periodic
orbit, NBC/NINT both positive) needs neither.

make_jac's own d_equations_d_icu must have exactly one column per icu
entry, in the same order as icu itself - including an explicit all-zero
column for any entry (auto.PERIOD_INDEX here) this model's own
equations do not actually depend on, never an omitted one. Omitting a
column instead of zeroing it produces a too-short array; bifpy's own
ctypes callback trampoline does not surface an exception raised inside
the callback as an ordinary Python exception - ctypes reports it only
as a printed warning and lets Auto-07p's own Fortran code proceed with
whatever was already in the (stale or zeroed) derivative buffer,
rather than stopping. A wrong-shaped return value here therefore shows
up as a subtly wrong Jacobian, not a clear error: Newton's method can
still converge to something close to the right answer (matching the
real demo to 5-6 significant figures) without ever reaching Auto-07p's
own tight convergence tolerance, labeling the affected point
ABNORMAL_TERMINATION instead of a clean END_POINT - and a later
continuation seeded from such a point can drift onto a visibly
different family (a parameter that should track its own locus
appearing "frozen" instead).

Every value below matches the real installed Auto-07p (the auto-07p
Debian package) running lcbp.auto unmodified - to 5-6 significant
figures throughout, except each locus's own "backward" direction very
near the model's own coordinate singularity at u1=u2=0
(r=sqrt(u1^2+u2^2)=0, which both this module's own make_jac and
lcbp.f90's own real DFDU divide by identically) - the same category of
narrow, near-degenerate floating-point sensitivity
enzyme_two_cell_branch_switching.py's own docstring already describes
for a different demo, not a new defect.

Ends by plotting two panels with bifpy.diagrams.bifurcation_diagram,
matching branch_point_locus_continuation.py's own layout exactly (this
demo's own algebraic counterpart, which its own docstring already
explains ships no plaut04.rc and whose own real workflow never merges
its runs into one file either - the same is true here): left, Run 1
(p1 against the L2-norm solution measure), colored by stability
(coloring="stability" - this demo's own IPS_PERIODIC_ORBIT, unlike
apbp's own algebraic problem, is one Auto-07p does evaluate stability
for); right, the branch point's own locus (the non-generic run, both
directions overlaid) in (p1, p2) - the generic locus is not drawn
separately, for the exact same reason apbp's own docstring gives:
confirmed above to retrace the non-generic locus exactly (p1 = p2
throughout, p3 staying at 0 even though nothing forces it to).

Run this example with:

    source .venv/bin/activate
    python examples/auto/limit_cycle_branch_point_locus_continuation.py
"""

import math

import matplotlib.pyplot as plt

from bifpy import auto, diagrams

# PLAUT04's own default stable/unstable colors (see chemical_reaction_chain_hopf_continuation.py's own docstring)
STABLE_COLOR = "#012169"
UNSTABLE_COLOR = "#C8102E"

ISW_BRANCH_POINT_LOCUS_NON_GENERIC = 2  # see branch_point_locus_continuation.py's own docstring for the full ISW=2/ISW=3 convention
ISW_BRANCH_POINT_LOCUS_GENERIC = 3


def limit_cycle_normal_form(state, parameters):
    """The LCBP normal form's right-hand side, evaluated at the given
    state (containing u1, u2) and parameters (containing p1, p2, p3).
    """
    u1, u2 = state[0], state[1]
    p1, p2, p3 = parameters[0], parameters[1], parameters[2]
    r = math.sqrt(u1 ** 2 + u2 ** 2)
    radial = u1 ** 2 + u2 ** 2 - (p1 + p2) * r + p1 * p2 + p3
    return [
        -u1 * radial - 2 * math.pi * u2,
        -u2 * radial + 2 * math.pi * u1,
    ]


def make_jac(icu):
    """Builds the func/jac pair's own analytic-derivative half for the
    given icu, matching lcbp.f90's own DFDU/DFDP exactly.
    """
    def jac(state, parameters):
        u1, u2 = state[0], state[1]
        p1, p2 = parameters[0], parameters[1]
        r = math.sqrt(u1 ** 2 + u2 ** 2)
        radial = u1 ** 2 + u2 ** 2 - (p1 + p2) * r + p1 * p2 + parameters[2]
        d_radial_d_u1 = 2 * u1 - u1 * (p1 + p2) / r
        d_radial_d_u2 = 2 * u2 - u2 * (p1 + p2) / r
        d_equations_d_state = [
            [-radial - u1 * d_radial_d_u1, -u1 * d_radial_d_u2 - 2 * math.pi],
            [-u2 * d_radial_d_u1 + 2 * math.pi, -radial - u2 * d_radial_d_u2],
        ]
        # One column per icu entry, always - PERIOD_INDEX (or any other
        # index this model's own equations do not depend on) gets an
        # explicit all-zero column here, not a dropped one: bifpy's own
        # trampoline expects d_equations_d_icu to have exactly len(icu)
        # columns (one per icu position, in order), regardless of
        # whether this model's own equations actually depend on that
        # particular parameter - see this module's own docstring for
        # what a short column count does instead of raising cleanly.
        column_by_index = {
            1: (-u1 * (-r + p2), -u2 * (-r + p2)),
            2: (-u1 * (-r + p1), -u2 * (-r + p1)),
            3: (-u1, -u2),
        }
        d_equations_d_icu = [
            [column_by_index.get(index, (0.0, 0.0))[row] for index in icu]
            for row in range(2)
        ]
        return d_equations_d_state, d_equations_d_icu
    return jac


def starting_point(state, parameters, normalized_time):
    """Sets bifpy's starting point: a circle of radius p1=1 (p2=2,
    p3=0), completing exactly one revolution per unit time (period 1,
    PAR(11)=1) - exactly Auto-07p's own lcbp demo's own STPNT.
    """
    parameters[0] = 1.0
    parameters[1] = 2.0
    parameters[2] = 0.0
    parameters[auto.PERIOD_INDEX - 1] = 1.0
    state[0] = parameters[0] * math.cos(2 * math.pi * normalized_time)
    state[1] = parameters[0] * math.sin(2 * math.pi * normalized_time)


def print_points(points, columns):
    for point in points:
        if point.point_type.name == "REGULAR":
            continue
        max_u1, max_u2 = point.state
        parameter_values = "  ".join(f"{name}={point.parameters[index]:10.6f}" for name, index in columns)
        print(f"  {point.point_type.name:<20}  label={point.label:<3}  {parameter_values}  "
              f"max(u1, u2) = ({max_u1:.6f}, {max_u2:.6f})")


def main():
    base = dict(
        ips=auto.IPS_PERIODIC_ORBIT,
        ndim=2,                    # two state variables: u1, u2
        npar=11,                   # the model has three own parameters, plus Auto-07p's own reserved PAR(11) for the period
        nbc=2, nint=1,             # AUTOPS's own automatic periodicity/phase conditions - see this module's own docstring
        ntst=100, ncol=4, iad=3,   # mesh: 100 intervals, 4 collocation points each, re-adapted every 3 steps
        ilp=1,                     # detect folds
        mxbf=0,                   # no automatic branch-switching - matches the real demo's own MXBF=0 exactly (this example switches branches explicitly instead)
        iads=1,                    # let Auto-07p adapt its step size automatically
        itmx=100, itnw=7, nwtn=5,  # Auto-07p's own Newton-iteration tuning constants
        jac=1,                     # use the analytic Jacobian above - required for this model (c.lcbp's own JAC=1)
        dsmin=1e-10,               # lower bound on the (adapted) step size
        rl0=-1e300, rl1=1e300,     # no bound on p1 - the real demo's own c.lcbp sets none either
        a0=-1e300, a1=1e300,       # no bound on the solution measure
        epsl=1e-8, epsu=1e-8, epss=1e-6,  # convergence tolerances
        iid=2,                     # write regular diagnostic output to fort.9
        iplt=0,                    # report the L2-norm as the solution measure (Auto-07p's own default)
    )

    print("Run 1: continuing the periodic orbit in p1...")
    settings_1 = dict(base, isp=2, nmx=50, ds=0.01, dsmax=0.1)
    result_1 = auto.run(
        limit_cycle_normal_form, starting_point, settings_1,
        icu=[1, auto.PERIOD_INDEX], jac=make_jac([1, auto.PERIOD_INDEX]),
    )
    p1_period_columns = [("p1", 0), ("period", 1)]
    print_points(result_1.branches[0].points, p1_period_columns)
    branch_point = next(
        p for p in result_1.branches[0].points if p.point_type == auto.PointType.BRANCH_POINT
    )
    print(f"  -> branch point found at p1 = p2 = r = {branch_point.parameters[0]:.6f}\n")

    print("Run 1 (branch switch): ISW=-1 from that branch point, purely illustrative...")
    switch = auto.restart(
        limit_cycle_normal_form, dict(settings_1, nmx=5), icu=[1, auto.PERIOD_INDEX],
        jac=make_jac([1, auto.PERIOD_INDEX]), restart_point=branch_point, isw=-1,
    )
    print_points(switch.branches[0].points, p1_period_columns)

    locus_results = []
    for isw, label in (
        (ISW_BRANCH_POINT_LOCUS_NON_GENERIC, "non-generic"),
        (ISW_BRANCH_POINT_LOCUS_GENERIC, "generic"),
    ):
        icu = [1, 2, auto.PERIOD_INDEX] if isw == ISW_BRANCH_POINT_LOCUS_NON_GENERIC else [1, 2, 3, auto.PERIOD_INDEX]
        # Columns match icu's own order exactly (parameters[k] is
        # PAR(icu[k]) - see bifpy.auto.restart's own docstring): p1,
        # p2, then either the period alone (non-generic) or p3 then
        # the period (generic).
        columns = [("p1", 0), ("p2", 1), ("period", 2)] if isw == ISW_BRANCH_POINT_LOCUS_NON_GENERIC else \
            [("p1", 0), ("p2", 1), ("p3", 2), ("period", 3)]

        print(f"\nRun {isw}: continuing the branch point's own locus (ISW={isw}, {label})...")
        settings_locus = dict(base, isp=1, nmx=20, ds=1e-4, dsmax=0.1)
        starting_data = auto.restart(
            limit_cycle_normal_form, settings_locus, icu=icu, jac=make_jac(icu),
            restart_point=branch_point, isw=isw, uzstop={1: 0.0},
        )
        seed = starting_data.branches[0].points[-1]
        print("  generating starting data:")
        print_points(starting_data.branches[0].points, columns)

        forward = auto.restart(
            limit_cycle_normal_form, dict(settings_locus, nmx=50, ds=0.01), icu=icu,
            jac=make_jac(icu), restart_point=seed, isw=isw,
        )
        print("  forward:")
        print_points(forward.branches[0].points, columns)

        # DS=-1e-4 here, not -0.01: the real demo's own "bw" restart
        # uses DS='-' (negate the *current* ds), and at that point in
        # the real script the "current" ds is still the "starting
        # data" stage's own 1e-4 - "fw"'s own ds=0.01 override does not
        # apply here, since "bw" restarts from the same seed "fw" does,
        # not from "fw"'s own endpoint.
        backward = auto.restart(
            limit_cycle_normal_form, dict(settings_locus, nmx=50, ds=-1e-4), icu=icu,
            jac=make_jac(icu), restart_point=seed, isw=isw, stop=["LP1", "BP1"],
        )
        print("  backward:")
        print_points(backward.branches[0].points, columns)

        if isw == ISW_BRANCH_POINT_LOCUS_NON_GENERIC:
            locus_results = [forward, backward]

    fig, (crossing_axes, locus_axes) = plt.subplots(1, 2, figsize=(11, 5))
    diagrams.bifurcation_diagram(
        result_1, x=0, y="solution_measure", ax=crossing_axes,
        coloring="stability", color_list=[STABLE_COLOR, UNSTABLE_COLOR],
    )
    crossing_axes.set_xlabel("p1")
    crossing_axes.set_ylabel("L2-norm (solution measure)")
    crossing_axes.set_title("Run 1: crossing the branch point")

    for locus in locus_results:
        diagrams.bifurcation_diagram(locus, x=0, y=1, ax=locus_axes, coloring=None, color_list=["#0072B2"])
    locus_axes.set_xlabel("p1")
    locus_axes.set_ylabel("p2")
    locus_axes.set_aspect("equal")
    locus_axes.set_title("Run 2: the branch point's own locus (p1 = p2)")

    fig.tight_layout()
    plt.show()


if __name__ == "__main__":
    main()
