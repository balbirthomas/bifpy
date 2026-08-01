"""Continuing a homoclinic orbit of a reversible fourth-order ODE,
widening the set of free parameters to trace it in both directions,
then repeating the same two-run pattern from a second, differently-
symmetric starting orbit of the same equation - with bifpy's Auto
Python API (bifpy.auto).

This is a direct port of Auto-07p's own "rev" demo (see
examples/auto/README.md for the full demo correspondence table) - same
model, `JAC=1` analytic Jacobian, and settings as the real demo's own
four-run script (rev.f90/c.rev.1-4/rev.auto), including its own two
bundled starting orbits (examples/auto/data/rev1.dat,
examples/auto/data/rev3.dat, the same `dat=` mechanism
saddle_node_homoclinic_continuation.py's own docstring explains at
length).

The model is a single fourth-order ODE, written as a first-order
system:

    u1' = u2
    u2' = u3
    u3' = u4
    u4' = -p*u3 - u1 + u1^3

p is PAR(1). This equation is *reversible*: the map R(u1, u2, u3, u4)
= (u1, -u2, u3, -u4) satisfies u(-t) = R(u(t)) for every solution
u(t) - substituting -t and R(u) into the system above reproduces the
same equations exactly (u2 and u4, the odd-derivative components,
flip sign; u1 and u3, the even-derivative ones, do not). Auto-07p's
own `IREV` AUTO-constant records exactly this parity, one entry per
state component (1 where R negates that component, 0 where it does
not) - `IREV=[0, 1, 0, 1]` here, matching R's own action on (u1, u2,
u3, u4) just above. Passing `irev` to bifpy.auto.run/restart at all
also sets Auto-07p's own `NREV` to 1, switching on HomCont's own
reversible-system boundary conditions (fixing a homoclinic orbit's own
symmetric point at each end of the truncated interval, rather than
projecting onto stable/unstable eigenspaces there the way an ordinary,
non-reversible homoclinic orbit's own boundary conditions do) - this
is the first example in this directory to use it.

The origin (u1=u2=u3=u4=0) is an equilibrium for every p, and this
demo's own two starting orbits are each homoclinic to it - Auto-07p's
own `IEQUIB=0` (distinct from the `-1`/`-2` conventions
shearing_instability_heteroclinic_continuation.py's own docstring
already covers) means the equilibrium is supplied directly, every
step, as a plain constant via `pvls` (PAR(12)-PAR(15), all fixed at 0)
- not solved for at all, since it never needs to be: the origin is an
equilibrium of this model regardless of p.

Run 1 continues the first bundled orbit (rev1.dat, reversible under
IREV=[0,1,0,1]) in p alone, finding four `uzr`-labeled points. Run 2
restarts from there (`ISW=1`, an ordinary restart, not a branch switch
- the same "continue with a wider set of free parameters" idiom
homoclinic_bifurcation_electronic_circuit.py's own docstring already
establishes), widening `icu` to include PAR(22) - one of Auto-07p's
own internally-reserved HomCont parameters, activated here via
`ipsi=[2]` - and continues in the opposite direction.

Run 3 continues the second bundled orbit (rev3.dat, reversible under a
different symmetry, IREV=[1,0,1,0] - R instead negates u2 and u3, not
u2 and u4) in p, crossing a fold before reaching Auto-07p's own
`ABNORMAL_TERMINATION` (Newton's own corrector genuinely failing to
converge, not a bifpy error) - `keep_output`/error-inspection is not
needed here, this is a real, deliberate stopping point the demo's own
constants already accept (no `NMX`/`UZSTOP` bound is reached first).
Run 4 restarts from Run 3's own first `uzr` point and continues in the
opposite direction, likewise ending in an `ABNORMAL_TERMINATION`.

Every value below matches the real installed Auto-07p (the auto-07p
Debian package) running rev.auto unmodified, except each run's own
final `ABNORMAL_TERMINATION` point (Runs 3 and 4), which differ by a
few percent - an inherently fragile point (exactly where Newton's own
corrector gives up, not a converged solution), the same category of
narrow, near-degenerate floating-point sensitivity already documented
elsewhere in this directory (see a_to_b_reaction_hopf_continuation.py's
own docstring for another instance).

Ends by plotting two curves with bifpy.diagrams.bifurcation_diagram, in
one fixed color each (coloring=None, not "type" - the same "curves
themselves, not their own special points, are what this view exists to
distinguish" reasoning henon_map_bifurcation_continuation.py's own
docstring already gives): p against the solution measure, Runs 1+2 (the
first bundled orbit, both directions) in one color and Runs 3+4 (the
second, differently-symmetric orbit, both directions) in another - the
same "one fixed color per curve" idiom koper_van_der_pol_saddle_node_homoclinic_continuation.py's
own docstring already establishes for a HomCont demo with no plaut04.rc
of its own to match, exactly rev's own situation too. Its own real
rev.auto saves each pair to its own separate file ('1' and '3'
respectively), matching this plot's own two curves.

Run this example with:

    source .venv/bin/activate
    python examples/auto/reversible_fourth_order_homoclinic_continuation.py
"""

import pathlib

import matplotlib.pyplot as plt

from bifpy import auto, diagrams

# One fixed, deliberate color per curve (not matplotlib's own default
# cycle) - the Okabe-Ito colorblind-safe palette, matching
# koper_van_der_pol_saddle_node_homoclinic_continuation.py's own
# CURVE_COLORS.
CURVE_COLORS = {
    "rev1": "#0072B2",
    "rev3": "#D55E00",
}

REV1_DAT_PATH = pathlib.Path(__file__).parent / "data" / "rev1.dat"
REV3_DAT_PATH = pathlib.Path(__file__).parent / "data" / "rev3.dat"


def reversible_equation(state, parameters):
    """The right-hand side of the reversible fourth-order ODE,
    evaluated at the given state (containing u1, u2, u3, u4) and
    parameters (containing p, then nothing else this model itself
    uses - the rest of PAR is Auto-07p's own HomCont bookkeeping).
    """
    u1, u2, u3, u4 = state[0], state[1], state[2], state[3]
    p = parameters[0]
    return [u2, u3, u4, -p * u3 - u1 + u1 ** 3]


def make_jac(icu):
    """Builds the reversible_equation/jac pair's own analytic-
    derivative half for the given icu, matching rev.f90's own
    DFDU/DFDP exactly.
    """
    def jac(state, parameters):
        u1, u3 = state[0], state[2]
        p = parameters[0]
        d_equations_d_state = [
            [0.0, 1.0, 0.0, 0.0],
            [0.0, 0.0, 1.0, 0.0],
            [0.0, 0.0, 0.0, 1.0],
            [-1.0 + 3.0 * u1 ** 2, 0.0, -p, 0.0],
        ]
        column_by_index = {1: (0.0, 0.0, 0.0, -u3)}
        zero = (0.0, 0.0, 0.0, 0.0)
        d_equations_d_icu = [
            [column_by_index.get(index, zero)[row] for index in icu]
            for row in range(4)
        ]
        return d_equations_d_state, d_equations_d_icu

    return jac


def make_starting_point(truncated_interval_length):
    """Sets bifpy's starting point: p=1.6, and PAR(11) (Auto-07p's own
    reserved slot for a homoclinic orbit's own truncated-interval
    length - the same convention saddle_node_homoclinic_continuation.py's
    own docstring already establishes) at the value the corresponding
    bundled orbit was itself generated with - exactly Auto-07p's own
    rev demo's own STPNT (PAR(12)-PAR(15), the equilibrium's own
    components, are set here too, redundantly with fixed_equilibrium
    below, matching the real demo's own STPNT exactly). normalized_time
    is not used directly here (dat= below supplies the whole starting
    orbit's own shape; only the parameter values STPNT sets here
    matter - see bifpy.auto.run's own docstring on dat=).
    """
    def starting_point(state, parameters, normalized_time):
        parameters[0] = 1.6
        parameters[10] = truncated_interval_length
        parameters[11] = parameters[12] = parameters[13] = parameters[14] = 0.0

    return starting_point


def fixed_equilibrium(state, parameters, extras):
    """Fixes the homoclinic orbit's own reference equilibrium at the
    origin (PAR(12)-PAR(15) = 0), every step - matching Auto-07p's own
    rev demo's own PVLS exactly (its own IEQUIB=0 case - see this
    module's own docstring for what that means, as distinct from
    IEQUIB=-1/-2).
    """
    parameters[11] = parameters[12] = parameters[13] = parameters[14] = 0.0


def print_points(points, columns):
    for point in points:
        if point.point_type.name == "REGULAR":
            continue
        parameter_values = "  ".join(f"{name}={point.parameters[index]:11.6f}" for name, index in columns)
        print(f"  {point.point_type.name:<21}  label={point.label:<3}  {parameter_values}")


def main():
    base = dict(
        ips=auto.IPS_HOMCONT,      # HomCont: continuing a homoclinic orbit
        ndim=4,                    # four state variables: u1, u2, u3, u4
        npar=15,                   # the model has one real parameter (p); the rest of PAR is HomCont's own bookkeeping
        nbc=0, nint=0,             # HomCont's own machinery supplies the boundary/integral conditions a homoclinic orbit needs - see homoclinic_bifurcation_electronic_circuit.py's own docstring
        ntst=35, ncol=4, iad=1,    # mesh discretization settings
        ilp=1,                     # detect folds
        isp=0,                     # detect no special points beyond folds (this branch's own interesting points are all folds or user-specified values)
        mxbf=0,                    # no automatic branch-switching
        iads=1,                    # let Auto-07p adapt its step size automatically
        itmx=10, itnw=7, nwtn=3,   # Auto-07p's own Newton-iteration tuning constants
        jac=1,                     # use the analytic Jacobian above - required for this model (c.rev's own JAC=1)
        dsmin=0.0001, dsmax=0.05,  # allowed range for the (adapted) step size - Run 3/4 override dsmax to 0.1
        rl0=-1e300, rl1=1e300,     # no bound beyond uzstop below
        a0=-1e300, a1=1e300,       # no bound on the solution measure
        epsl=1e-7, epsu=1e-7, epss=1e-5,  # convergence tolerances
        iid=2,                     # write regular diagnostic output to fort.9
        iplt=0,                    # report the L2-norm as the solution measure (Auto-07p's own default)
        iequib=0,                  # the reference equilibrium is supplied directly via pvls, every step - see this module's own docstring
        itwist=0,                  # not a twisted homoclinic orbit
        istart=1,                  # ordinary continuation (not homotopy, not n-homoclinic branch switching)
        nunstab=-1, nstab=-1,      # detect the origin's own stable/unstable manifold dimensions automatically
    )

    print("Run 1: continuing the first bundled orbit in p...")
    icu_1 = [1]
    result_1 = auto.run(
        reversible_equation, make_starting_point(39.0448429), dict(base, isw=1, ds=0.01, nmx=20, npr=20),
        icu=icu_1, jac=make_jac(icu_1), pvls=fixed_equilibrium, dat=REV1_DAT_PATH,
        irev=[0, 1, 0, 1], uzr={1: [1.6, 1.7, 1.8, 1.9]},
    )
    print_points(result_1.branches[0].points, [("p", 0)])

    print("\nRun 2: widening icu to include PAR(22), continuing in the opposite direction...")
    icu_2 = [1, 22]
    result_2 = auto.restart(
        reversible_equation, dict(base, isw=1, ds=-0.05, dsmax=0.1, nmx=150, npr=150),
        icu=icu_2, restart_point=result_1.branches[0].points[-1], isw=1,
        jac=make_jac(icu_2), pvls=fixed_equilibrium, irev=[0, 1, 0, 1], ipsi=[2],
        uzr={22: 0.0, 1: [1.0, 0.0, -1.0]}, uzstop={1: -3.0},
    )
    print_points(result_2.branches[0].points, [("p", 0), ("PAR(22)", 1)])

    print("\nRun 3: continuing the second bundled orbit (a different reversibility) in p...")
    icu_3 = [1]
    result_3 = auto.run(
        reversible_equation, make_starting_point(47.4464189), dict(base, isw=1, ds=0.02, dsmax=0.1, nmx=200, npr=200),
        icu=icu_3, jac=make_jac(icu_3), pvls=fixed_equilibrium, dat=REV3_DAT_PATH,
        irev=[1, 0, 1, 0], uzr={1: [-1.0, 0.0, 1.0, 1.6, 1.7]},
    )
    print_points(result_3.branches[0].points, [("p", 0)])
    seed_4 = next(
        point for point in result_3.branches[0].points
        if point.point_type == auto.PointType.USER_SPECIFIED_VALUE
    )

    print("\nRun 4: continuing in the opposite direction...")
    result_4 = auto.restart(
        reversible_equation, dict(base, isw=1, ds=-0.02, dsmax=0.1, nmx=200, npr=200),
        icu=icu_3, restart_point=seed_4, isw=1,
        jac=make_jac(icu_3), pvls=fixed_equilibrium, irev=[1, 0, 1, 0],
        uzr={1: [-1.0, 0.0, 1.0, 1.6, 1.7]},
    )
    print_points(result_4.branches[0].points, [("p", 0)])

    fig, ax = plt.subplots(figsize=(9, 7))
    for name, results_for_curve in [
        ("rev1", (result_1, result_2)),
        ("rev3", (result_3, result_4)),
    ]:
        branches = [branch for result in results_for_curve for branch in result.branches]
        diagrams.bifurcation_diagram(
            branches, x=0, y="solution_measure", ax=ax,
            coloring=None, color_list=[CURVE_COLORS[name]], legend=False,
        )
    ax.set_xlabel("p")
    ax.set_title("rev: reversible fourth-order homoclinic orbit")
    handles = [
        plt.Line2D([], [], color=color, label=name)
        for name, color in CURVE_COLORS.items()
    ]
    ax.legend(handles=handles)
    plt.show()


if __name__ == "__main__":
    main()
