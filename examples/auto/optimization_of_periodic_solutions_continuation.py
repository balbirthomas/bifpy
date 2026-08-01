"""Continuing the equilibria of a FitzHugh-Nagumo-type relaxation
oscillator to a Hopf bifurcation, branch-switching onto its own
bifurcating periodic orbits, locating a one-parameter extremum of an
integral objective functional along that family (as a genuine
branch-point bifurcation of the extended optimization system, not
just a plain fold), branch-switching onto the family with nonzero
adjoint variables this produces, then continuing first a two- and
then a three-parameter branch of that extremum's own locus - with
bifpy's Auto Python API (bifpy.auto).

This is a direct port of Auto-07p's own "ops" demo (see
examples/auto/README.md for the full demo correspondence table) - same
model, parameters, settings, and JAC=1 analytic Jacobian (make_jac/
make_fopt_jac below, matching finite-difference derivatives of the
same equations) as the real demo's own six-run script. The first
example in this directory for bifpy.auto.IPS_OPTIMIZATION_OF_PERIODIC_SOLUTIONS
(Auto-07p's own IPS=15) - see
tests/test_optimization_of_periodic_solutions.py and
tests/test_optimization_branch_switching.py for the feature's own
end-to-end verification against a closed form and this exact real
demo's own qualitative signature, respectively, both already
established before this port; this example only adds the two runs
those tests do not cover (a two- then three-parameter locus, Runs 5-6)
and uses the real demo's own UZR-based restart points throughout
rather than each test's own workaround (locating a FOLD/using the
whole previous result directly instead of Auto-07p's own UZR-labeled
point - bifpy has supported uzr= from very early in this project;
those tests' own docstrings predate that and were simply never
revisited) and its own real JAC=1 analytic Jacobian rather than jac=0
(same story - a leftover convenience predating this project's now
codified fidelity requirement, not a genuine limitation: HomCont
already disproved the same "jac=0 is mandatory" claim once, directly,
via homoclinic_bifurcation_electronic_circuit.py's own JAC=1).

The model (state x, y, z; parameters p1-p4) is:

    x' = (-p4*(x^3/3 - x) + (z - x)/p2 - y) / p1
    y' = x - p3
    z' = -(z - x) / p2

and the objective functional Run 3 onward extremizes along the
periodic-orbit family is simply p3 itself (fopt below) - Auto-07p
builds and differentiates the necessary adjoint/costate system
automatically from func and fopt alone (see
tests/test_optimization_of_periodic_solutions.py's own docstring for
the general mechanism).

Run 1 continues the equilibrium in p3, crossing a Hopf bifurcation and
stopping at Auto-07p's own UZSTOP bound (p3=0.95). Run 2
branch-switches onto the bifurcating periodic-orbit family, labeling
two points via uzr (p3=0.92, 0.93) before the run's own RL0=0.9 lower
bound is reached. Run 3 restarts from the first of those (widening icu
to also monitor the adjoint system's own norm, PAR(12), and several of
Auto-07p's own IPS=15-specific reserved test-function slots - PAR(22)
and PAR(-22)/PAR(-23)/PAR(-31)'s own negative-index convention, the
same one already established elsewhere in this project), locating a
genuine BRANCH_POINT (not merely a fold) where the objective's own
extremum condition holds - PAR(12) is identically zero along this
whole branch, confirming no adjoint activity yet.

Run 4 branch-switches (isw=-1) from that branch point onto the family
with nonzero adjoint variables - PAR(12) becomes genuinely nonzero
there, growing away from zero, while the objective parameter (p3)
itself stays close to its own value at the branch point. Run 5
continues that same family further, but with icu genuinely
reconfigured (Auto-07p's own real ops.auto script does this too, not
a bifpy-side choice): PAR(12) (the adjoint norm) is dropped as an
explicitly continued parameter, replaced by a genuine second model
parameter, p2 - a two-parameter branch of one-parameter extrema, not
"the same one-parameter branch continued further" - labeling six
points via uzr before Auto-07p's own corrector can no longer converge
(ABNORMAL_TERMINATION, Auto-07p's own real "MX" label - matching this
exact real behaviour, not a bifpy artifact). Run 6 reconfigures icu
once more (PAR(22)'s own monitoring slot dropped, a third model
parameter, p1, added in its place - a three-parameter branch of
two-parameter extrema), restarting from the fourth of Run 5's own
labeled points, with a finer mesh (NTST=50) and its own fresh uzr
targets on p1, reaching the same kind of natural, non-crashing
ABNORMAL_TERMINATION end after four of its five requested labels.

Every value below matches the real installed Auto-07p (the auto-07p
Debian package) running ops.auto unmodified.

Ends by plotting all six runs together with bifpy.diagrams.bifurcation_diagram:
their own shared first icu entry (p3, the objective functional itself)
against the solution measure (IPLT=0 in c.ops - the standard L2-norm).
ops ships no plaut04.rc of its own and its own ops.auto never calls
plot() either - this matches abc's own axis choice (a plain 2D
bifurcation diagram, first icu entry against the solution measure), the
same default this directory already uses whenever a real demo has no
view of its own to match. Uses coloring="type" rather than stability -
Run 1's own equilibrium and Run 2's own periodic orbits do have an
evaluated stability, but Runs 3-6's own IPS_OPTIMIZATION_OF_PERIODIC_SOLUTIONS
branches do not (this project's own stability evaluation only covers
IPS values in bifpy.auto._parsing._STABILITY_AWARE_IPS_VALUES, which
excludes IPS=15), so coloring="type" is used uniformly across all six
runs rather than switching conventions partway through the plot.

Run this example with:

    source .venv/bin/activate
    python examples/auto/optimization_of_periodic_solutions_continuation.py
"""

import matplotlib.pyplot as plt
import numpy

from bifpy import auto, diagrams, results


def oscillator(state, parameters):
    """The oscillator's own right-hand side, evaluated at the given
    state (containing x, y, z) and parameters (containing p1, p2, p3,
    p4, in that order - matching Auto-07p's own ops demo).
    """
    x, y, z = state[0], state[1], state[2]
    p1, p2, p3, p4 = parameters[0], parameters[1], parameters[2], parameters[3]
    return [
        (-p4 * (x ** 3 / 3 - x) + (z - x) / p2 - y) / p1,
        x - p3,
        -(z - x) / p2,
    ]


def make_jac(icu):
    """Builds the oscillator/jac pair's own analytic-derivative half
    for the given icu, matching ops.f90's own DFDU/DFDP exactly -
    matches the real demo's own JAC=1. icu entries other than 1-4
    (p1-p4 themselves - PERIOD_INDEX, PAR(12)'s own adjoint norm, and
    every IPS=15-specific reserved test-function slot) get an
    all-zero column, the same convention every other example's own
    make_jac already uses for an icu entry the real demo's own DFDP
    has no column for.
    """
    def jac(state, parameters):
        x, y, z = state[0], state[1], state[2]
        p1, p2, p3, p4 = parameters[0], parameters[1], parameters[2], parameters[3]
        d_equations_d_state = [
            [(-p4 * (x ** 2 - 1) - 1.0 / p2) / p1, -1.0 / p1, 1.0 / (p2 * p1)],
            [1.0, 0.0, 0.0],
            [1.0 / p2, 0.0, -1.0 / p2],
        ]
        column_by_index = {
            1: (-(-p4 * (x ** 3 / 3 - x) + (z - x) / p2 - y) / p1 ** 2, 0.0, 0.0),
            2: (-(z - x) / (p2 ** 2 * p1), 0.0, (z - x) / p2 ** 2),
            3: (0.0, -1.0, 0.0),
            4: (-(x ** 3 / 3 - x) / p1, 0.0, 0.0),
        }
        zero = (0.0, 0.0, 0.0)
        d_equations_d_icu = [
            [column_by_index.get(index, zero)[row] for index in icu]
            for row in range(3)
        ]
        return d_equations_d_state, d_equations_d_icu
    return jac


def fopt(state, parameters):
    """The objective functional, matching ops.f90's own FOPT exactly:
    just p3 itself.
    """
    return parameters[2]


def make_fopt_jac(icu):
    """Builds fopt's own analytic-derivative half for the given icu,
    matching ops.f90's own FOPT-DFDU/DFDP exactly - matches the real
    demo's own JAC=1. fopt does not depend on state at all, and only
    on p3 (icu entry 3) among the parameters.
    """
    def fopt_jac(state, parameters):
        d_objective_d_state = [0.0, 0.0, 0.0]
        d_objective_d_icu = [1.0 if index == 3 else 0.0 for index in icu]
        return d_objective_d_state, d_objective_d_icu
    return fopt_jac


def starting_point(state, parameters, normalized_time):
    """Sets the model's own parameter values (p1=0.5, p2=4, p3=0.9,
    p4=2) and starting equilibrium - exactly Auto-07p's own ops demo's
    own STPNT. p3 is stored as its own nearest single-precision value
    widened back to double, matching ops.f90's own real STPNT exactly:
    its literal "0.9" has no D0 suffix, so gfortran evaluates it as
    default REAL (32-bit) before ever using it in DOUBLE PRECISION
    arithmetic (including U(1)/U(2)/U(3)'s own formulas below, which
    the real STPNT also builds from this same single-precision p3).
    """
    p1, p2, p3, p4 = 0.5, 4.0, float(numpy.float32(0.9)), 2.0
    state[0] = p3
    state[1] = -p4 * (p3 ** 3 / 3 - p3)
    state[2] = p3
    parameters[0] = p1
    parameters[1] = p2
    parameters[2] = p3
    parameters[3] = p4


def print_points(points, columns):
    for point in points:
        if point.point_type.name == "REGULAR":
            continue
        parameter_values = "  ".join(f"{name}={point.parameters[index]:11.6f}" for name, index in columns)
        print(f"  {point.point_type.name:<20}  label={point.label:<3}  {parameter_values}")


def main():
    print("Run 1: continuing the equilibrium in p3...")
    settings_1 = dict(
        ips=auto.IPS_EQUILIBRIUM,
        ndim=3, npar=4, nbc=0, nint=0,
        ilp=1,
        ntst=15, ncol=4, iad=3,
        isp=1,
        nmx=25, npr=500, mxbf=10, iid=2,
        itmx=8, itnw=5, nwtn=3, jac=1,
        epsl=1e-7, epsu=1e-7, epss=1e-4,
        ds=0.01, dsmin=0.001, dsmax=0.5, iads=1,
        rl0=-1e300, rl1=1e300, a0=-1e300, a1=1e300,
        iplt=0,
    )
    result_1 = auto.run(
        oscillator, starting_point, settings_1, icu=[3], jac=make_jac([3]),
        uzstop={3: 0.95},
    )
    hopf = next(p for p in result_1.branches[0].points if p.point_type == results.PointType.HOPF_BIFURCATION)
    print(f"  -> Hopf bifurcation at p3 = {hopf.parameters[0]:.6f}\n")

    print("Run 2: branch-switching onto the periodic orbits bifurcating from that Hopf point...")
    icu_2 = [3, auto.PERIOD_INDEX]
    settings_2 = dict(settings_1, ips=auto.IPS_PERIODIC_ORBIT, nmx=150, rl0=0.9)
    result_2 = auto.restart(
        oscillator, settings_2, icu=icu_2, jac=make_jac(icu_2),
        restart_point=hopf, isw=auto.ISW_HOPF_TO_PERIODIC_ORBIT,
        uzr={3: [0.92, 0.93]},
    )
    uz1_2 = next(p for p in result_2.branches[0].points if p.point_type == results.PointType.USER_SPECIFIED_VALUE)
    print(f"  -> UZ1 at p3 = {uz1_2.parameters[0]:.6f}\n")

    print("Run 3: locating a 1-parameter extremum as a bifurcation...")
    icu_3 = [3, auto.PERIOD_INDEX, 12, 22, -22, -23, -31]
    settings_3 = dict(settings_2, ips=auto.IPS_OPTIMIZATION_OF_PERIODIC_SOLUTIONS, npar=31,
                       ilp=0, isp=2, nmx=25, itnw=7, ds=-0.05)
    result_3 = auto.restart(
        oscillator, settings_3, icu=icu_3, jac=make_jac(icu_3), fopt=fopt, fopt_jac=make_fopt_jac(icu_3),
        restart_point=uz1_2, source_ips=auto.IPS_PERIODIC_ORBIT, isw=1,
    )
    branch_point_3 = next(p for p in result_3.branches[0].points if p.point_type == results.PointType.BRANCH_POINT)
    print(f"  -> branch point at p3 = {branch_point_3.parameters[0]:.6f}, adjoint norm = {branch_point_3.parameters[2]:.6f}\n")

    print("Run 4: branch-switching (ISW=-1) to generate the nonzero adjoint variables...")
    settings_4 = dict(settings_3, isp=0, nmx=5)
    result_4 = auto.restart(
        oscillator, settings_4, icu=icu_3, jac=make_jac(icu_3), fopt=fopt, fopt_jac=make_fopt_jac(icu_3),
        restart_point=branch_point_3, isw=-1,
    )
    switched_endpoint_4 = result_4.branches[0].points[-1]
    print(f"  -> p3 = {switched_endpoint_4.parameters[0]:.6f}, adjoint norm = {switched_endpoint_4.parameters[2]:.6f} (now nonzero)\n")

    print("Run 5: a 2-parameter branch of 1-parameter extrema (p3, p2 free; adjoint norm no longer explicitly continued)...")
    icu_5 = [3, 2, auto.PERIOD_INDEX, 22, -22, -23, -31]
    settings_5 = dict(settings_4, nmx=150, rl0=0.8, rl1=1.9, ds=0.05)
    result_5 = auto.restart(
        oscillator, settings_5, icu=icu_5, jac=make_jac(icu_5), fopt=fopt, fopt_jac=make_fopt_jac(icu_5),
        restart_point=switched_endpoint_4, isw=1,
        uzr={3: [0.92, 0.93], 22: 0.0},
    )
    p3_p2_columns = [("p3", 0), ("p2", 1)]
    print_points(result_5.branches[0].points, p3_p2_columns)
    uz_points_5 = [p for p in result_5.branches[0].points if p.point_type == results.PointType.USER_SPECIFIED_VALUE]
    uz4_5 = uz_points_5[3]
    print(f"  -> {len(uz_points_5)} UZ points found; run ends in {result_5.branches[0].points[-1].point_type.name} "
          f"(Auto-07p's own corrector could not converge further here - a real, expected end, not a bifpy failure)\n")

    print("Run 6: a 3-parameter branch of 2-parameter extrema (p3, p2, p1 free)...")
    icu_6 = [3, 2, 1, auto.PERIOD_INDEX, -22, -23, -31]
    settings_6 = dict(settings_5, ntst=50)
    result_6 = auto.restart(
        oscillator, settings_6, icu=icu_6, jac=make_jac(icu_6), fopt=fopt, fopt_jac=make_fopt_jac(icu_6),
        restart_point=uz4_5, isw=1,
        uzr={1: [0.1, 0.05, 0.01, 0.005, 0.001]},
    )
    p3_p2_p1_columns = [("p3", 0), ("p2", 1), ("p1", 2)]
    print_points(result_6.branches[0].points, p3_p2_p1_columns)
    print(f"  -> run ends in {result_6.branches[0].points[-1].point_type.name}, "
          f"the same natural, non-crashing end Run 5's own corrector already reached")

    branches = [
        branch
        for result in (result_1, result_2, result_3, result_4, result_5, result_6)
        for branch in result.branches
    ]
    ax = diagrams.bifurcation_diagram(branches, x=0, y="solution_measure")
    ax.set_xlabel("p3")
    ax.set_title("ops: optimization of periodic solutions")
    plt.show()


if __name__ == "__main__":
    main()
