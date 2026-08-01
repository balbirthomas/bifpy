"""Continuing the extrema of a linear objective function over a
five-dimensional unit sphere, widening the number of free equation
parameters by one at every restart from the previous fold - with
bifpy's Auto Python API (bifpy.auto).

This is a direct port of Auto-07p's own "opt" demo (see
examples/auto/README.md for the full demo correspondence table) - same
model, `JAC=1` analytic Jacobian, and settings as the real demo's own
four-run script (opt.f90/c.opt.1-4/opt.auto).
sphere_optimization_continuation.py's own docstring already introduces
this problem type (IPS_OPTIMIZATION) and its own reserved
`OBJECTIVE_FUNCTION_INDEX`, using the same "maximize a linear
functional over a sphere" structure in 2 variables and a single run,
deliberately avoiding this demo's own multi-stage restart sequence
"which adds indirection without adding verification strength"
(tests/test_optimization.py's own docstring) - this module is that
sequence itself: restarting an algebraic optimization problem with
icu genuinely widened (one more free parameter added each time), the
same restart-time `NFPR`-from-the-restart-point convention
optimization_of_periodic_solutions_continuation.py's own Runs 5-6
already establish for periodic-orbit optimization, here for plain
algebraic optimization instead.

The model: maximize f(x1, x2, x3, x4, x5) = x1 + x2 + x3 + x4 + x5
subject to the constraint g(...) = x1^2 + x2^2 + x3^2 + x4^2 + x5^2 - 1
= 0 (every xi lying on the surface of a unit 5-sphere) - x1 is the
model's own one state variable, x2 through x5 are PAR(1)-PAR(4). By
the same Cauchy-Schwarz argument
sphere_optimization_continuation.py's own docstring already derives in
2 variables, the maximum over any number n of variables lying on a
unit sphere is exactly sqrt(n), reached where every xi = 1/sqrt(n).

Run 1 continues the objective with only x2 (PAR(1)) free besides x1
itself, finding a fold at f = sqrt(2). Run 2 restarts from that fold
with x3 (PAR(2)) also freed, finding a fold at f = sqrt(3). Run 3
restarts with x4 (PAR(3)) also freed (f = sqrt(4) = 2 exactly). Run 4
restarts with x5 (PAR(4)) also freed (f = sqrt(5)) - each run's own
`icu` genuinely widens by one more parameter, its own fold sitting
exactly where every currently-free xi shares the same value (matching
the closed-form extremum for however many variables are free at that
stage), continuing a short distance past each fold to its own natural
end point (Auto-07p's own `NMX=25`).

Every value below matches the real installed Auto-07p (the auto-07p
Debian package) running opt.auto unmodified.

Ends by plotting all four runs together with bifpy.diagrams.bifurcation_diagram:
their own shared first icu entry (f, the objective itself) against the
solution measure (IPLT=0 in c.opt - the standard L2-norm, which here,
NDIM=1, is simply |x1|) - each successive fold lands closer to the
origin as x1's own share of the growing free-variable count shrinks
(1/sqrt(2), 1/sqrt(3), 1/sqrt(4), 1/sqrt(5), this module's own docstring
already gives the closed form). opt ships no plaut04.rc of its own and
its own opt.auto never calls plot() either - this matches abc's own
axis choice (a plain 2D bifurcation diagram, first icu entry against
the solution measure), the same default this directory already uses
whenever a real demo has no view of its own to match. Uses
coloring="type" rather than stability - IPS_OPTIMIZATION has no
evaluated stability, matching bratu_equation_fold_continuation.py's own
reasoning.

Run this example with:

    source .venv/bin/activate
    python examples/auto/sphere_optimization_multistage_continuation.py
"""

import math

import matplotlib.pyplot as plt

from bifpy import auto, diagrams


def sphere_constraint(state, parameters):
    """The algebraic constraint x1^2+x2^2+x3^2+x4^2+x5^2-1 = 0,
    evaluated at the given state (containing x1) and parameters
    (containing x2, x3, x4, x5, in that order - matching Auto-07p's
    own opt demo).
    """
    x1 = state[0]
    x2, x3, x4, x5 = parameters[0], parameters[1], parameters[2], parameters[3]
    return [x1 ** 2 + x2 ** 2 + x3 ** 2 + x4 ** 2 + x5 ** 2 - 1]


def make_jac(icu):
    """Builds the sphere_constraint/jac pair's own analytic-derivative
    half for the given icu, matching opt.f90's own DFDU/DFDP exactly -
    one column per active xi (PAR(1) through PAR(4)); the reserved
    objective slot (auto.OBJECTIVE_FUNCTION_INDEX) always gets an
    all-zero column, the same convention every other example's own
    make_jac already uses for an icu entry the real demo's own DFDP has
    no column for.
    """
    def jac(state, parameters):
        x1 = state[0]
        x2, x3, x4, x5 = parameters[0], parameters[1], parameters[2], parameters[3]
        column_by_index = {1: 2 * x2, 2: 2 * x3, 3: 2 * x4, 4: 2 * x5}
        d_equations_d_state = [[2 * x1]]
        d_equations_d_icu = [[column_by_index.get(index, 0.0) for index in icu]]
        return d_equations_d_state, d_equations_d_icu
    return jac


def objective(state, parameters):
    """The objective function f(x1,...,x5) = x1+x2+x3+x4+x5, evaluated
    at the given state and parameters - matching Auto-07p's own opt
    demo's own FOPT.
    """
    x1 = state[0]
    x2, x3, x4, x5 = parameters[0], parameters[1], parameters[2], parameters[3]
    return x1 + x2 + x3 + x4 + x5


def make_fopt_jac(icu):
    """objective's own analytic derivative, matching opt.f90's own
    FOPT-side DFDU/DFDP exactly - every currently-active xi has
    derivative 1, matching the same column convention make_jac above
    uses for icu entries the objective does not depend on.
    """
    def fopt_jac(state, parameters):
        d_objective_d_state = [1.0]
        column_by_index = {1: 1.0, 2: 1.0, 3: 1.0, 4: 1.0}
        d_objective_d_icu = [column_by_index.get(index, 0.0) for index in icu]
        return d_objective_d_state, d_objective_d_icu
    return fopt_jac


def starting_point(state, parameters, normalized_time):
    """Sets bifpy's starting point: x1=1, x2=x3=x4=x5=0 (the north
    pole of the unit 5-sphere) - exactly Auto-07p's own opt demo's own
    STPNT. normalized_time is not meaningful for an algebraic system -
    this example does not use it.
    """
    state[0] = 1.0
    parameters[0] = 0.0
    parameters[1] = 0.0
    parameters[2] = 0.0
    parameters[3] = 0.0


def print_points(points, free_count):
    for point in points:
        if point.point_type.name == "REGULAR":
            continue
        objective_value = point.parameters[0]
        free_values = "  ".join(f"x{n + 2}={point.parameters[i]:9.6f}" for n, i in enumerate(range(1, free_count)))
        print(f"  {point.point_type.name:<10}  label={point.label:<3}  f={objective_value:9.6f}  "
              f"x1={point.state[0]:9.6f}  {free_values}")


def main():
    settings = dict(
        ips=auto.IPS_OPTIMIZATION,  # continuing the extrema of an objective function
        ndim=1,                    # one state variable: x1
        npar=auto.OBJECTIVE_FUNCTION_INDEX,  # must be at least 10 - see that constant's own docstring
        nbc=0, nint=0,             # unused for this problem type
        nmx=25,                    # stop after at most 25 computed points (per run)
        ntst=10, ncol=4, iad=3,    # unused for this problem type; matching the real demo's own values regardless
        ilp=1,                     # detect folds - this is what finds each extremum
        isp=1,                     # detect branch points and folds
        mxbf=5,                    # max branch points to auto-trace from a branch point; positive traces mxbf in both directions, negative traces abs(mxbf) in one
        iads=1,                    # let Auto-07p adapt its step size automatically
        itmx=8, itnw=5, nwtn=3,    # Auto-07p's own Newton-iteration tuning constants
        jac=1,                     # use the analytic Jacobian above (make_jac/make_fopt_jac) - matches the real demo's own JAC=1
        ds=0.05,                   # initial step size along the branch
        dsmin=0.001, dsmax=0.2,    # allowed range for the (adapted) step size
        rl0=-1e300, rl1=1e300,     # no bound on any free parameter
        a0=-1e300, a1=1e300,       # no bound on the solution measure
        epsl=1e-6, epsu=1e-6, epss=1e-4,  # convergence tolerances
        iid=2,                     # write regular diagnostic output to fort.9
        iplt=0,                    # report the L2-norm as the solution measure (Auto-07p's own default)
    )

    print("Run 1: one free equation parameter (x2)...")
    icu_1 = [auto.OBJECTIVE_FUNCTION_INDEX, 1]
    result_1 = auto.run(
        sphere_constraint, starting_point, settings, icu=icu_1,
        jac=make_jac(icu_1), fopt=objective, fopt_jac=make_fopt_jac(icu_1),
    )
    print_points(result_1.branches[0].points, len(icu_1))
    fold_1 = next(p for p in result_1.branches[0].points if p.point_type == auto.PointType.FOLD)
    print(f"  -> fold at f = {fold_1.parameters[0]:.6f} (exact: {math.sqrt(2):.6f})\n")

    print("Run 2: two free equation parameters (x2, x3)...")
    icu_2 = [auto.OBJECTIVE_FUNCTION_INDEX, 1, 2]
    result_2 = auto.restart(
        sphere_constraint, settings, icu=icu_2, jac=make_jac(icu_2),
        restart_point=fold_1, isw=1, fopt=objective, fopt_jac=make_fopt_jac(icu_2),
    )
    print_points(result_2.branches[0].points, len(icu_2))
    fold_2 = next(p for p in result_2.branches[0].points if p.point_type == auto.PointType.FOLD)
    print(f"  -> fold at f = {fold_2.parameters[0]:.6f} (exact: {math.sqrt(3):.6f})\n")

    print("Run 3: three free equation parameters (x2, x3, x4)...")
    icu_3 = [auto.OBJECTIVE_FUNCTION_INDEX, 1, 2, 3]
    result_3 = auto.restart(
        sphere_constraint, settings, icu=icu_3, jac=make_jac(icu_3),
        restart_point=fold_2, isw=1, fopt=objective, fopt_jac=make_fopt_jac(icu_3),
    )
    print_points(result_3.branches[0].points, len(icu_3))
    fold_3 = next(p for p in result_3.branches[0].points if p.point_type == auto.PointType.FOLD)
    print(f"  -> fold at f = {fold_3.parameters[0]:.6f} (exact: {math.sqrt(4):.6f})\n")

    print("Run 4: four free equation parameters (x2, x3, x4, x5)...")
    icu_4 = [auto.OBJECTIVE_FUNCTION_INDEX, 1, 2, 3, 4]
    result_4 = auto.restart(
        sphere_constraint, settings, icu=icu_4, jac=make_jac(icu_4),
        restart_point=fold_3, isw=1, fopt=objective, fopt_jac=make_fopt_jac(icu_4),
    )
    print_points(result_4.branches[0].points, len(icu_4))
    fold_4 = next(p for p in result_4.branches[0].points if p.point_type == auto.PointType.FOLD)
    print(f"  -> fold at f = {fold_4.parameters[0]:.6f} (exact: {math.sqrt(5):.6f})")

    branches = [
        branch
        for result in (result_1, result_2, result_3, result_4)
        for branch in result.branches
    ]
    ax = diagrams.bifurcation_diagram(branches, x=0, y="solution_measure")
    ax.set_xlabel("f")
    ax.set_ylabel("|x1| (solution measure)")
    ax.set_title("opt: sphere optimization, widening the free parameter count each restart")
    plt.show()


if __name__ == "__main__":
    main()
