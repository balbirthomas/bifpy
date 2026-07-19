"""End-to-end test of optimization (Auto-07p's IPS_OPTIMIZATION, its
IPS=5) - bifpy's sixth new problem type this session, after maps,
general BVP, time integration, and HomCont (see tests/test_maps.py,
tests/test_general_bvp.py, tests/test_time_integration.py,
tests/test_homcont.py).

Optimization continues the extrema of an objective function (fopt - a
new callback, unlike every problem type before it, see
bifpy._worker's own docstring for its convention) subject to an
algebraic constraint (func, unchanged) - Auto-07p tracks the
objective's own value in its reserved PAR(10) (see
bifpy.auto.OBJECTIVE_FUNCTION_PARAMETER_INDEX_1_BASED) and reports a
fold in it exactly where the objective reaches a local extremum,
using the same fold-detection machinery every other problem type's
own folds already use.

The model is the classic Lagrange-multiplier textbook example:
maximize f(x1, p) = x1 + p subject to the unit-circle constraint
g(x1, p) = x1**2 + p**2 - 1 = 0 - the same "maximize a linear
functional over a sphere" structure as Auto-07p's own "opt" demo (5
variables there; 2 here, avoiding its own multi-stage restart
sequence, which was a materially weaker verification method for
HomCont's own "kdv" - see docs/TODO.md). By the Cauchy-Schwarz
inequality (or, equivalently, solving the Lagrange condition
grad(f) = lambda*grad(g) directly: 1 = lambda*2*x1 and 1 = lambda*2*p
force x1 = p, and the constraint then forces x1 = p = +/-1/sqrt(2)),
the exact extrema are at x1 = p = 1/sqrt(2) (a maximum, f = sqrt(2))
and x1 = p = -1/sqrt(2) (a minimum, f = -sqrt(2)) - used directly
below as the closed-form check, continuing from the maximum's own
side.
"""

import math

from bifpy import _capi, _process, results


def _sphere_constraint_func(state, parameters):
    x1 = state[0]
    p = parameters[0]
    return [x1 ** 2 + p ** 2 - 1]


def _sphere_constraint_stpnt(state, parameters, normalized_time):
    parameters[0] = 0.0
    state[0] = 1.0


def _sphere_constraint_fopt(state, parameters):
    x1 = state[0]
    p = parameters[0]
    return x1 + p


def _sphere_constraint_settings():
    return dict(
        ips=_capi.IPS_OPTIMIZATION,
        ndim=1, nicu=2, npar=_capi.OBJECTIVE_FUNCTION_PARAMETER_INDEX_1_BASED,
        nbc=0, nint=0, nmx=100,
        ntst=20, ncol=4, iad=3,
        ilp=1, isp=1, iads=1, itmx=8, itnw=5, nwtn=3, jac=0,
        ds=0.01, dsmin=0.0001, dsmax=0.1,
        rl0=-1e300, rl1=1e300, a0=-1e300, a1=1e300,
        epsl=1e-7, epsu=1e-7, epss=1e-5,
        iid=0, iplt=0,
    )


def _run():
    return _process.run_continuation(
        _sphere_constraint_func, _sphere_constraint_stpnt, _sphere_constraint_settings(),
        icu=[_capi.OBJECTIVE_FUNCTION_PARAMETER_INDEX_1_BASED, 1],
        fopt=_sphere_constraint_fopt,
    )


def test_fold_found_at_the_exact_lagrange_multiplier_extremum():
    result = _run()
    branch = result.branches[0]
    assert len(branch.points) > 5

    fold_points = [point for point in branch.points if point.point_type == results.PointType.FOLD]
    assert len(fold_points) == 1
    fold = fold_points[0]

    objective_value = fold.parameters[0]
    p = fold.parameters[1]
    x1 = fold.state[0]

    assert math.isclose(objective_value, math.sqrt(2), abs_tol=1e-5)
    assert math.isclose(p, 1 / math.sqrt(2), abs_tol=1e-5)
    assert math.isclose(x1, 1 / math.sqrt(2), abs_tol=1e-5)


def test_objective_tracked_in_par10_matches_fopt_at_every_point():
    result = _run()
    for point in result.branches[0].points:
        objective_value = point.parameters[0]
        p = point.parameters[1]
        x1 = point.state[0]
        # PAR(10) is driven to equal fopt's own value at every point,
        # not just at the fold - this is what makes a fold in PAR(10)
        # meaningful as an extremum of the objective in the first
        # place
        assert math.isclose(objective_value, x1 + p, abs_tol=1e-6)
        # the constraint itself is satisfied at every point too
        assert math.isclose(x1 ** 2 + p ** 2, 1.0, abs_tol=1e-6)
