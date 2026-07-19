"""End-to-end test of continuing solutions of a general boundary value
problem (Auto-07p's IPS_GENERAL_BVP, its IPS=4) - bifpy's third new
problem type, after maps (see tests/test_maps.py).

The model is Bratu's equation, u''(x) + lambda*e^u(x) = 0 for x in
[0, 1], with Dirichlet boundary conditions u(0) = u(1) = 0 - the same
model Auto-07p's own "exp" demo uses (see examples/auto/README.md/
docs/TODO.md for the demo correspondence), written as a first-order
system:

    u'(x) = v(x)
    v'(x) = -lambda * exp(u(x))

with boundary conditions u(0) = 0, u(1) = 0 supplied via a bcnd
callback (see bifpy._worker's own docstring for its convention) - the
new callback this problem type needs, unlike every problem type bifpy
supported before it.

This is a genuinely famous test problem (the "Bratu problem"): for
lambda below a critical value lambda_c, it has two solutions; above
lambda_c, none; at exactly lambda_c, the two solutions merge in a
fold (turning point) - a textbook nonlinear-BVP bifurcation, and
lambda_c is known in closed form. The version most commonly quoted
(and reproduced by Auto-07p's own "exp" demo) is
lambda_c = 8*mu**2*exp(-2*mu)/(1+exp(-2*mu))**2 evaluated at the
specific mu solving mu*tanh(mu) = 1 - equivalently, and far more
recognizably, lambda_c ~= 3.513830719 - used directly below as the
closed-form check.
"""

import math

from bifpy import _capi, _process, results

_BRATU_CRITICAL_LAMBDA = 3.513830719


def _bratu_func(state, parameters):
    u, v = state[0], state[1]
    lam = parameters[0]
    return [v, -lam * math.exp(u)]


def _bratu_stpnt(state, parameters, normalized_time):
    parameters[0] = 0.0
    state[0] = 0.0
    state[1] = 0.0


def _bratu_bcnd(state_at_left, state_at_right, parameters):
    return [state_at_left[0], state_at_right[0]]


def _bratu_settings():
    return dict(
        ips=_capi.IPS_GENERAL_BVP,
        ndim=2, nicu=1, npar=1, nbc=2, nint=0, nmx=100,
        ntst=10, ncol=4, iad=3,
        ilp=1, isp=1, iads=1, itmx=8, itnw=5, nwtn=3, jac=0,
        ds=0.01, dsmin=0.001, dsmax=0.2,
        rl0=-1e300, rl1=1e300, a0=-1e300, a1=1e300,
        epsl=1e-7, epsu=1e-7, epss=1e-4,
        iid=0, iplt=0,
    )


def test_fold_found_at_the_known_critical_lambda():
    result = _process.run_continuation(
        _bratu_func, _bratu_stpnt, _bratu_settings(), icu=[1], bcnd=_bratu_bcnd,
    )
    branch = result.branches[0]
    assert len(branch.points) > 5

    fold_points = [
        point for point in branch.points
        if point.point_type == results.PointType.FOLD
    ]
    assert len(fold_points) == 1
    lam = fold_points[0].parameters[0]
    assert math.isclose(lam, _BRATU_CRITICAL_LAMBDA, abs_tol=1e-6)


def test_two_solution_branches_bracket_the_fold():
    result = _process.run_continuation(
        _bratu_func, _bratu_stpnt, _bratu_settings(), icu=[1], bcnd=_bratu_bcnd,
    )
    branch = result.branches[0]

    # below the fold, lambda increases monotonically along the branch
    # (the "first" of the Bratu problem's two solutions); beyond it,
    # lambda decreases again (the "second" solution, folding back) -
    # continuing past the fold and finding lambda heading back down is
    # itself a check that the fold was genuinely found, not just
    # mislabeled somewhere else on a monotonic branch
    lambdas = [point.parameters[0] for point in branch.points]
    fold_index = next(
        index for index, point in enumerate(branch.points)
        if point.point_type == results.PointType.FOLD
    )
    assert all(b >= a for a, b in zip(lambdas[:fold_index], lambdas[1:fold_index + 1]))
    assert lambdas[fold_index + 5] < lambdas[fold_index]
