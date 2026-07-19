"""End-to-end test of the restart continuation path: writing a
from-scratch (never copied) Auto-07p restart record via
bifpy._parsing.write_restart_record, the bind(c) shim's bifpy_restart
subroutine (auto/capi/bifpy_capi.f90) driving Auto-07p's own IRS
restart mechanism, and bifpy._process.restart_continuation tying it
together - continuing the *locus* of a fold in two parameters, rather
than a plain solution branch in one.

The model is the textbook cusp normal form:

    mu + lambda*x - x^3 = 0

For lambda > 0, this has exactly two folds (turning points in x as mu
varies), at x = +/- sqrt(lambda/3), where the fold curve in the
(mu, lambda) plane is known in closed form:

    mu = +/- (2 / (3*sqrt(3))) * lambda**1.5

This is a standard example in bifurcation theory (the boundary of the
cusp catastrophe's two-solution region) and, because it has an exact
closed-form fold curve, is a good check of bifpy's restart numerics
rather than just a check that nothing crashes.
"""

import math

import pytest

from bifpy import _capi, _process, results


def _func(state, parameters):
    x = state[0]
    mu, lam = parameters[0], parameters[1]
    return [mu + lam * x - x ** 3]


def _stpnt(state, parameters, normalized_time):
    state[0] = 0.0
    parameters[0] = 0.0
    parameters[1] = 1.0


def _default_settings():
    return dict(
        ips=_capi.IPS_ALGEBRAIC_SYSTEM,
        ndim=1, nicu=1, npar=2, nmx=100,
        ntst=20, ncol=4, iad=3,
        ilp=1, isp=2, iads=1, itmx=9, itnw=5, nwtn=3, jac=0,
        ds=0.1, dsmin=0.001, dsmax=0.5,
        rl0=-1.0, rl1=1.0, a0=-1e300, a1=1e300,
        epsl=1e-7, epsu=1e-7, epss=1e-5,
    )


def _predicted_fold_mu(lam):
    return (2 / (3 * math.sqrt(3))) * lam ** 1.5


def test_restart_continuation_traces_the_cusp_fold_locus():
    settings = _default_settings()
    result = _process.run_continuation(_func, _stpnt, settings, icu=[1])

    fold = next(
        point
        for branch in result.branches
        for point in branch.points
        if point.point_type == results.PointType.FOLD
    )
    assert math.isclose(fold.parameters[0], _predicted_fold_mu(1.0), rel_tol=1e-6)
    assert fold.tangent is not None
    assert fold.all_parameters == (fold.parameters[0], 1.0)

    restart_settings = dict(settings)
    restart_settings["nicu"] = 2
    restart_settings["rl0"] = -100.0
    restart_settings["rl1"] = 100.0
    locus = _process.restart_continuation(
        _func, restart_settings, icu=[1, 2], restart_point=fold,
    )

    assert len(locus.branches) == 1
    branch = locus.branches[0]
    assert len(branch.points) > 10

    for point in branch.points:
        mu, lam = point.parameters[0], point.parameters[1]
        assert lam > 0
        assert math.isclose(mu, _predicted_fold_mu(lam), rel_tol=1e-6)
        # points along a locus continuation are REGULAR with respect to
        # the *extended* (fold-condition-augmented) system being
        # solved now - not FOLD again. A FOLD-typed point here would
        # mean the extended system itself has a turning point, a
        # different (codimension-2) phenomenon this run never reaches.
        assert point.point_type in (results.PointType.REGULAR, results.PointType.END_POINT)

    labeled_points = branch.labeled_points
    assert labeled_points
    for point in labeled_points:
        assert point.tangent is not None
        assert point.all_parameters is not None
        assert point.all_parameters == point.parameters
        assert point.tangent.active_parameters == (1, 2)
        assert len(point.tangent.parameters) == 2
        # Continuing a fold's *locus* solves an augmented system (the
        # original equation plus the fold condition itself) with more
        # unknowns than the original model has state variables - so
        # the tangent's state component is longer than point.state
        # (which still only reports the original model's state, as
        # fort.7 itself does). Not asserting an exact length here since
        # that augmented size is an Auto-07p implementation detail,
        # not something bifpy's own settings determine directly.
        assert len(point.tangent.state) >= len(point.state)


def test_restart_continuation_rejects_unsupported_ips():
    settings = _default_settings()
    settings["ips"] = _capi.IPS_PERIODIC_ORBIT

    fake_point = results.SolutionPoint(
        branch_number=1, point_number=1, point_type=results.PointType.FOLD,
        point_type_code=2, label=1, parameters=(0.0,), state=(0.0,),
        solution_measure=0.0,
    )

    with pytest.raises(ValueError, match="not a problem type restart_continuation"):
        _process.restart_continuation(
            _func, settings, icu=[1, 2], restart_point=fake_point,
        )
