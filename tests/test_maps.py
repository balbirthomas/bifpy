"""End-to-end tests of continuing fixed points of a discrete dynamical
system (a map, Auto-07p's IPS_MAP, its IPS=-1) - bifpy's newest
problem type.

The model is the logistic map, u^(k+1) = mu*u^(k)*(1-u^(k)), the same
model Auto-07p's own "log" demo uses (see
examples/auto/README.md/docs/TODO.md for the demo correspondence).
Its bifurcation structure is textbook, closed-form material, which is
exactly why it is used here rather than a more "realistic" model - it
lets every value bifpy reports be checked against an exact, independently
known answer rather than merely "looks plausible":

- The trivial fixed point u=0 exists for every mu, with multiplier
  (the map's own Jacobian, a 1x1 matrix here, so just its own
  derivative) exactly mu*(1-2*0) = mu. It loses stability in a
  transcritical (branch point) bifurcation exactly at mu=1, where a
  second, nontrivial fixed point crosses it.

- That nontrivial fixed point is at u* = 1 - 1/mu (for mu > 1), with
  multiplier mu*(1-2*u*) = 2 - mu. It undergoes a period-doubling
  bifurcation - the first step of the logistic map's famous period-
  doubling route to chaos - exactly at mu=3 (multiplier = 2-3 = -1),
  where u* = 1 - 1/3 = 2/3.

A model's func for IPS_MAP returns the map's next iterate directly
(u^(k+1)), not a residual - Auto-07p's own maps.f90 (FNDS) subtracts
u internally to form the fixed-point equation f(u,p)-u=0 it actually
solves; see auto/capi/bifpy_capi.f90's own comments on IPS_MAP for
how this was confirmed by reading Auto-07p's source directly (FNDS,
not FUNI/SOLVAE, is where that subtraction happens - a genuinely
separate dispatch path, MODULE MAPS's AUTODS, from the one algebraic
systems and equilibria use).

Auto-07p's own automatic branch-switching (bifpy_capi.f90 always sets
mxbf > 0) means a single run_continuation call here returns more than
one branch: branch 1 is the trivial fixed point's own family (where
the transcritical bifurcation is found), and branch 2 is the family
Auto-07p automatically switches onto at that point (the nontrivial
fixed point's own family, where the period-doubling bifurcation is
found) - this is not bifpy's own restart_continuation machinery, just
Auto-07p's own built-in behavior for this problem type.
"""

import math

from bifpy import _capi, _process, results


def _logistic_map_func(state, parameters):
    u = state[0]
    mu = parameters[0]
    return [mu * u * (1 - u)]


def _logistic_map_stpnt(state, parameters, normalized_time):
    parameters[0] = 0.5
    state[0] = 0.0


def _logistic_map_settings(iid=2):
    return dict(
        ips=_capi.IPS_MAP,
        ndim=1, nicu=1, npar=1, nmx=200,
        ntst=10, ncol=4, iad=3,
        ilp=0, isp=2, iads=1, itmx=8, itnw=5, nwtn=3, jac=0,
        ds=0.02, dsmin=0.001, dsmax=0.05,
        rl0=-1e300, rl1=4.0, a0=-1e300, a1=1e300,
        epsl=1e-7, epsu=1e-7, epss=1e-5,
        iid=iid, iplt=0,
    )


def test_trivial_branch_multiplier_matches_closed_form():
    result = _process.run_continuation(
        _logistic_map_func, _logistic_map_stpnt, _logistic_map_settings(), icu=[1],
    )
    trivial_branch = result.branches[0]
    assert len(trivial_branch.points) > 5

    for point in trivial_branch.points:
        mu = point.parameters[0]
        assert point.state[0] == 0.0
        assert point.map_multipliers is not None
        assert point.eigenvalues is None
        assert point.floquet_multipliers is None
        assert len(point.map_multipliers) == 1
        assert math.isclose(point.map_multipliers[0].real, mu, abs_tol=1e-6)
        assert math.isclose(point.map_multipliers[0].imag, 0.0, abs_tol=1e-9)
        # stable exactly when |multiplier| < 1, away from the
        # bifurcation itself (mu = 1), where it is only ever
        # numerically close to one side or the other
        if mu < 1.0 - 1e-4:
            assert point.stability == results.Stability.STABLE
        elif mu > 1.0 + 1e-4:
            assert point.stability == results.Stability.UNSTABLE


def test_transcritical_bifurcation_found_at_mu_equals_one():
    result = _process.run_continuation(
        _logistic_map_func, _logistic_map_stpnt, _logistic_map_settings(), icu=[1],
    )
    trivial_branch = result.branches[0]
    branch_points = [
        point for point in trivial_branch.points
        if point.point_type == results.PointType.BRANCH_POINT
    ]
    assert len(branch_points) == 1
    assert math.isclose(branch_points[0].parameters[0], 1.0, abs_tol=1e-6)


def test_period_doubling_bifurcation_found_at_mu_equals_three():
    result = _process.run_continuation(
        _logistic_map_func, _logistic_map_stpnt, _logistic_map_settings(), icu=[1],
    )
    # Auto-07p's own automatic branch-switching lands on the nontrivial
    # fixed point's family as the run's second branch.
    assert len(result.branches) >= 2
    nontrivial_branch = result.branches[1]

    period_doubling_points = [
        point for point in nontrivial_branch.points
        if point.point_type == results.PointType.PERIOD_DOUBLING
    ]
    assert len(period_doubling_points) == 1
    point = period_doubling_points[0]

    mu = point.parameters[0]
    u = point.state[0]
    assert math.isclose(mu, 3.0, abs_tol=1e-5)
    assert math.isclose(u, 2.0 / 3.0, abs_tol=1e-5)

    assert point.map_multipliers is not None
    assert len(point.map_multipliers) == 1
    multiplier = point.map_multipliers[0]
    assert math.isclose(multiplier.real, -1.0, abs_tol=1e-4)
    assert math.isclose(multiplier.imag, 0.0, abs_tol=1e-9)

    # matches the closed-form fixed point and its multiplier directly,
    # independent of what Auto-07p itself reports
    expected_u = 1.0 - 1.0 / mu
    expected_multiplier = mu * (1.0 - 2.0 * expected_u)
    assert math.isclose(u, expected_u, abs_tol=1e-6)
    assert math.isclose(multiplier.real, expected_multiplier, abs_tol=1e-4)


def test_map_multipliers_absent_when_iid_left_at_default():
    result = _process.run_continuation(
        _logistic_map_func, _logistic_map_stpnt, _logistic_map_settings(iid=0), icu=[1],
    )
    for branch in result.branches:
        for point in branch.points:
            assert point.map_multipliers is None
