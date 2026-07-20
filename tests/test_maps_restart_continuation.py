"""End-to-end test of restart_continuation for a map (IPS_MAP,
IPS=-1) - continuing the *locus* of a period-doubling bifurcation in
two parameters, the same idea already verified for algebraic,
equilibrium, periodic-orbit and general-BVP continuations elsewhere
(see tests/test_restart_continuation.py and
tests/test_general_bvp_restart_continuation.py), now extended to
maps.

Unlike the periodic-orbit/general-BVP case, this needs only a single
restart_continuation call, not two - confirmed empirically, not
assumed: maps dispatch through the same AUTODS/AUTOAE-family
machinery algebraic and equilibrium continuations use (see
tests/test_maps.py's own docstring), not the AUTOBV-family extended-
system machinery periodic orbits and general BVP use, so there is no
"generating starting data" sub-run to go through first - the same
single-call shape the existing algebraic/equilibrium locus tests in
test_restart_continuation.py already have.

The model extends the logistic map already used and verified in
test_maps.py (period-doubling at mu=3 exactly, for the standard
one-parameter family) with a second parameter, a linear term:

    u^(k+1) = mu*u^(k)*(1 - u^(k)) + c*u^(k)

Its nontrivial fixed point is u* = (mu+c-1)/mu (by direct substitution
into u* = mu*u*(1-u*) + c*u*), with multiplier (derivative)
mu*(1-2*u*) + c = -mu-c+2 (worked out by hand below, not just
asserted):

    f'(u) = mu*(1 - 2*u) + c
    f'(u*) = mu - 2*mu*u* + c = mu - 2*(mu+c-1) + c = -mu - c + 2

Period-doubling occurs where the multiplier is exactly -1:
-mu-c+2 = -1, i.e. mu + c = 3 - a genuine, independently-derived
closed-form 2-parameter locus, checked directly against the traced
locus below rather than merely asserted from the derivation. Setting
c=0 recovers exactly test_maps.py's own already-verified mu=3 result,
an extra internal consistency check.
"""

import math

from bifpy import _capi, _process, results


def _func(state, parameters):
    u = state[0]
    mu, c = parameters[0], parameters[1]
    return [mu * u * (1 - u) + c * u]


def _stpnt(state, parameters, normalized_time):
    parameters[0] = 0.5
    parameters[1] = 0.0
    state[0] = 0.0


def _settings():
    return dict(
        ips=_capi.IPS_MAP,
        ndim=1, nicu=1, npar=2, nmx=200,
        ntst=10, ncol=4, iad=3,
        ilp=0, isp=2, iads=1, itmx=8, itnw=5, nwtn=3, jac=0,
        ds=0.02, dsmin=0.001, dsmax=0.05,
        rl0=-1e300, rl1=4.0, a0=-1e300, a1=1e300,
        epsl=1e-7, epsu=1e-7, epss=1e-5,
        iid=0, iplt=0,
    )


def test_restart_continuation_traces_the_period_doubling_locus():
    settings = _settings()
    result = _process.run_continuation(_func, _stpnt, settings, icu=[1])

    # Auto-07p's own automatic branch-switching (see test_maps.py's
    # own docstring) lands on the nontrivial fixed point's family as
    # the run's second branch, where the period-doubling bifurcation
    # is found - c is fixed at 0 for this run, so this must match
    # test_maps.py's own already-verified mu=3 result exactly.
    assert len(result.branches) >= 2
    period_doubling = next(
        point for point in result.branches[1].points
        if point.point_type == results.PointType.PERIOD_DOUBLING
    )
    assert math.isclose(period_doubling.parameters[0], 3.0, abs_tol=1e-5)
    assert period_doubling.tangent is not None
    assert period_doubling.all_parameters is not None

    restart_settings = dict(settings)
    restart_settings["nicu"] = 2
    icu2 = [1, 2]

    locus = _process.restart_continuation(
        _func, restart_settings, icu=icu2, restart_point=period_doubling,
    )

    assert len(locus.branches) == 1
    branch = locus.branches[0]
    assert len(branch.points) > 10

    for point in branch.points:
        mu, c = point.parameters
        assert math.isclose(mu + c, 3.0, rel_tol=1e-6)

    labeled_points = branch.labeled_points
    assert labeled_points
    for point in labeled_points:
        assert point.tangent is not None
        assert point.all_parameters is not None
        assert set(icu2) <= set(point.tangent.active_parameters)
