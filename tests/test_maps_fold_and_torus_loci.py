"""End-to-end test of restart_continuation for a map (IPS_MAP, IPS=-1)
tracing a FOLD locus and a TORUS (Neimark-Sacker) locus in two
parameters - the two special-point kinds
tests/test_maps_restart_continuation.py's own period-doubling locus
test left untried (see docs/TODO.md's "Sub-feature gaps" section,
Maps entry: "Fold and Neimark-Sacker loci for maps were not separately
tried... expected to work via the same underlying dispatch, but
unconfirmed").

Both turned out to need no new bifpy machinery at all - confirmed
empirically, not assumed: the same single-call restart_continuation
shape test_maps_restart_continuation.py's own period-doubling locus
already established (maps dispatch through the same AUTODS/AUTOAE-
family machinery algebraic and equilibrium continuations use, with no
"generating starting data" sub-run) works unchanged for both FOLD and
TORUS.

**FOLD**: a genuinely nonlinear map with an actual turning point (the
logistic map's own trivial/nontrivial branches only ever cross
transcritically, never fold - see test_maps.py's own docstring for
why that model can't exercise this):

    u^(k+1) = mu*u^2 + c

Its fixed points solve mu*u^2 - u + c = 0, i.e.
u = (1 +/- sqrt(1 - 4*mu*c)) / (2*mu); the two roots merge (a fold, in
the map-iteration sense - Auto-07p's own PointType.FOLD, code LP) when
the discriminant vanishes, at the closed-form locus

    c = 1 / (4*mu)

with multiplier (the map's own derivative) 2*mu*u = 1 exactly there -
independently confirmed by direct substitution, not merely asserted.

**TORUS**: a linear rotation-and-scaling map,

    u1^(k+1) = r*a*(cos(theta)*u1 - sin(theta)*u2)
    u2^(k+1) = r*a*(sin(theta)*u1 + cos(theta)*u2)

(theta = pi/3 fixed - a non-resonant angle away from any of Auto-07p's
own separately-flagged low-order 1:1/1:2/1:3/1:4 resonances, avoiding
ambiguity between plain TORUS and a resonance-specific PointType). The
origin is a fixed point for every r, a, with multipliers exactly
r*a*exp(+/-i*theta) - a genuine Neimark-Sacker (torus) bifurcation,
where a complex-conjugate multiplier pair crosses the unit circle,
wherever

    r*a = 1

a closed-form 2-parameter locus, checked directly below (a purely
linear model is sufficient here: Auto-07p's own multiplier computation
is exact linearization at the fixed point regardless of any
nonlinearity elsewhere, and this model's own fixed point stays at the
origin identically for every r/a, so no nonlinear terms are needed to
pin it down - the same reasoning test_maps.py's own docstring already
applies to why func returns the next iterate directly).
"""

import math

from bifpy import _capi, _process, results


def _fold_func(state, parameters):
    u = state[0]
    mu, c = parameters[0], parameters[1]
    return [mu * u ** 2 + c]


def _fold_stpnt(state, parameters, normalized_time):
    parameters[0] = 1.0
    parameters[1] = 0.0
    state[0] = 0.0


def _fold_settings():
    return dict(
        ips=_capi.IPS_MAP,
        ndim=1, nicu=1, npar=2, nmx=200,
        ntst=10, ncol=4, iad=3,
        ilp=1, isp=2, iads=1, itmx=8, itnw=5, nwtn=3, jac=0,
        ds=0.01, dsmin=0.0001, dsmax=0.02,
        rl0=-1e300, rl1=1e300, a0=-1e300, a1=1e300,
        epsl=1e-7, epsu=1e-7, epss=1e-5,
        iid=2, iplt=0,
    )


def _predicted_fold_c(mu):
    return 1.0 / (4.0 * mu)


def test_restart_continuation_traces_the_map_fold_locus():
    settings = _fold_settings()
    # c is the primary continuation parameter (icu=[2]) so the run
    # starts at the trivial fixed point u=0, c=0 and grows c towards
    # the fold at c=0.25 (mu fixed at 1) - see this module's own
    # docstring for the closed form.
    result = _process.run_continuation(_fold_func, _fold_stpnt, settings, icu=[2])

    fold = next(
        point for branch in result.branches for point in branch.points
        if point.point_type == results.PointType.FOLD
    )
    assert math.isclose(fold.parameters[0], _predicted_fold_c(1.0), rel_tol=1e-5)
    assert math.isclose(fold.state[0], 0.5, abs_tol=1e-4)
    assert fold.map_multipliers is not None
    assert math.isclose(fold.map_multipliers[0].real, 1.0, abs_tol=1e-4)
    assert fold.tangent is not None
    assert fold.all_parameters is not None

    restart_settings = dict(settings)
    restart_settings["nicu"] = 2
    icu2 = [2, 1]  # c (the original run's own parameter) first, then mu
    locus = _process.restart_continuation(
        _fold_func, restart_settings, icu=icu2, restart_point=fold,
    )

    assert len(locus.branches) == 1
    branch = locus.branches[0]
    assert len(branch.points) > 10

    for point in branch.points:
        c, mu = point.parameters
        assert mu > 0
        assert math.isclose(c, _predicted_fold_c(mu), rel_tol=1e-5)
        # a locus continuation's own points are REGULAR with respect to
        # the extended (fold-condition-augmented) system, not FOLD
        # again - the same distinction test_restart_continuation.py's
        # own cusp-fold-locus test already documents
        assert point.point_type in (results.PointType.REGULAR, results.PointType.END_POINT)

    labeled_points = branch.labeled_points
    assert labeled_points
    for point in labeled_points:
        assert point.tangent is not None
        assert point.all_parameters is not None
        assert set(icu2) <= set(point.tangent.active_parameters)


_THETA = math.pi / 3


def _torus_func(state, parameters):
    u1, u2 = state[0], state[1]
    scale = parameters[0] * parameters[1]
    return [
        scale * (math.cos(_THETA) * u1 - math.sin(_THETA) * u2),
        scale * (math.sin(_THETA) * u1 + math.cos(_THETA) * u2),
    ]


def _torus_stpnt(state, parameters, normalized_time):
    parameters[0] = 0.5
    parameters[1] = 1.0
    state[0] = 0.0
    state[1] = 0.0


def _torus_settings():
    return dict(
        ips=_capi.IPS_MAP,
        ndim=2, nicu=1, npar=2, nmx=200,
        ntst=10, ncol=4, iad=3,
        ilp=0, isp=2, iads=1, itmx=8, itnw=5, nwtn=3, jac=0,
        ds=0.01, dsmin=0.0001, dsmax=0.02,
        rl0=-1e300, rl1=1e300, a0=-1e300, a1=1e300,
        epsl=1e-7, epsu=1e-7, epss=1e-5,
        iid=2, iplt=0,
    )


def test_restart_continuation_traces_the_map_torus_locus():
    settings = _torus_settings()
    # a is held fixed at 1 for the cold-start run (icu=[1]), so the
    # torus bifurcation must be found exactly at r=1.
    result = _process.run_continuation(_torus_func, _torus_stpnt, settings, icu=[1])

    torus = next(
        point for branch in result.branches for point in branch.points
        if point.point_type == results.PointType.TORUS
    )
    assert math.isclose(torus.parameters[0], 1.0, abs_tol=1e-4)
    assert torus.map_multipliers is not None
    assert len(torus.map_multipliers) == 2
    expected = complex(math.cos(_THETA), math.sin(_THETA))
    assert any(
        math.isclose(value.real, expected.real, abs_tol=1e-4)
        and math.isclose(abs(value.imag), abs(expected.imag), abs_tol=1e-4)
        for value in torus.map_multipliers
    )
    assert torus.tangent is not None
    assert torus.all_parameters is not None

    restart_settings = dict(settings)
    restart_settings["nicu"] = 2
    icu2 = [1, 2]
    locus = _process.restart_continuation(
        _torus_func, restart_settings, icu=icu2, restart_point=torus,
    )

    assert len(locus.branches) == 1
    branch = locus.branches[0]
    assert len(branch.points) > 10

    for point in branch.points:
        r, a = point.parameters
        assert math.isclose(r * a, 1.0, abs_tol=1e-4)
        assert point.point_type in (results.PointType.REGULAR, results.PointType.END_POINT)

    labeled_points = branch.labeled_points
    assert labeled_points
    for point in labeled_points:
        assert point.tangent is not None
        assert point.all_parameters is not None
        assert set(icu2) <= set(point.tangent.active_parameters)
        # Auto-07p's own extended system for a torus locus auto-appends
        # the critical rotation angle theta itself (PAR(12) here) -
        # confirmed to stay fixed at this model's own constant theta
        # throughout the locus, the same way a Hopf locus's own
        # auto-appended period tracks the bifurcating orbit
        # (test_restart_continuation.py's own Brusselator test)
        assert math.isclose(point.all_parameters[11], _THETA, rel_tol=1e-5)
