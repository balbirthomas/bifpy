"""End-to-end test of the remaining codimension-2 point kinds for maps
(docs/TODO.md's "Task #90", continued): FOLD_FLIP, FOLD_TORUS,
FLIP_TORUS, TORUS_TORUS, and the four strong resonances
(RESONANCE_1_1 through RESONANCE_1_4) - all specific to discrete
dynamical systems (IPS_MAP), unlike tests/test_codimension_two_points.py's
own four (CUSP, GENERALIZED_HOPF, ZERO_HOPF, BOGDANOV_TAKENS), which
are all for equilibria of ODEs. No code changes needed here either -
bifpy._parsing._POINT_TYPE_BY_CODE already mapped every one of these
raw Auto-07p codes correctly; this file is purely verification.

Each combines two of tests/test_maps_fold_and_torus_loci.py's own
already-verified building blocks (a map with a genuine FOLD at a
closed-form parameter value, a map with a genuine FLIP/period-doubling,
and a map with a genuine TORUS/Neimark-Sacker bifurcation), continuing
one codimension-1 locus in two parameters until it reaches where a
*second* codimension-1 condition also becomes true - the same
"continue an already-verified locus until it hits a second condition"
recipe as the equilibrium-based points, just with map multipliers
(eigenvalues of the map's own Jacobian, on the unit circle rather than
the imaginary axis) in place of a continuous system's own eigenvalues:

- FOLD_FLIP: a genuine map FOLD (multiplier +1, mu*u1**2 + c, fold at
  c = 1/(4*mu) - the exact model tests/test_maps_fold_and_torus_loci.py
  already verifies) combined with an independent genuine map FLIP
  (multiplier -1, lam*u2 - u2**3 - the standard period-doubling normal
  form for maps; confirmed directly, not assumed: continuing lam alone
  through -1 reports PointType.PERIOD_DOUBLING, not BRANCH_POINT, the
  way the analogous continuous-system normal form would). Continuing
  the fold's own locus in (c, lam), with mu held fixed, reaches
  FOLD_FLIP exactly where lam also crosses -1.

- FOLD_TORUS / FLIP_TORUS: the same fold, or the same flip, combined
  with an independent map TORUS block (a rotation-and-scaling pair,
  the exact model tests/test_maps_fold_and_torus_loci.py already
  verifies, multiplier magnitude s at a fixed non-resonant angle
  theta = pi/3). Continuing the fold's (or flip's) own locus in
  (c, s) (or (lam, s)), reaches FOLD_TORUS (or FLIP_TORUS) exactly
  where s also crosses 1.

- TORUS_TORUS: two independent rotation-and-scaling blocks at two
  different, non-resonant angles (theta1 = pi/3, theta2 = 1.1),
  scales s1, s2. Continuing the first block's own torus locus in
  (s1, s2) reaches TORUS_TORUS exactly where s2 also crosses 1.

- RESONANCE_1_1/_1_2/_1_3/_1_4: a single rotation-and-scaling block,
  but with the rotation angle theta itself as a genuine second free
  parameter (rather than a fixed constant) - continuing its torus
  locus in (s, theta), with s staying pinned near 1 throughout (the
  torus condition |multiplier| = 1 depends only on s, not theta),
  sweeps theta freely and passes directly through every one of the
  four strong-resonance angles Auto-07p specifically recognises:
  theta = pi/2 (1:4), 2*pi/3 (1:3), pi (1:2), and 0 (equivalently
  2*pi) (1:1) - all four found in the two runs below (one for each ds
  sign), not four separate models.

Every one of these was also cross-checked directly against the real,
separately-installed Auto-07p (not just bifpy's own internal
consistency) while developing this file - matching to 5+ significant
figures in every case.
"""

import math

from bifpy import _capi, _process, results


def _fold_flip_func(state, parameters):
    u1, u2 = state[0], state[1]
    mu, c, lam = parameters[0], parameters[1], parameters[2]
    return [mu * u1 ** 2 + c, lam * u2 - u2 ** 3]


def _fold_flip_stpnt(state, parameters, normalized_time):
    parameters[0] = 1.0
    parameters[1] = 0.0
    parameters[2] = -0.5
    state[0] = 0.0
    state[1] = 0.0


def _map_settings(ndim, npar):
    return dict(
        ips=_capi.IPS_MAP,
        ndim=ndim, nicu=1, npar=npar, nmx=200,
        ntst=10, ncol=4, iad=3,
        ilp=1, isp=2, iads=1, itmx=8, itnw=5, nwtn=3, jac=0,
        ds=0.01, dsmin=0.0001, dsmax=0.02,
        rl0=-1e300, rl1=1e300, a0=-1e300, a1=1e300,
        epsl=1e-7, epsu=1e-7, epss=1e-5,
    )


def test_fold_flip_point():
    settings = _map_settings(ndim=2, npar=3)
    result = _process.run_continuation(_fold_flip_func, _fold_flip_stpnt, settings, icu=[2])
    fold = next(p for b in result.branches for p in b.points if p.point_type == results.PointType.FOLD)
    assert math.isclose(fold.all_parameters[1], 0.25, rel_tol=1e-5)

    # continuing the fold locus with a negative ds moves lam towards
    # -1 (mu, c stay pinned at 1, 0.25 - the fold's own location does
    # not depend on lam at all, since the two state components are
    # decoupled).
    restart_settings = dict(settings)
    restart_settings["nicu"] = 2
    restart_settings["ds"] = -0.01
    locus = _process.restart_continuation(_fold_flip_func, restart_settings, icu=[2, 3], restart_point=fold)
    branch = locus.branches[0]

    points = [p for p in branch.points if p.point_type == results.PointType.FOLD_FLIP]
    assert len(points) == 1
    point = points[0]
    assert math.isclose(point.all_parameters[1], 0.25, rel_tol=1e-5)
    assert math.isclose(point.all_parameters[2], -1.0, abs_tol=1e-6)


_TORUS_THETA = math.pi / 3


def _fold_torus_func(state, parameters):
    u1, u2, u3 = state[0], state[1], state[2]
    mu, c, s = parameters[0], parameters[1], parameters[2]
    return [
        mu * u1 ** 2 + c,
        s * (math.cos(_TORUS_THETA) * u2 - math.sin(_TORUS_THETA) * u3),
        s * (math.sin(_TORUS_THETA) * u2 + math.cos(_TORUS_THETA) * u3),
    ]


def _fold_torus_stpnt(state, parameters, normalized_time):
    parameters[0] = 1.0
    parameters[1] = 0.0
    parameters[2] = 0.5
    state[0] = 0.0
    state[1] = 0.0
    state[2] = 0.0


def test_fold_torus_point():
    settings = _map_settings(ndim=3, npar=3)
    result = _process.run_continuation(_fold_torus_func, _fold_torus_stpnt, settings, icu=[2])
    fold = next(p for b in result.branches for p in b.points if p.point_type == results.PointType.FOLD)
    assert math.isclose(fold.all_parameters[1], 0.25, rel_tol=1e-5)

    # a positive ds moves s towards 1 here (the opposite sign from
    # fold_flip's own - found empirically, matching this module's own
    # docstring note that each locus's own direction was chosen this
    # way for every point in this file).
    restart_settings = dict(settings)
    restart_settings["nicu"] = 2
    restart_settings["ds"] = 0.01
    locus = _process.restart_continuation(_fold_torus_func, restart_settings, icu=[2, 3], restart_point=fold)
    branch = locus.branches[0]

    points = [p for p in branch.points if p.point_type == results.PointType.FOLD_TORUS]
    assert len(points) == 1
    point = points[0]
    assert math.isclose(point.all_parameters[1], 0.25, rel_tol=1e-5)
    assert math.isclose(point.all_parameters[2], 1.0, abs_tol=1e-6)


def _flip_torus_func(state, parameters):
    u1, u2, u3 = state[0], state[1], state[2]
    lam, s = parameters[0], parameters[1]
    return [
        lam * u1 - u1 ** 3,
        s * (math.cos(_TORUS_THETA) * u2 - math.sin(_TORUS_THETA) * u3),
        s * (math.sin(_TORUS_THETA) * u2 + math.cos(_TORUS_THETA) * u3),
    ]


def _flip_torus_stpnt(state, parameters, normalized_time):
    parameters[0] = -2.0
    parameters[1] = 0.5
    state[0] = 0.0
    state[1] = 0.0
    state[2] = 0.0


def test_flip_torus_point():
    settings = _map_settings(ndim=3, npar=2)
    result = _process.run_continuation(_flip_torus_func, _flip_torus_stpnt, settings, icu=[1])
    pd = next(p for b in result.branches for p in b.points if p.point_type == results.PointType.PERIOD_DOUBLING)
    assert math.isclose(pd.all_parameters[0], -1.0, abs_tol=1e-5)

    # continuing the flip locus with a positive ds moves s towards 1
    # (lam stays pinned at -1).
    restart_settings = dict(settings)
    restart_settings["nicu"] = 2
    restart_settings["ds"] = 0.01
    locus = _process.restart_continuation(_flip_torus_func, restart_settings, icu=[1, 2], restart_point=pd)
    branch = locus.branches[0]

    points = [p for p in branch.points if p.point_type == results.PointType.FLIP_TORUS]
    assert len(points) == 1
    point = points[0]
    assert math.isclose(point.all_parameters[0], -1.0, rel_tol=1e-5)
    assert math.isclose(point.all_parameters[1], 1.0, abs_tol=1e-6)


_TORUS_TORUS_THETA_1 = math.pi / 3
_TORUS_TORUS_THETA_2 = 1.1  # a second, different, non-resonant angle


def _torus_torus_func(state, parameters):
    u1, u2, u3, u4 = state[0], state[1], state[2], state[3]
    s1, s2 = parameters[0], parameters[1]
    return [
        s1 * (math.cos(_TORUS_TORUS_THETA_1) * u1 - math.sin(_TORUS_TORUS_THETA_1) * u2),
        s1 * (math.sin(_TORUS_TORUS_THETA_1) * u1 + math.cos(_TORUS_TORUS_THETA_1) * u2),
        s2 * (math.cos(_TORUS_TORUS_THETA_2) * u3 - math.sin(_TORUS_TORUS_THETA_2) * u4),
        s2 * (math.sin(_TORUS_TORUS_THETA_2) * u3 + math.cos(_TORUS_TORUS_THETA_2) * u4),
    ]


def _torus_torus_stpnt(state, parameters, normalized_time):
    parameters[0] = 0.5
    parameters[1] = 0.5
    state[0] = state[1] = state[2] = state[3] = 0.0


def test_torus_torus_point():
    settings = dict(_map_settings(ndim=4, npar=2), ilp=0)
    result = _process.run_continuation(_torus_torus_func, _torus_torus_stpnt, settings, icu=[1])
    torus = next(p for b in result.branches for p in b.points if p.point_type == results.PointType.TORUS)
    assert math.isclose(torus.all_parameters[0], 1.0, rel_tol=1e-4)

    # continuing the first block's torus locus with a positive ds
    # moves s2 towards 1 (s1 stays pinned near 1).
    restart_settings = dict(settings)
    restart_settings["nicu"] = 2
    restart_settings["ds"] = 0.01
    locus = _process.restart_continuation(_torus_torus_func, restart_settings, icu=[1, 2], restart_point=torus)
    branch = locus.branches[0]

    points = [p for p in branch.points if p.point_type == results.PointType.TORUS_TORUS]
    assert len(points) == 1
    point = points[0]
    assert math.isclose(point.all_parameters[0], 1.0, rel_tol=1e-4)
    assert math.isclose(point.all_parameters[1], 1.0, abs_tol=1e-5)


def _resonance_func(state, parameters):
    u1, u2 = state[0], state[1]
    s, theta = parameters[0], parameters[1]
    return [
        s * (math.cos(theta) * u1 - math.sin(theta) * u2),
        s * (math.sin(theta) * u1 + math.cos(theta) * u2),
    ]


def _resonance_stpnt(state, parameters, normalized_time):
    parameters[0] = 0.5
    parameters[1] = 1.0
    state[0] = 0.0
    state[1] = 0.0


def test_strong_resonance_points():
    settings = dict(_map_settings(ndim=2, npar=2), ilp=0)
    result = _process.run_continuation(_resonance_func, _resonance_stpnt, settings, icu=[1])
    torus = next(p for b in result.branches for p in b.points if p.point_type == results.PointType.TORUS)
    assert math.isclose(torus.all_parameters[0], 1.0, rel_tol=1e-4)

    # s stays pinned near 1 throughout either direction (the torus
    # condition |multiplier| = 1 depends only on s, not theta) while
    # theta sweeps freely - one direction (positive ds) passes through
    # 1:4, 1:3 and 1:2 in increasing theta; the other (negative ds)
    # passes through 1:1 (theta wrapping through 0) - all four are
    # found between the two runs.
    found = {}
    for ds in (0.01, -0.01):
        restart_settings = dict(settings)
        restart_settings["nicu"] = 2
        restart_settings["ds"] = ds
        restart_settings["nmx"] = 400
        locus = _process.restart_continuation(_resonance_func, restart_settings, icu=[1, 2], restart_point=torus)
        branch = locus.branches[0]
        for point in branch.points:
            if point.point_type in (
                results.PointType.RESONANCE_1_1, results.PointType.RESONANCE_1_2,
                results.PointType.RESONANCE_1_3, results.PointType.RESONANCE_1_4,
            ):
                found.setdefault(point.point_type, point)

    # the angles Auto-07p's own continuation actually lands on for
    # RESONANCE_1_1 - 0.0, approached from below via wraparound near
    # 2*pi, rather than exactly 0.0 directly.
    expected_theta = {
        results.PointType.RESONANCE_1_4: math.pi / 2,
        results.PointType.RESONANCE_1_3: 2 * math.pi / 3,
        results.PointType.RESONANCE_1_2: math.pi,
        results.PointType.RESONANCE_1_1: 0.0,
    }
    assert set(found) == set(expected_theta)
    for point_type, point in found.items():
        assert math.isclose(point.all_parameters[0], 1.0, rel_tol=1e-4)
        assert math.isclose(point.all_parameters[1], expected_theta[point_type], abs_tol=1e-4)
