"""End-to-end test of codimension-2 point detection (docs/TODO.md's
"Task #90"): bifpy.results.PointType already defines BOGDANOV_TAKENS,
CUSP, ZERO_HOPF and GENERALIZED_HOPF, and bifpy._parsing's ITP-code
table (_POINT_TYPE_BY_CODE) already maps Auto-07p's own raw codes for
all of them - but until this file, none had ever actually been
triggered and checked end to end. Confirmed here: the underlying
mechanism needed no new code at all, exactly as docs/TODO.md's own
Task #90 entry suspected - four hand-built, standard textbook normal
forms are enough to trigger all four, each cross-checked directly
against the real, separately-installed Auto-07p (not just bifpy's own
internal consistency).

Each of the four follows the same recipe: continue an equilibrium
family in one parameter to find an ordinary codimension-1 special
point (a FOLD or a HOPF_BIFURCATION), then restart that point as a
*locus* in two parameters (bifpy._process.restart_continuation) and
continue it until it reaches a codimension-2 point - where a second
condition becomes true simultaneously with the first:

- CUSP: the classic cusp normal form, mu + lambda*x - x**3 = 0. For
  lambda > 0 this has two folds (turning points), at
  mu = +/- (2/(3*sqrt(3))) * lambda**1.5 - continuing that fold locus
  down to lambda = 0 reaches the point where the two folds merge into
  one, the cusp point itself, at (mu, lambda) = (0, 0).

- GENERALIZED_HOPF (Bautin): the planar Bautin/generalized-Hopf normal
  form in Cartesian coordinates,

      x' = mu*x - y + a*(x**2+y**2)*x - (x**2+y**2)**2*x
      y' = x + mu*y + a*(x**2+y**2)*y - (x**2+y**2)**2*y

  The origin is an equilibrium for every (mu, a), with a Hopf
  bifurcation at mu = 0 regardless of a - supercritical for a < 0,
  subcritical for a > 0 (a is exactly the sign-determining first
  Lyapunov coefficient of this normal form). a = 0 (together with
  mu = 0) is the Bautin point itself, where the criticality flips.

- ZERO_HOPF (fold-Hopf): a 3-state system combining an independent
  planar Hopf normal form (in x, y, parameter mu - always a Hopf at
  mu = 0) with a decoupled fold in a third variable
  (z' = nu + z**2, a fold at nu = 0 for any mu). Continuing the fold
  in z, then its own locus in (nu, mu), reaches the point where the
  Hopf pair (mu = 0) and the real zero eigenvalue (nu = 0) coincide,
  at (nu, mu) = (0, 0).

- BOGDANOV_TAKENS: the standard Bogdanov-Takens unfolding,

      x' = y
      y' = beta1 + beta2*x + x**2 - x*y

  Equilibria satisfy y = 0, beta1 + beta2*x + x**2 = 0, with Jacobian
  trace -x and determinant -(beta2 + 2*x). x = 0 is an equilibrium
  exactly when beta1 = 0, where the trace is always 0 (a Hopf
  bifurcation, for beta2 < 0) - continuing that Hopf locus (beta1 = 0,
  beta2 varying) towards beta2 = 0 reaches the point where the
  determinant also vanishes: a double-zero eigenvalue, the
  Bogdanov-Takens point, at (beta1, beta2) = (0, 0).

  This model also demonstrates a real, confirmed-not-a-bifpy-bug
  numerical quirk worth knowing about, not just for this test: an
  *earlier* attempt at this same normal form tried reaching BT by
  continuing the *fold* locus instead (restarting from a FOLD rather
  than a HOPF_BIFURCATION) - built and run directly against the real,
  separately-installed Auto-07p too, not just bifpy - and neither
  bifpy nor real Auto-07p ever reported a BT point that way, even
  landing numerically at the exact same (0, 0) location: both simply
  reported an ordinary FOLD there instead. This is a genuine
  mathematical subtlety (the Jacobian has a true Jordan block exactly
  at a Bogdanov-Takens point, which can make the fold-locus's own
  extended system - which tracks a null eigenvector - behave
  degenerately there), not a bifpy gap - real Auto-07p's own source
  (auto/src/equilibrium.f90's FNBTEQ) confirms BT is only ever checked
  via two specific routes, "BT on Fold curve" or "BT on Hopf curve" -
  the Hopf-locus route below is the one that actually works for this
  particular normal form. The Hopf-locus continuation below also
  reports many spurious, near-machine-precision FOLD labels along the
  way (confirmed to reproduce identically in real Auto-07p too, not a
  bifpy artifact) - an expected consequence of beta1 staying pinned at
  essentially exactly 0 for the entire locus, letting ordinary
  floating-point noise cross zero repeatedly and trigger fold
  detection spuriously; only the final BOGDANOV_TAKENS point matters
  for what this test actually checks.

Every restart_continuation call below picked whichever ds sign (see
each test's own comment) actually moves toward the codimension-2 point
- found empirically for each model (the same closed-form locus can be
continued in either direction; only one direction reaches the point
within a reasonable number of steps in each case).
"""

import math

from bifpy import _capi, _process, results


def _cusp_func(state, parameters):
    x = state[0]
    mu, lam = parameters[0], parameters[1]
    return [mu + lam * x - x ** 3]


def _cusp_stpnt(state, parameters, normalized_time):
    state[0] = 0.0
    parameters[0] = 0.0
    parameters[1] = 1.0


def _cusp_settings():
    return dict(
        ips=_capi.IPS_EQUILIBRIUM,
        ndim=1, nicu=1, npar=2, nmx=100,
        ntst=5, ncol=4, iad=3,
        ilp=1, isp=2, iads=1, itmx=8, itnw=5, nwtn=3, jac=0,
        ds=0.01, dsmin=0.005, dsmax=0.1,
        rl0=-100.0, rl1=100.0, a0=-1e300, a1=1e300,
        epsl=1e-6, epsu=1e-6, epss=1e-4,
    )


def test_cusp_point():
    settings = _cusp_settings()
    result = _process.run_continuation(_cusp_func, _cusp_stpnt, settings, icu=[1])
    fold = next(p for b in result.branches for p in b.points if p.point_type == results.PointType.FOLD)
    assert math.isclose(fold.all_parameters[1], 1.0)

    # continuing the fold locus with a negative ds moves lambda towards
    # 0, where the two folds (mu = +/- predicted) meet - see this
    # module's own docstring.
    restart_settings = dict(settings)
    restart_settings["nicu"] = 2
    restart_settings["ds"] = -0.01
    locus = _process.restart_continuation(_cusp_func, restart_settings, icu=[1, 2], restart_point=fold)
    branch = locus.branches[0]

    cusp_points = [p for p in branch.points if p.point_type == results.PointType.CUSP]
    assert len(cusp_points) == 1
    cusp_point = cusp_points[0]
    assert math.isclose(cusp_point.all_parameters[0], 0.0, abs_tol=1e-9)
    assert math.isclose(cusp_point.all_parameters[1], 0.0, abs_tol=1e-6)


def _bautin_func(state, parameters):
    x, y = state[0], state[1]
    mu, a = parameters[0], parameters[1]
    r2 = x ** 2 + y ** 2
    return [
        mu * x - y + a * r2 * x - r2 ** 2 * x,
        x + mu * y + a * r2 * y - r2 ** 2 * y,
    ]


def _bautin_stpnt(state, parameters, normalized_time):
    state[0] = 0.0
    state[1] = 0.0
    parameters[0] = -1.0
    parameters[1] = 1.0


def _bautin_settings():
    return dict(
        ips=_capi.IPS_EQUILIBRIUM,
        ndim=2, nicu=1, npar=2, nmx=100,
        ntst=20, ncol=4, iad=3,
        ilp=1, isp=2, iads=1, itmx=9, itnw=5, nwtn=3, jac=0,
        ds=0.05, dsmin=0.001, dsmax=0.2,
        rl0=-10.0, rl1=10.0, a0=-1e300, a1=1e300,
        epsl=1e-7, epsu=1e-7, epss=1e-5,
    )


def test_generalized_hopf_point():
    settings = _bautin_settings()
    result = _process.run_continuation(_bautin_func, _bautin_stpnt, settings, icu=[1])
    hopf = next(p for b in result.branches for p in b.points if p.point_type == results.PointType.HOPF_BIFURCATION)
    assert math.isclose(hopf.all_parameters[0], 0.0, abs_tol=1e-5)

    # continuing the Hopf locus with a negative ds moves a towards 0,
    # where the criticality of the Hopf bifurcation flips.
    restart_settings = dict(settings)
    restart_settings["nicu"] = 2
    restart_settings["ds"] = -0.05
    restart_settings["dsmax"] = 0.05
    restart_settings["dsmin"] = 0.0005
    locus = _process.restart_continuation(_bautin_func, restart_settings, icu=[1, 2], restart_point=hopf)
    branch = locus.branches[0]

    gh_points = [p for p in branch.points if p.point_type == results.PointType.GENERALIZED_HOPF]
    assert len(gh_points) == 1
    gh_point = gh_points[0]
    assert math.isclose(gh_point.all_parameters[0], 0.0, abs_tol=1e-10)
    assert math.isclose(gh_point.all_parameters[1], 0.0, abs_tol=1e-6)


def _fold_hopf_func(state, parameters):
    x, y, z = state[0], state[1], state[2]
    mu, nu = parameters[0], parameters[1]
    r2 = x ** 2 + y ** 2
    return [
        mu * x - y - r2 * x,
        x + mu * y - r2 * y,
        nu + z ** 2,
    ]


def _fold_hopf_stpnt(state, parameters, normalized_time):
    state[0] = 0.0
    state[1] = 0.0
    state[2] = -1.0
    parameters[0] = -1.0
    parameters[1] = -1.0


def _fold_hopf_settings():
    return dict(
        ips=_capi.IPS_EQUILIBRIUM,
        ndim=3, nicu=1, npar=2, nmx=100,
        ntst=20, ncol=4, iad=3,
        ilp=1, isp=2, iads=1, itmx=9, itnw=5, nwtn=3, jac=0,
        ds=0.05, dsmin=0.001, dsmax=0.2,
        rl0=-10.0, rl1=10.0, a0=-1e300, a1=1e300,
        epsl=1e-7, epsu=1e-7, epss=1e-5,
    )


def test_zero_hopf_point():
    settings = _fold_hopf_settings()
    result = _process.run_continuation(_fold_hopf_func, _fold_hopf_stpnt, settings, icu=[2])
    fold = next(p for b in result.branches for p in b.points if p.point_type == results.PointType.FOLD)
    assert math.isclose(fold.all_parameters[1], 0.0, abs_tol=1e-9)

    # continuing the fold locus with a positive ds moves mu towards 0,
    # where the (x, y) pair's own Hopf condition also becomes true.
    restart_settings = dict(settings)
    restart_settings["nicu"] = 2
    restart_settings["ds"] = 0.05
    restart_settings["dsmax"] = 0.05
    restart_settings["dsmin"] = 0.0005
    locus = _process.restart_continuation(_fold_hopf_func, restart_settings, icu=[2, 1], restart_point=fold)
    branch = locus.branches[0]

    zero_hopf_points = [p for p in branch.points if p.point_type == results.PointType.ZERO_HOPF]
    assert len(zero_hopf_points) == 1
    zero_hopf_point = zero_hopf_points[0]
    assert math.isclose(zero_hopf_point.all_parameters[0], 0.0, abs_tol=1e-6)
    assert math.isclose(zero_hopf_point.all_parameters[1], 0.0, abs_tol=1e-9)


def _bt_func(state, parameters):
    x, y = state[0], state[1]
    beta1, beta2 = parameters[0], parameters[1]
    return [y, beta1 + beta2 * x + x ** 2 - x * y]


_BT_BETA2_0 = -1.0
_BT_BETA1_0 = -0.05


def _bt_stpnt(state, parameters, normalized_time):
    parameters[0] = _BT_BETA1_0
    parameters[1] = _BT_BETA2_0
    # the equilibrium branch that smoothly connects to x = 0 at
    # beta1 = 0 (the other root jumps to a different equilibrium
    # entirely as beta1 crosses 0).
    state[0] = (-_BT_BETA2_0 - math.sqrt(_BT_BETA2_0 ** 2 - 4 * _BT_BETA1_0)) / 2
    state[1] = 0.0


def _bt_settings():
    return dict(
        ips=_capi.IPS_EQUILIBRIUM,
        ndim=2, nicu=1, npar=2, nmx=100,
        ntst=20, ncol=4, iad=3,
        ilp=1, isp=2, iads=1, itmx=9, itnw=5, nwtn=3, jac=0,
        ds=0.01, dsmin=0.0001, dsmax=0.05,
        rl0=-10.0, rl1=10.0, a0=-1e300, a1=1e300,
        epsl=1e-7, epsu=1e-7, epss=1e-5,
    )


def test_bogdanov_takens_point():
    settings = _bt_settings()
    result = _process.run_continuation(_bt_func, _bt_stpnt, settings, icu=[1])
    hopf = next(p for b in result.branches for p in b.points if p.point_type == results.PointType.HOPF_BIFURCATION)
    assert math.isclose(hopf.all_parameters[0], 0.0, abs_tol=1e-5)

    # continuing the Hopf locus with a positive ds moves beta2 towards
    # 0, where the determinant also vanishes - see this module's own
    # docstring for why the *fold*-locus route does not reach BT for
    # this particular normal form (confirmed identically in real
    # Auto-07p, not a bifpy quirk), and for the many spurious FOLD
    # labels expected along the way here (also confirmed in real
    # Auto-07p) - only the actual BOGDANOV_TAKENS point matters below.
    restart_settings = dict(settings)
    restart_settings["nicu"] = 2
    restart_settings["ds"] = 0.02
    restart_settings["dsmax"] = 0.02
    restart_settings["dsmin"] = 0.0002
    locus = _process.restart_continuation(_bt_func, restart_settings, icu=[1, 2], restart_point=hopf)
    branch = locus.branches[0]

    bt_points = [p for p in branch.points if p.point_type == results.PointType.BOGDANOV_TAKENS]
    assert len(bt_points) == 1
    bt_point = bt_points[0]
    assert math.isclose(bt_point.all_parameters[0], 0.0, abs_tol=1e-6)
    assert math.isclose(bt_point.all_parameters[1], 0.0, abs_tol=1e-6)
