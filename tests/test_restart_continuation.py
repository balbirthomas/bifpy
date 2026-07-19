"""End-to-end test of the restart continuation path: writing a
from-scratch (never copied) Auto-07p restart record via
bifpy._parsing.write_restart_record, the bind(c) shim's bifpy_restart
subroutine (auto/capi/bifpy_capi.f90) driving Auto-07p's own IRS
restart mechanism, and bifpy._process.restart_continuation tying it
together - continuing the *locus* of a special point in two
parameters, rather than a plain solution branch in one.

Three models, covering all three problem types restart_continuation
supports:

- The textbook cusp normal form (algebraic continuation, IPS=0):

      mu + lambda*x - x^3 = 0

  For lambda > 0, this has exactly two folds (turning points in x as
  mu varies), at x = +/- sqrt(lambda/3), where the fold curve in the
  (mu, lambda) plane is known in closed form:

      mu = +/- (2 / (3*sqrt(3))) * lambda**1.5

  the boundary of the cusp catastrophe's two-solution region.

- The Brusselator (equilibrium continuation, IPS=1), a classic model
  of a chemical oscillator (Prigogine and Lefever, 1968):

      x' = a - (b+1)*x + x^2*y
      y' = b*x - x^2*y

  Its only steady state is (x, y) = (a, b/a), whose Jacobian has trace
  b - 1 - a^2 and determinant a^2 (always positive for a != 0) - so it
  undergoes a Hopf bifurcation exactly where the trace vanishes, the
  closed-form curve:

      b = 1 + a^2

- The Bautin (generalized Hopf) normal form in Cartesian coordinates
  (periodic orbit continuation, IPS=2):

      x' = mu*x - omega*y + a*(x^2+y^2)*x - (x^2+y^2)^2*x
      y' = omega*x + mu*y + a*(x^2+y^2)*y - (x^2+y^2)^2*y

  Written in polar form (r' = mu*r + a*r^3 - r^5, theta' = omega),
  this has circular periodic orbits of radius r wherever
  r^4 - a*r^2 - mu = 0 (period exactly 2*pi/omega, independent of r).
  Writing R = r^2, R^2 - a*R - mu = 0 has a double root - a fold of
  periodic orbits, two orbit radii merging into one - exactly where
  its discriminant vanishes: a^2 + 4*mu = 0, the closed-form locus

      mu = -a^2 / 4

  the same "cusp of limit cycles" phenomenon associated with the
  Bautin bifurcation in the bifurcation-theory literature, but for a
  family of periodic orbits rather than a family of equilibria.

All three are standard, independently-known results (not constructed
just for these tests), which is what makes them good checks of
bifpy's restart numerics rather than just checks that nothing
crashes.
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


_BRUSSELATOR_A = 1.0


def _brusselator_func(state, parameters):
    x, y = state[0], state[1]
    a, b = parameters[0], parameters[1]
    return [
        a - (b + 1) * x + x ** 2 * y,
        b * x - x ** 2 * y,
    ]


def _brusselator_stpnt(state, parameters, normalized_time):
    parameters[0] = _BRUSSELATOR_A
    parameters[1] = 1.0
    state[0] = _BRUSSELATOR_A
    state[1] = 1.0 / _BRUSSELATOR_A


def _brusselator_settings():
    return dict(
        ips=_capi.IPS_EQUILIBRIUM,
        ndim=2, nicu=1, npar=2, nmx=100,
        ntst=20, ncol=4, iad=3,
        ilp=1, isp=2, iads=1, itmx=9, itnw=5, nwtn=3, jac=0,
        ds=0.1, dsmin=0.001, dsmax=0.3,
        rl0=0.5, rl1=3.0, a0=-1e300, a1=1e300,
        epsl=1e-7, epsu=1e-7, epss=1e-5,
    )


def _predicted_hopf_b(a):
    return 1 + a ** 2


def test_restart_continuation_traces_the_brusselator_hopf_locus():
    settings = _brusselator_settings()
    result = _process.run_continuation(_brusselator_func, _brusselator_stpnt, settings, icu=[2])

    hopf = next(
        point
        for branch in result.branches
        for point in branch.points
        if point.point_type == results.PointType.HOPF_BIFURCATION
    )
    assert math.isclose(hopf.parameters[0], _predicted_hopf_b(_BRUSSELATOR_A), rel_tol=1e-6)
    assert hopf.tangent is not None
    assert hopf.all_parameters is not None
    # Auto-07p reserves PAR(11) for the bifurcating periodic orbit's
    # estimated period whenever it detects a Hopf point, extending
    # all_parameters beyond the model's own two parameters (a and b) -
    # this is real Auto-07p behaviour, not something bifpy adds, and
    # write_restart_record must round-trip it faithfully regardless of
    # how many entries it turns out to be.
    assert len(hopf.all_parameters) >= _capi.PERIOD_PARAMETER_INDEX_1_BASED
    predicted_period = 2 * math.pi / math.sqrt(_BRUSSELATOR_A ** 2)
    reported_period = hopf.all_parameters[_capi.PERIOD_PARAMETER_INDEX_1_BASED - 1]
    assert math.isclose(reported_period, predicted_period, rel_tol=1e-5)

    restart_settings = dict(settings)
    restart_settings["nicu"] = 2
    restart_settings["rl0"] = 0.1
    restart_settings["rl1"] = 5.0
    # icu's first entry is still b (icu[0] must be the parameter the
    # original run continued in - see the Auto-07p manual's "Free
    # Parameters" chapter); a is the newly-freed second parameter.
    locus = _process.restart_continuation(
        _brusselator_func, restart_settings, icu=[2, 1], restart_point=hopf,
    )

    assert len(locus.branches) == 1
    branch = locus.branches[0]
    assert len(branch.points) > 10

    for point in branch.points:
        b, a = point.parameters[0], point.parameters[1]
        assert a > 0
        assert math.isclose(b, _predicted_hopf_b(a), rel_tol=1e-5)

    labeled_points = branch.labeled_points
    assert labeled_points
    for point in labeled_points:
        assert point.tangent is not None
        assert point.all_parameters is not None
        assert point.tangent.active_parameters == (2, 1)


_BAUTIN_A = 1.0
_BAUTIN_OMEGA = 1.0
_BAUTIN_STARTING_MU = 0.5


def _bautin_func(state, parameters):
    x, y = state[0], state[1]
    mu, a, omega = parameters[0], parameters[1], parameters[2]
    r_squared = x ** 2 + y ** 2
    return [
        mu * x - omega * y + a * r_squared * x - r_squared ** 2 * x,
        omega * x + mu * y + a * r_squared * y - r_squared ** 2 * y,
    ]


def _bautin_stpnt(state, parameters, normalized_time):
    parameters[0] = _BAUTIN_STARTING_MU
    parameters[1] = _BAUTIN_A
    parameters[2] = _BAUTIN_OMEGA
    parameters[_capi.PERIOD_PARAMETER_INDEX_1_BASED - 1] = 2 * math.pi / _BAUTIN_OMEGA
    # r^4 - a*r^2 - mu = 0 at the starting point, taking the larger root
    r = math.sqrt((_BAUTIN_A + math.sqrt(_BAUTIN_A ** 2 + 4 * _BAUTIN_STARTING_MU)) / 2)
    state[0] = r * math.cos(2 * math.pi * normalized_time)
    state[1] = r * math.sin(2 * math.pi * normalized_time)


def _bautin_settings():
    return dict(
        ips=_capi.IPS_PERIODIC_ORBIT,
        ndim=2, nicu=2, npar=3, nmx=100,
        ntst=20, ncol=4, iad=3,
        ilp=1, isp=2, iads=1, itmx=9, itnw=5, nwtn=3, jac=0,
        ds=-0.05, dsmin=0.001, dsmax=0.2,
        rl0=-1.0, rl1=1.0, a0=-1e300, a1=1e300,
        epsl=1e-7, epsu=1e-7, epss=1e-5,
    )


def _predicted_fold_of_orbits_mu(a):
    return -a ** 2 / 4


def test_restart_continuation_traces_the_bautin_fold_of_orbits_locus():
    settings = _bautin_settings()
    icu = [1, _capi.PERIOD_PARAMETER_INDEX_1_BASED]
    result = _process.run_continuation(_bautin_func, _bautin_stpnt, settings, icu=icu)

    fold = next(
        point
        for branch in result.branches
        for point in branch.points
        if point.point_type == results.PointType.FOLD
        and math.isclose(point.parameters[0], _predicted_fold_of_orbits_mu(_BAUTIN_A), abs_tol=1e-4)
    )
    assert math.isclose(fold.parameters[0], _predicted_fold_of_orbits_mu(_BAUTIN_A), rel_tol=1e-6)
    assert fold.periodic_orbit is not None
    assert fold.periodic_orbit.tangent is not None
    assert fold.all_parameters is not None

    restart_settings = dict(settings)
    restart_settings["nicu"] = 3
    restart_settings["rl0"] = -100.0
    restart_settings["rl1"] = 100.0
    icu2 = [1, 2, _capi.PERIOD_PARAMETER_INDEX_1_BASED]

    # Stage 1: Auto-07p's own extended-system setup for a fresh restart
    # at a plain fold of periodic orbits only produces a short
    # "generating starting data" sub-run, not the locus itself - see
    # bifpy._process.restart_continuation's own docstring for why.
    generated = _process.restart_continuation(
        _bautin_func, restart_settings, icu=icu2, restart_point=fold,
    )
    assert len(generated.branches) == 1
    assert len(generated.branches[0].points) <= 5
    starting_point = next(
        point for point in generated.branches[0].points if point.is_labeled
    )
    assert math.isclose(starting_point.parameters[0], fold.parameters[0], rel_tol=1e-6)

    # Stage 2: restarting *again*, from stage 1's own output, traces
    # the real locus.
    locus = _process.restart_continuation(
        _bautin_func, restart_settings, icu=icu2, restart_point=starting_point,
    )

    assert len(locus.branches) == 1
    branch = locus.branches[0]
    assert len(branch.points) > 10

    for point in branch.points:
        mu, a = point.parameters[0], point.parameters[1]
        assert a > 0
        assert math.isclose(mu, _predicted_fold_of_orbits_mu(a), rel_tol=1e-5)

    labeled_points = branch.labeled_points
    assert labeled_points
    for point in labeled_points:
        assert point.periodic_orbit is not None
        assert point.periodic_orbit.tangent is not None
        assert point.all_parameters is not None
        # Auto-07p's own extended system for this locus adds its own
        # internal auxiliary parameter(s) beyond the ones requested via
        # icu (NPARI, set by INITPS) - so active_parameters can have
        # more entries than icu2, not necessarily in icu2's own order;
        # every requested index must still be present.
        assert set(icu2) <= set(point.periodic_orbit.tangent.active_parameters)
        # the tangent's state component is one vector per mesh point,
        # matching the orbit's own mesh exactly
        assert len(point.periodic_orbit.tangent.state) == len(point.periodic_orbit.state)


def test_restart_continuation_rejects_unsupported_ips():
    settings = _default_settings()
    settings["ips"] = 999  # not a problem type bifpy implements at all

    fake_point = results.SolutionPoint(
        branch_number=1, point_number=1, point_type=results.PointType.FOLD,
        point_type_code=2, label=1, parameters=(0.0,), state=(0.0,),
        solution_measure=0.0,
    )

    with pytest.raises(ValueError, match="not a problem type restart_continuation"):
        _process.restart_continuation(
            _func, settings, icu=[1, 2], restart_point=fake_point,
        )
