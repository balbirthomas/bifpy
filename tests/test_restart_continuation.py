"""End-to-end test of the restart continuation path: writing a
from-scratch (never copied) Auto-07p restart record via
bifpy.auto._parsing.write_restart_record, the bind(c) shim's bifpy_restart
subroutine (auto/capi/bifpy_capi.f90) driving Auto-07p's own IRS
restart mechanism, and bifpy.auto.restart tying it
together - continuing the *locus* of a special point in two
parameters, rather than a plain solution branch in one.

Four models. The first three cover continuing the *locus* of a
special point, one per problem type restart supports; the
fourth covers a second, genuinely different use of restart
continuation - branch-switching from a Hopf bifurcation directly onto
the periodic orbits bifurcating from it, rather than continuing a
locus at all (see bifpy.auto.restart's docstring for
the distinction).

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

- The supercritical Hopf normal form (equilibrium continuation
  branch-switching onto periodic orbits, IPS=1 restarting into
  IPS=2):

      x' = p*x - y - x*(x^2+y^2)
      y' = x + p*y - y*(x^2+y^2)

  The origin is an equilibrium for every p, with a Hopf bifurcation at
  p = 0 (see tests/test_equilibrium_continuation.py, which already
  uses this same model for the cold-start equilibrium side). The
  family of periodic orbits bifurcating from it is known exactly in
  closed form too: a circle of radius sqrt(p) for p > 0, with period
  exactly 2*pi, independent of p.

All four are standard, independently-known results (not constructed
just for these tests), which is what makes them good checks of
bifpy's restart numerics rather than just checks that nothing
crashes.
"""

import math
import pathlib

import pytest

from bifpy import auto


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
        ips=auto.IPS_ALGEBRAIC_SYSTEM,
        ndim=1, npar=2, nmx=100,
        ntst=20, ncol=4, iad=3,
        ilp=1, isp=2, mxbf=10, iads=1, itmx=9, itnw=5, nwtn=3, jac=0,
        ds=0.1, dsmin=0.001, dsmax=0.5,
        rl0=-1.0, rl1=1.0, a0=-1e300, a1=1e300,
        epsl=1e-7, epsu=1e-7, epss=1e-5,
    )


def _predicted_fold_mu(lam):
    return (2 / (3 * math.sqrt(3))) * lam ** 1.5


def test_restart_traces_the_cusp_fold_locus():
    settings = _default_settings()
    result = auto.run(_func, _stpnt, settings, icu=[1])

    fold = next(
        point
        for branch in result.branches
        for point in branch.points
        if point.point_type == auto.PointType.FOLD
    )
    assert math.isclose(fold.parameters[0], _predicted_fold_mu(1.0), rel_tol=1e-6)
    assert fold.tangent is not None
    assert fold.all_parameters == (fold.parameters[0], 1.0)

    restart_settings = dict(settings)
    restart_settings["rl0"] = -100.0
    restart_settings["rl1"] = 100.0
    locus = auto.restart(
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
        assert point.point_type in (auto.PointType.REGULAR, auto.PointType.END_POINT)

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
        ips=auto.IPS_EQUILIBRIUM,
        ndim=2, npar=2, nmx=100,
        ntst=20, ncol=4, iad=3,
        ilp=1, isp=2, mxbf=10, iads=1, itmx=9, itnw=5, nwtn=3, jac=0,
        ds=0.1, dsmin=0.001, dsmax=0.3,
        rl0=0.5, rl1=3.0, a0=-1e300, a1=1e300,
        epsl=1e-7, epsu=1e-7, epss=1e-5,
    )


def _predicted_hopf_b(a):
    return 1 + a ** 2


def test_restart_traces_the_brusselator_hopf_locus():
    settings = _brusselator_settings()
    result = auto.run(_brusselator_func, _brusselator_stpnt, settings, icu=[2])

    hopf = next(
        point
        for branch in result.branches
        for point in branch.points
        if point.point_type == auto.PointType.HOPF_BIFURCATION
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
    assert len(hopf.all_parameters) >= auto.PERIOD_INDEX
    predicted_period = 2 * math.pi / math.sqrt(_BRUSSELATOR_A ** 2)
    reported_period = hopf.all_parameters[auto.PERIOD_INDEX - 1]
    assert math.isclose(reported_period, predicted_period, rel_tol=1e-5)

    restart_settings = dict(settings)
    restart_settings["rl0"] = 0.1
    restart_settings["rl1"] = 5.0
    # icu's first entry is still b (icu[0] must be the parameter the
    # original run continued in - see the Auto-07p manual's "Free
    # Parameters" chapter); a is the newly-freed second parameter.
    locus = auto.restart(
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
    parameters[auto.PERIOD_INDEX - 1] = 2 * math.pi / _BAUTIN_OMEGA
    # r^4 - a*r^2 - mu = 0 at the starting point, taking the larger root
    r = math.sqrt((_BAUTIN_A + math.sqrt(_BAUTIN_A ** 2 + 4 * _BAUTIN_STARTING_MU)) / 2)
    state[0] = r * math.cos(2 * math.pi * normalized_time)
    state[1] = r * math.sin(2 * math.pi * normalized_time)


def _bautin_settings():
    return dict(
        ips=auto.IPS_PERIODIC_ORBIT,
        ndim=2, npar=3, nmx=100,
        ntst=20, ncol=4, iad=3,
        ilp=1, isp=2, mxbf=10, iads=1, itmx=9, itnw=5, nwtn=3, jac=0,
        ds=-0.05, dsmin=0.001, dsmax=0.2,
        rl0=-1.0, rl1=1.0, a0=-1e300, a1=1e300,
        epsl=1e-7, epsu=1e-7, epss=1e-5,
    )


def _predicted_fold_of_orbits_mu(a):
    return -a ** 2 / 4


def test_restart_traces_the_bautin_fold_of_orbits_locus():
    settings = _bautin_settings()
    icu = [1, auto.PERIOD_INDEX]
    result = auto.run(_bautin_func, _bautin_stpnt, settings, icu=icu)

    fold = next(
        point
        for branch in result.branches
        for point in branch.points
        if point.point_type == auto.PointType.FOLD
        and math.isclose(point.parameters[0], _predicted_fold_of_orbits_mu(_BAUTIN_A), abs_tol=1e-4)
    )
    assert math.isclose(fold.parameters[0], _predicted_fold_of_orbits_mu(_BAUTIN_A), rel_tol=1e-6)
    assert fold.periodic_orbit is not None
    assert fold.periodic_orbit.tangent is not None
    assert fold.all_parameters is not None

    restart_settings = dict(settings)
    restart_settings["rl0"] = -100.0
    restart_settings["rl1"] = 100.0
    icu2 = [1, 2, auto.PERIOD_INDEX]

    # Stage 1: Auto-07p's own extended-system setup for a fresh restart
    # at a plain fold of periodic orbits only produces a short
    # "generating starting data" sub-run, not the locus itself - see
    # bifpy.auto.restart's own docstring for why.
    generated = auto.restart(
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
    locus = auto.restart(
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


def _hopf_normal_form_func(state, parameters):
    x, y = state[0], state[1]
    p = parameters[0]
    return [
        p * x - y - x * (x ** 2 + y ** 2),
        x + p * y - y * (x ** 2 + y ** 2),
    ]


def _hopf_normal_form_stpnt(state, parameters, normalized_time):
    state[0] = 0.0
    state[1] = 0.0
    parameters[0] = -1.0


def _hopf_normal_form_equilibrium_settings():
    return dict(
        ips=auto.IPS_EQUILIBRIUM,
        ndim=2, npar=1, nmx=50,
        ntst=20, ncol=4, iad=3,
        ilp=1, isp=2, mxbf=10, iads=1, itmx=9, itnw=5, nwtn=3, jac=0,
        ds=0.1, dsmin=0.001, dsmax=0.3,
        rl0=-1.0, rl1=1.0, a0=-1e300, a1=1e300,
        epsl=1e-7, epsu=1e-7, epss=1e-5,
    )


def test_restart_switches_from_hopf_point_to_periodic_orbits():
    equilibrium_settings = _hopf_normal_form_equilibrium_settings()
    equilibrium_result = auto.run(
        _hopf_normal_form_func, _hopf_normal_form_stpnt, equilibrium_settings, icu=[1],
    )

    hopf = next(
        point
        for branch in equilibrium_result.branches
        for point in branch.points
        if point.point_type == auto.PointType.HOPF_BIFURCATION
    )
    assert math.isclose(hopf.parameters[0], 0.0, abs_tol=1e-6)
    assert hopf.tangent is not None
    assert hopf.all_parameters is not None
    predicted_period = 2 * math.pi
    reported_period = hopf.all_parameters[auto.PERIOD_INDEX - 1]
    assert math.isclose(reported_period, predicted_period, rel_tol=1e-5)

    periodic_orbit_settings = dict(equilibrium_settings)
    periodic_orbit_settings["ips"] = auto.IPS_PERIODIC_ORBIT
    periodic_orbit_settings["rl0"] = -1.0
    periodic_orbit_settings["rl1"] = 1.0
    icu = [1, auto.PERIOD_INDEX]

    orbits = auto.restart(
        _hopf_normal_form_func, periodic_orbit_settings, icu=icu,
        restart_point=hopf, isw=auto.ISW_HOPF_TO_PERIODIC_ORBIT,
    )

    assert len(orbits.branches) == 1
    branch = orbits.branches[0]
    assert len(branch.points) > 2

    for point in branch.points:
        p = point.parameters[0]
        assert p > -1e-6
        # state holds each state variable's maximum around the cycle -
        # both should be sqrt(p), the exact radius of the circular
        # orbit, for every p. The branch-switch's own starting point is
        # the equilibrium itself (radius 0, p essentially 0 - see
        # bifpy.auto.restart's docstring on
        # ISW_HOPF_TO_PERIODIC_ORBIT: Auto-07p's own STHOPF starts the
        # orbit exactly at the equilibrium and grows it from there), so
        # only check the radius once p is far enough from 0 for
        # sqrt(p) itself to be a meaningful, well-conditioned target.
        if p > 1e-3:
            assert math.isclose(point.state[0], math.sqrt(p), abs_tol=1e-3)
            assert math.isclose(point.state[1], math.sqrt(p), abs_tol=1e-3)

    labeled_points = branch.labeled_points
    assert labeled_points
    for point in labeled_points:
        assert point.periodic_orbit is not None
        p = point.parameters[0]
        assert math.isclose(point.periodic_orbit.period, predicted_period, rel_tol=1e-5)
        if p > 1e-3:
            for state in point.periodic_orbit.state:
                x, y = state[0], state[1]
                assert math.isclose(x ** 2 + y ** 2, p, abs_tol=1e-3)


_DOUBLE_HOPF_OMEGA1, _DOUBLE_HOPF_OMEGA2 = 2.0, 3.0


def _double_hopf_normal_form_func(state, parameters):
    """Two decoupled copies of _hopf_normal_form_func's own normal
    form, at two different (fixed) angular frequencies - both cross
    the imaginary axis at the exact same parameter value p=0, a
    genuine codimension-2 double-Hopf point, needed to test
    bifpy.auto.restart's own ty= argument (see
    test_restart_switches_from_hopf_point_to_periodic_orbits_ty_picks_which_hopf_pair
    below).
    """
    x1, y1, x2, y2 = state
    p = parameters[0]
    return [
        p * x1 - _DOUBLE_HOPF_OMEGA1 * y1 - x1 * (x1 ** 2 + y1 ** 2),
        _DOUBLE_HOPF_OMEGA1 * x1 + p * y1 - y1 * (x1 ** 2 + y1 ** 2),
        p * x2 - _DOUBLE_HOPF_OMEGA2 * y2 - x2 * (x2 ** 2 + y2 ** 2),
        _DOUBLE_HOPF_OMEGA2 * x2 + p * y2 - y2 * (x2 ** 2 + y2 ** 2),
    ]


def _double_hopf_normal_form_stpnt(state, parameters, normalized_time):
    state[0] = state[1] = state[2] = state[3] = 0.0
    parameters[0] = -1.0


def _double_hopf_normal_form_pvls(state, parameters, extras):
    """Precomputes each candidate pair's own period into its own PAR
    slot - PAR(4) for the omega1 pair, PAR(5) for omega2 - exactly the
    role the r3b demo's own PVLS plays for bifpy.auto.restart's ty=
    argument (see that argument's own docstring): both frequencies are
    fixed constants here (not state-dependent, unlike r3b's own
    genuine eigenvalue computation), so this is honest to write
    unconditionally rather than actually recomputing an eigenvalue.
    """
    parameters[3] = 2 * math.pi / _DOUBLE_HOPF_OMEGA1
    parameters[4] = 2 * math.pi / _DOUBLE_HOPF_OMEGA2


def _double_hopf_normal_form_equilibrium_settings():
    return dict(
        ips=auto.IPS_EQUILIBRIUM,
        ndim=4, npar=5, nmx=50,
        ntst=20, ncol=4, iad=3,
        ilp=1, isp=2, mxbf=10, iads=1, itmx=9, itnw=5, nwtn=3, jac=0,
        ds=0.1, dsmin=0.001, dsmax=0.3,
        rl0=-1.0, rl1=1.0, a0=-1e300, a1=1e300,
        epsl=1e-7, epsu=1e-7, epss=1e-5,
    )


def test_restart_switches_from_hopf_point_to_periodic_orbits_ty_picks_which_hopf_pair():
    equilibrium_settings = _double_hopf_normal_form_equilibrium_settings()
    equilibrium_result = auto.run(
        _double_hopf_normal_form_func, _double_hopf_normal_form_stpnt, equilibrium_settings,
        icu=[1], pvls=_double_hopf_normal_form_pvls,
    )

    hopf = next(
        point
        for branch in equilibrium_result.branches
        for point in branch.points
        if point.point_type == auto.PointType.HOPF_BIFURCATION
    )
    assert math.isclose(hopf.parameters[0], 0.0, abs_tol=1e-6)
    period_omega1 = 2 * math.pi / _DOUBLE_HOPF_OMEGA1
    period_omega2 = 2 * math.pi / _DOUBLE_HOPF_OMEGA2
    assert math.isclose(hopf.all_parameters[3], period_omega1, rel_tol=1e-9)
    assert math.isclose(hopf.all_parameters[4], period_omega2, rel_tol=1e-9)

    periodic_orbit_settings = dict(equilibrium_settings, ips=auto.IPS_PERIODIC_ORBIT, rl0=-1e300, rl1=1e300)
    icu = [1, auto.PERIOD_INDEX]

    # ty="HB4" copies PAR(4) (the omega1 pair's own period) into the
    # period slot before the branch-switch; ty="HB5" the omega2 pair's
    # - each restart's own growing orbit should stay confined to that
    # pair's own two state components, the other pair staying exactly
    # 0 throughout (the two normal forms are fully decoupled).
    for ty, period, grows in [("HB4", period_omega1, (0, 1)), ("HB5", period_omega2, (2, 3))]:
        orbits = auto.restart(
            _double_hopf_normal_form_func, periodic_orbit_settings, icu=icu,
            restart_point=hopf, isw=auto.ISW_HOPF_TO_PERIODIC_ORBIT,
            pvls=_double_hopf_normal_form_pvls, ty=ty,
        )
        branch = orbits.branches[0]
        assert len(branch.points) > 2
        stays_zero = tuple(i for i in range(4) if i not in grows)
        for point in branch.points:
            p = point.parameters[0]
            assert math.isclose(point.parameters[1], period, rel_tol=1e-9)
            for i in stays_zero:
                assert math.isclose(point.state[i], 0.0, abs_tol=1e-6)
            if p > 1e-3:
                for i in grows:
                    assert math.isclose(point.state[i], math.sqrt(p), abs_tol=1e-3)

    # Auto-07p's own real default (ty=None, equivalent to never
    # mentioning TY at all): for this specific model it happens to
    # match the omega2 pair - confirmed empirically against bifpy
    # itself (this is exactly the kind of default this project's own
    # r3b investigation found is not predictable a priori and must be
    # checked, not assumed).
    default_orbits = auto.restart(
        _double_hopf_normal_form_func, periodic_orbit_settings, icu=icu,
        restart_point=hopf, isw=auto.ISW_HOPF_TO_PERIODIC_ORBIT,
        pvls=_double_hopf_normal_form_pvls,
    )
    default_point = default_orbits.branches[0].points[0]
    assert math.isclose(default_point.parameters[1], period_omega2, rel_tol=1e-9)


_PEN_DAT_PATH = pathlib.Path(__file__).parent / "data" / "pen.dat"


def _coupled_pendula_func(state, parameters):
    ph1, ph2, ps1, ps2 = state[0], state[1], state[2], state[3]
    gamma, eps, ri = parameters[0], parameters[1], parameters[2]
    return [
        ps1,
        ps2,
        -eps * ps1 - math.sin(ph1) + ri + gamma * (ph2 - ph1),
        -eps * ps2 - math.sin(ph2) + ri + gamma * (ph1 - ph2),
    ]


def _coupled_pendula_stpnt(state, parameters, normalized_time):
    parameters[0] = 0.175
    parameters[1] = 0.1
    parameters[2] = 0.4
    parameters[auto.PERIOD_INDEX - 1] = 1.5738797205


def _coupled_pendula_settings():
    return dict(
        ips=auto.IPS_PERIODIC_ORBIT,
        ndim=4, npar=11, nmx=200,
        ncol=4, iad=3, ilp=0, iads=1, itmx=8, itnw=7, nwtn=3, jac=0,
        rl0=-1e300, rl1=1e300, a0=-1e300, a1=1e300,
        epsl=1e-7, epsu=1e-7, epss=1e-4,
    )


def test_restart_widens_npar_to_match_the_restart_points_own_original_npar():
    """Regression test for a real bug found while porting Auto-07p's own
    "pen" demo (examples/auto/coupled_pendula_period_doubling_locus.py):
    Auto-07p's own real front end (auto/src/main.f90's own
    FINDLB_OR_STOP, "AP%NPAR=MAX(NPARR,AP%NPAR)") widens NPAR to match
    whatever a restart point's own originating run actually used
    internally, once FINDLB reads that value back from the restart
    record - bifpy_capi.f90's own bifpy_restart discarded that same
    value (findlb's own npar_found argument) instead of applying it,
    which silently worked for most restarts (nothing ever needed the
    extra room) until one that genuinely does: branch-switching
    (ISW=-1) from a BRANCH_POINT found on a periodic orbit, which needs
    one more PAR slot than this model's own npar=11 declares for some
    of Auto-07p's own internal branch-switching bookkeeping - before
    the fix, this raised AutoError with Auto-07p's own real "NPAR
    should be at least 12" stop (auto/src/interfaces.f90's PVLSI),
    even though every AUTO-constant here matches the real demo's own
    c.pen.3 exactly (including its own NPAR=11) - confirming this was a
    bifpy-side gap, not a wrong setting.

    The model (two identical, symmetrically-coupled pendula/Josephson
    junctions - see coupled_pendula_period_doubling_locus.py's own
    docstring) and its own bundled starting data (pen.dat, the real
    demo's own numerically-shot large-amplitude rotation) are exactly
    Auto-07p's own "pen" demo; RI is continued as PAR(3), with the
    period always free alongside it via auto.PERIOD_INDEX.
    """
    settings = _coupled_pendula_settings()
    settings_1 = dict(settings, ntst=15, isp=2, dsmin=0.01, dsmax=0.1, ds=-0.1)
    result_1 = auto.run(
        _coupled_pendula_func, _coupled_pendula_stpnt, settings_1,
        icu=[3, auto.PERIOD_INDEX], uzstop={auto.PERIOD_INDEX: 30.0},
        thl={auto.PERIOD_INDEX: 0.0}, dat=_PEN_DAT_PATH,
    )
    period_doubling = next(
        point for point in result_1.branches[0].points
        if point.point_type == auto.PointType.PERIOD_DOUBLING
    )
    assert math.isclose(period_doubling.parameters[0], 0.179163, rel_tol=1e-5)

    settings_2 = dict(settings, ntst=30, isp=2, dsmin=0.01, dsmax=0.5, ds=-0.1)
    result_2 = auto.restart(
        _coupled_pendula_func, settings_2, icu=[3, auto.PERIOD_INDEX],
        restart_point=period_doubling, isw=-1,
        uzstop={auto.PERIOD_INDEX: 30.0}, thl={auto.PERIOD_INDEX: 0.0},
    )
    branch_point = next(
        point for point in result_2.branches[0].points
        if point.point_type == auto.PointType.BRANCH_POINT
    )

    # This restart is the one that raised AutoError ("NPAR should be at
    # least 12") before the fix - settings_3's own npar=11 matches the
    # real demo's own c.pen.3 exactly, not widened by hand here.
    settings_3 = dict(settings, ntst=30, isp=1, dsmin=0.01, dsmax=0.5, ds=-0.1)
    assert settings_3["npar"] == 11
    result_3 = auto.restart(
        _coupled_pendula_func, settings_3, icu=[3, auto.PERIOD_INDEX],
        restart_point=branch_point, isw=-1,
        uzstop={auto.PERIOD_INDEX: 30.0}, thl={auto.PERIOD_INDEX: 0.0},
    )

    labeled = [p for p in result_3.branches[0].points if p.point_type.name != "REGULAR"]
    assert len(labeled) == 1
    end_point = labeled[0]
    assert end_point.point_type == auto.PointType.USER_SPECIFIED_VALUE
    # Cross-checked against the real installed Auto-07p running
    # pen.auto unmodified - one of its own two symmetric secondary
    # branches (see coupled_pendula_period_doubling_locus.py's own
    # docstring for why bifpy's own branch-switch can land on either
    # one, both being exactly equally valid).
    assert math.isclose(end_point.parameters[0], 0.159953, rel_tol=1e-5) or \
        math.isclose(end_point.parameters[0], 0.228614, rel_tol=1e-5)
    assert math.isclose(end_point.parameters[1], 30.0, rel_tol=1e-4)


def test_restart_rejects_unsupported_ips():
    settings = _default_settings()
    settings["ips"] = 999  # not a problem type bifpy implements at all

    fake_point = auto.SolutionPoint(
        branch_number=1, point_number=1, point_type=auto.PointType.FOLD,
        point_type_code=2, label=1, parameters=(0.0,), state=(0.0,),
        solution_measure=0.0,
    )

    with pytest.raises(ValueError, match="not a problem type restart"):
        auto.restart(
            _func, settings, icu=[1, 2], restart_point=fake_point,
        )
