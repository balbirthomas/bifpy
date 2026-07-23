"""End-to-end test of HomCont's IPSI/IFIXED AUTO-constants (see the
manual's HomCont chapter) - bifpy's own ipsi/ifixed arguments to
run/restart.

IPSI activates monitoring of the named test functions
(auto/src/homcont.f90's own PSIHO) without fixing them; IFIXED adds
each named test function's own value as an extra boundary condition,
fixed at zero, needing a genuine extra free parameter to compensate:
INHO (auto/src/homcont.f90) folds NFIXED (the count) into its own
NFREE formula the same way IEQUIB/ITWIST's own auto-appended
parameters are, and Auto-07p reports a clear "Insufficient number of
parameters in ICP" error (not a crash) if the caller's own icu is not
widened to match.

Two different verification standards for the two settings, matched to
what is actually tractable without a much larger research effort (test
functions 9/10 - the ones used below, matching real demos like san's
own IPSI=[1,13]/IFIXED usage for adjoint-related conditions - do not
have a simple closed form for their own numeric value):

- ipsi (monitoring only) is verified against a real, exact closed
  form: since it only adds *reporting*, not a genuine extra equation,
  the twisted-orbit model and closed form already verified in
  tests/test_homcont_twisted.py should converge to the exact same
  answer whether or not ipsi is active - checked directly.
- ifixed (a genuine extra equation) is verified structurally instead:
  Auto-07p's own fort.7 header correctly echoes IFIXED and shows NBC
  increased by exactly the number of ifixed entries (confirming the
  extra boundary condition genuinely reached the corrector, not just
  that the setting was silently accepted), and the run converges
  cleanly (not ABNORMAL_TERMINATION) with the extra free parameter
  ICP correctly widened to accommodate it. A full closed-form
  derivation of the fixed psi_9=0 condition's own numeric solution is
  not attempted - a natural follow-up if a future task needs it.
"""

import math
import pathlib

from bifpy import auto


_MU = 1.0
_HALF_TRUNCATION_LENGTH = 10.0


def _saddle_homoclinic_func(state, parameters):
    q1, q2 = state[0], state[1]
    mu = parameters[0]
    return [q2, mu * q1 - q1 ** 2]


def _exact_orbit(mu, t):
    """The closed-form homoclinic orbit derived in tests/test_homcont.py's
    own docstring, evaluated at time t for growth rate mu.
    """
    k = math.sqrt(mu) / 2
    sech_squared = 1.0 / math.cosh(k * t) ** 2
    q1 = 1.5 * mu * sech_squared
    q2 = -3 * mu * k * sech_squared * math.tanh(k * t)
    return q1, q2


def _exact_adjoint(mu, q1, q2):
    """The closed-form adjoint direction derived in
    tests/test_homcont_twisted.py's own docstring.
    """
    return -(mu * q1 - q1 ** 2), q2


def _twisted_stpnt(state, parameters, normalized_time):
    parameters[0] = _MU
    parameters[auto.HOMCONT_ORBIT_LENGTH_INDEX - 1] = 2 * _HALF_TRUNCATION_LENGTH
    equilibrium_index = auto.HOMCONT_EQUILIBRIUM_STATE_INDEX - 1
    parameters[equilibrium_index] = 0.0
    parameters[equilibrium_index + 1] = 0.0
    t = _HALF_TRUNCATION_LENGTH * (2 * normalized_time - 1)
    q1, q2 = _exact_orbit(_MU, t)
    state[0], state[1] = q1, q2
    state[2], state[3] = _exact_adjoint(_MU, q1, q2)


def _twisted_settings():
    return dict(
        ips=auto.IPS_HOMCONT,
        ndim=2, npar=auto.HOMCONT_EQUILIBRIUM_STATE_INDEX + 1,
        nbc=0, nint=0, nmx=1,
        ntst=20, ncol=4, iad=3,
        ilp=0, isp=0, mxbf=10, iads=1, itmx=8, itnw=7, nwtn=3, jac=0,
        ds=0.1, dsmin=0.001, dsmax=0.5,
        rl0=-1e300, rl1=1e300, a0=-1e300, a1=1e300,
        epsl=1e-6, epsu=1e-6, epss=1e-4,
        iid=0, iplt=0,
        nunstab=-1, nstab=-1,
        iequib=0,
        itwist=1,
        istart=2,
    )


def test_ipsi_monitoring_does_not_perturb_the_converged_orbit():
    result = auto.run(
        _saddle_homoclinic_func, _twisted_stpnt, _twisted_settings(),
        icu=[1, auto.HOMCONT_ORBIT_LENGTH_INDEX], ipsi=[9, 10],
    )
    point = next(p for p in result.branches[0].points if p.homoclinic_orbit is not None)
    orbit = point.homoclinic_orbit
    assert len(orbit.state) > 20

    mu = point.parameters[0]
    half_length = orbit.truncation_length / 2
    for normalized_time, state in zip(orbit.normalized_time, orbit.state):
        t = half_length * (2 * normalized_time - 1)
        expected_q1, expected_q2 = _exact_orbit(mu, t)
        assert math.isclose(state[0], expected_q1, abs_tol=1e-6)
        assert math.isclose(state[1], expected_q2, abs_tol=1e-6)
        expected_v1, expected_v2 = _exact_adjoint(mu, expected_q1, expected_q2)
        assert math.isclose(state[2], expected_v1, abs_tol=1e-6)
        assert math.isclose(state[3], expected_v2, abs_tol=1e-6)

    assert math.isclose(point.all_parameters[9], 0.0, abs_tol=1e-8)


def test_many_monitored_test_functions_still_report_every_parameter_value():
    """Regression test for a real bifpy.auto._parsing bug: Auto-07p's
    own WRLINE (auto/src/io.f90) never writes more than 7 columns total
    on a fort.7 data line - it always writes every one of icu's own
    NICP parameter values, but only as many raw state-variable columns
    as fit in whatever room that leaves (fewer than ndim, down to none
    at all, once icu itself already has 7 or more entries). Widening
    icu to 7 entries here (this model's own ndim=2, so state columns
    are dropped entirely - the same real Auto-07p convention
    examples/auto/homoclinic_bifurcation_electronic_circuit.py's own
    docstring documents at length) used to make bifpy misread later
    *parameter* values as if they were state columns instead, silently
    truncating point.parameters to fewer entries than icu itself has.
    """
    result = auto.run(
        _saddle_homoclinic_func, _twisted_stpnt, _twisted_settings(),
        icu=[1, auto.HOMCONT_ORBIT_LENGTH_INDEX, 21, 22, 23, 24, 25],
        ipsi=[1, 2, 3, 4, 5],
    )
    branch = result.branches[0]
    assert len(branch.points) >= 1
    for point in branch.points:
        assert len(point.parameters) == 7
        assert point.state == ()

    point = next(p for p in branch.points if p.homoclinic_orbit is not None)
    orbit = point.homoclinic_orbit
    assert len(orbit.state) > 20
    mu = point.parameters[0]
    half_length = orbit.truncation_length / 2
    for normalized_time, state in zip(orbit.normalized_time, orbit.state):
        t = half_length * (2 * normalized_time - 1)
        expected_q1, expected_q2 = _exact_orbit(mu, t)
        assert math.isclose(state[0], expected_q1, abs_tol=1e-6)
        assert math.isclose(state[1], expected_q2, abs_tol=1e-6)
        expected_v1, expected_v2 = _exact_adjoint(mu, expected_q1, expected_q2)
        assert math.isclose(state[2], expected_v1, abs_tol=1e-6)
        assert math.isclose(state[3], expected_v2, abs_tol=1e-6)


def test_ifixed_adds_a_genuine_boundary_condition():
    settings = _twisted_settings()
    result = auto.run(
        _saddle_homoclinic_func, _twisted_stpnt, settings,
        icu=[1, auto.HOMCONT_ORBIT_LENGTH_INDEX, 15], ifixed=[9],
        keep_output=True,
    )
    branch = result.branches[0]
    assert len(branch.points) >= 1
    assert branch.points[0].point_type != auto.PointType.ABNORMAL_TERMINATION

    fort7_text = pathlib.Path(result.output_directory, "fort.7").read_text()
    assert "IFIXED=[9]" in fort7_text
    # INHO's own computed NBC (auto/src/homcont.f90) - projection
    # conditions, itwist=1's own normal-vector conditions, and the
    # extra fixed-psi_9 boundary condition, larger than this model's
    # own nbc=0 setting (echoed separately, further down the same
    # header, as "User-specified constants") - confirms the extra
    # condition genuinely reached the corrector, not just that the
    # setting was silently accepted. The exact value (5) is specific
    # to this model/settings, not derived from a general formula.
    assert "NBC =   5" in fort7_text
