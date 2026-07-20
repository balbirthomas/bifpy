"""End-to-end test of HomCont's own family continuation (raising nmx
past 1, i.e. genuinely continuing a branch of homoclinic orbits rather
than only ever locating a single one) and IEQUIB=1 ("the equilibrium
is solved for during continuation", the Auto-07p manual's own default
- doc/auto.tex's sec:IEQUIB), on the same saddle-homoclinic model
tests/test_homcont.py already established and verified
(q1'=q2, q2'=mu*q1-q1**2, closed form
q1(t)=(3*mu/2)*sech(sqrt(mu)*t/2)**2).

Both of these were previously left as an open, only partly-understood
gap (docs/TODO.md's "Nineteenth entry"): raising nmx on this exact
model hit ABNORMAL_TERMINATION on what looked like the very next step,
and IEQUIB=1 with a deliberately wrong equilibrium guess produced a
result "only reconcilable" with a corrector that genuinely solved the
augmented system (zero residuals, correct orbit endpoints) yet somehow
still reported the stale, unmoved initial guess in fort.7/fort.8 -
"genuinely puzzling from source-reading alone" at the time, but
confirmed byte-for-byte identical between bifpy and the real installed
Auto-07p (the auto-07p Debian package), so *not* a bifpy defect either
way - just not yet explained.

**Both are resolved by the same underlying fact, found by rerunning
that exact investigation's own probe model through the real installed
Auto-07p directly at several nmx values** (not by reading source
further - this is the kind of question the source alone couldn't
settle, exactly the situation reference_auto07p_debian_package's own
memory describes): Auto-07p accepts a run's very *first* point
directly from stpnt's own guess, without visibly applying the
auto-appended free-equilibrium correction (IEQUIB=1's own PAR(12)/
PAR(13)) to what gets reported for that point - only from the
*second* accepted point onward does genuine continuation (and, with
it, the equilibrium correction) become visible in the output. nmx=1
can therefore never demonstrate either family continuation or
IEQUIB=1's own "solved for" behavior - both need nmx>1. Raising nmx
past 1 on this model does eventually hit ABNORMAL_TERMINATION, but
only after several genuine, real continuation steps (confirmed here:
5 successful steps, mu creeping from 1.0 to about 1.006) - and cross-
checking the identical model/tuning through the real installed
Auto-07p directly reproduces the exact same story (successful
continuation through a comparable number of steps, then MX at a
closely matching parameter value), confirming this is this specific
model's own genuine, real Auto-07p-native numerical delicacy
(homoclinic continuation's well-known exponentially-small-terms
sensitivity as the truncation length grows, referenced already in the
"Nineteenth entry"), not a bifpy compatibility gap - consistent with
[[feedback-bifpy-must-match-real-auto07p]].
"""

import math

from bifpy import _capi, _process, results


_MU = 1.0
_HALF_TRUNCATION_LENGTH = 10.0


def _saddle_homoclinic_func(state, parameters):
    q1, q2 = state[0], state[1]
    mu = parameters[0]
    return [q2, mu * q1 - q1 ** 2]


def _exact_orbit(mu, t):
    """The closed-form homoclinic orbit derived in
    tests/test_homcont.py's own docstring, evaluated at time t for
    growth rate mu.
    """
    k = math.sqrt(mu) / 2
    sech_squared = 1.0 / math.cosh(k * t) ** 2
    q1 = 1.5 * mu * sech_squared
    q2 = -3 * mu * k * sech_squared * math.tanh(k * t)
    return q1, q2


def _make_stpnt(equilibrium_guess):
    def _stpnt(state, parameters, normalized_time):
        parameters[0] = _MU
        parameters[_capi.HOMCONT_ORBIT_LENGTH_INDEX - 1] = 2 * _HALF_TRUNCATION_LENGTH
        equilibrium_index = _capi.HOMCONT_EQUILIBRIUM_STATE_INDEX - 1
        parameters[equilibrium_index] = equilibrium_guess[0]
        parameters[equilibrium_index + 1] = equilibrium_guess[1]
        t = _HALF_TRUNCATION_LENGTH * (2 * normalized_time - 1)
        state[0], state[1] = _exact_orbit(_MU, t)
    return _stpnt


def _settings(nmx, iequib):
    return dict(
        ips=_capi.IPS_HOMCONT,
        ndim=2, nicu=2, npar=_capi.HOMCONT_EQUILIBRIUM_STATE_INDEX + 1,
        nbc=0, nint=0, nmx=nmx,
        ntst=20, ncol=4, iad=3,
        ilp=0, isp=0, iads=1, itmx=8, itnw=7, nwtn=3, jac=0,
        ds=0.1, dsmin=0.001, dsmax=0.5,
        rl0=-1e300, rl1=1e300, a0=-1e300, a1=1e300,
        epsl=1e-6, epsu=1e-6, epss=1e-4,
        iid=0, iplt=0,
        nunstab=-1, nstab=-1,
        iequib=iequib,
        itwist=0,
        istart=2,
    )


def test_family_continuation_genuinely_advances_and_the_final_orbit_matches_closed_form():
    # the true equilibrium (the origin) supplied directly, matching
    # tests/test_homcont.py's own iequib=0 usage - isolates family
    # continuation itself from IEQUIB=1's own separate behavior,
    # verified below in test_iequib1_solves_for_the_true_equilibrium...
    result = _process.run_continuation(
        _saddle_homoclinic_func, _make_stpnt((0.0, 0.0)), _settings(nmx=10, iequib=0),
        icu=[1, _capi.HOMCONT_ORBIT_LENGTH_INDEX],
    )
    points = result.branches[0].points
    # this exact model/tuning hits a real, Auto-07p-native numerical
    # limit after 5 genuine continuation steps (confirmed against the
    # real installed Auto-07p directly - see this module's own
    # docstring) - not asserting more than that would ever succeed,
    # only that genuine progress happens before it does
    assert len(points) >= 5

    mu_values = [point.parameters[0] for point in points]
    # non-decreasing throughout (a failed Newton attempt, reported as
    # ABNORMAL_TERMINATION, repeats the last successfully-accepted
    # point's own mu rather than advancing it further - not a new
    # point, just that attempt's own diagnostic echo) and with at
    # least 5 genuinely distinct values - confirms real, repeated
    # continuation happened, not a restart/re-read of the same
    # starting point
    assert all(later >= earlier for earlier, later in zip(mu_values, mu_values[1:]))
    assert len(set(mu_values)) >= 5

    # the run may either exhaust nmx normally or hit the real
    # numerical limit described above - both are an acceptable, valid
    # outcome for this model; what matters is that real continuation
    # happened first (checked above) and that whichever point Auto-07p
    # stopped on still has a genuinely correct converged orbit
    final_point = points[-1]
    assert final_point.point_type in (
        results.PointType.END_POINT, results.PointType.ABNORMAL_TERMINATION,
    )
    orbit = final_point.homoclinic_orbit
    assert orbit is not None
    final_mu = final_point.all_parameters[0]
    half_length = orbit.truncation_length / 2
    for normalized_time, state in zip(orbit.normalized_time, orbit.state):
        t = half_length * (2 * normalized_time - 1)
        expected_q1, expected_q2 = _exact_orbit(final_mu, t)
        assert math.isclose(state[0], expected_q1, abs_tol=1e-4)
        assert math.isclose(state[1], expected_q2, abs_tol=1e-4)


def test_iequib1_solves_for_the_true_equilibrium_once_continuation_advances_past_the_first_point():
    equilibrium_index = _capi.HOMCONT_EQUILIBRIUM_STATE_INDEX - 1
    wrong_guess = (0.1, -0.1)  # not the true equilibrium (the origin)
    result = _process.run_continuation(
        _saddle_homoclinic_func, _make_stpnt(wrong_guess), _settings(nmx=3, iequib=1),
        icu=[1, _capi.HOMCONT_ORBIT_LENGTH_INDEX],
    )
    points = [p for p in result.branches[0].points if p.homoclinic_orbit is not None]
    assert len(points) >= 2

    # the run's own first point: reported exactly at the wrong guess,
    # unmoved - the real, confirmed-against-real-Auto-07p behavior
    # this module's own docstring explains (the very first point is
    # accepted directly from stpnt, before IEQUIB=1's own correction
    # becomes visible)
    first_point = points[0]
    first_equilibrium = first_point.all_parameters[equilibrium_index:equilibrium_index + 2]
    assert math.isclose(first_equilibrium[0], wrong_guess[0], abs_tol=1e-9)
    assert math.isclose(first_equilibrium[1], wrong_guess[1], abs_tol=1e-9)

    # by the last point, genuine continuation has happened, and
    # IEQUIB=1's own "solved for during continuation" semantics show
    # up correctly: the auto-appended equilibrium parameters have
    # converged onto the model's true equilibrium (the origin),
    # regardless of how wrong the original stpnt guess was
    last_point = points[-1]
    last_equilibrium = last_point.all_parameters[equilibrium_index:equilibrium_index + 2]
    assert math.isclose(last_equilibrium[0], 0.0, abs_tol=1e-6)
    assert math.isclose(last_equilibrium[1], 0.0, abs_tol=1e-6)

    # and the orbit itself still matches the closed form at that
    # point's own mu, confirming the whole augmented system (orbit +
    # solved-for equilibrium together) genuinely converged, not just
    # the equilibrium sub-block in isolation
    orbit = last_point.homoclinic_orbit
    last_mu = last_point.all_parameters[0]
    half_length = orbit.truncation_length / 2
    for normalized_time, state in zip(orbit.normalized_time, orbit.state):
        t = half_length * (2 * normalized_time - 1)
        expected_q1, expected_q2 = _exact_orbit(last_mu, t)
        assert math.isclose(state[0], expected_q1, abs_tol=1e-4)
        assert math.isclose(state[1], expected_q2, abs_tol=1e-4)
