"""End-to-end test of HomCont's IEQUIB=-2 ("heteroclinic orbits to
hyperbolic equilibria; the equilibria are solved for during
continuation" - doc/auto.tex's sec:IEQUIB) - the "solved for" sibling
of tests/test_homcont_heteroclinic.py's own IEQUIB=-1 (equilibria
fixed explicitly via pvls), doubling up
tests/test_homcont_family_continuation.py's own IEQUIB=1 verification
(a single solved-for equilibrium) to both ends of a heteroclinic
connection at once.

Reuses the exact pendulum model and closed-form heteroclinic orbit
already derived and verified in test_homcont_heteroclinic.py
(q1'=q2, q2'=-k*sin(q1), the saddle-to-saddle "going over the top"
connection between q1=-pi and q1=+pi). auto/src/homcont.f90's own FBHO
confirms the same PAR(12)/PAR(13) (left) and PAR(14)/PAR(15) (right)
indexing applies for IEQUIB=-2 as for IEQUIB=-1 ("XEQUIB2(I)=
PAR(NDM+11+I)" whenever IEQUIB<0, not just for -1) - the only
difference is that IEQUIB=-2 does not call pvls at all (confirmed:
FBHO's own pvls call is gated on "(IEQUIB==0).OR.(IEQUIB==-1)"), and
instead treats stpnt's own initial values for those same PAR slots as
a guess to be corrected, exactly like IEQUIB=1 (INHO, auto/src/homcont.f90,
widens NBC/ICP identically for IEQUIB=1, 2, and -2 - "IF
((IEQUIB/=0).AND.(IEQUIB/=-1))" - with -2 additionally doubling the
widening for the second equilibrium: "IF (IEQUIB==-2)").

Confirms the same behavior established in
test_homcont_family_continuation.py's own IEQUIB=1 investigation
applies here too: a deliberately imperfect stpnt guess for both
equilibria is reported back unmoved on the run's own first point, but
converges to the true equilibria (-pi, 0) and (pi, 0) once genuine
continuation (nmx>1) advances past it - the same "first point is
accepted directly from stpnt" behavior, not a new mechanism specific
to heteroclinic orbits.
"""

import math

from bifpy import _capi, _process


_HALF_TRUNCATION_LENGTH = 15.0


def _pendulum_func(state, parameters):
    q1, q2 = state[0], state[1]
    k = parameters[0]
    return [q2, -k * math.sin(q1)]


def _exact_orbit(k, t):
    """The closed-form heteroclinic orbit derived in
    tests/test_homcont_heteroclinic.py's own docstring.
    """
    root_k = math.sqrt(k)
    q1 = 4 * math.atan(math.exp(root_k * t)) - math.pi
    q2 = 2 * root_k / math.cosh(root_k * t)
    return q1, q2


_LEFT_GUESS = (-math.pi + 0.1, 0.05)   # deliberately not the true equilibrium (-pi, 0)
_RIGHT_GUESS = (math.pi - 0.05, -0.03)  # deliberately not the true equilibrium (pi, 0)


def _pendulum_stpnt(state, parameters, normalized_time):
    parameters[0] = 1.0
    parameters[_capi.HOMCONT_ORBIT_LENGTH_INDEX - 1] = 2 * _HALF_TRUNCATION_LENGTH
    left_index = _capi.HOMCONT_EQUILIBRIUM_STATE_INDEX - 1
    right_index = left_index + 2
    parameters[left_index], parameters[left_index + 1] = _LEFT_GUESS
    parameters[right_index], parameters[right_index + 1] = _RIGHT_GUESS
    t = _HALF_TRUNCATION_LENGTH * (2 * normalized_time - 1)
    state[0], state[1] = _exact_orbit(1.0, t)


def _pendulum_settings(nmx):
    return dict(
        ips=_capi.IPS_HOMCONT,
        ndim=2, nicu=2, npar=_capi.HOMCONT_EQUILIBRIUM_STATE_INDEX + 3,
        nbc=0, nint=0, nmx=nmx,
        ntst=30, ncol=4, iad=3,
        ilp=0, isp=0, iads=1, itmx=8, itnw=7, nwtn=3, jac=0,
        ds=0.1, dsmin=0.001, dsmax=0.5,
        rl0=-1e300, rl1=1e300, a0=-1e300, a1=1e300,
        epsl=1e-6, epsu=1e-6, epss=1e-4,
        iid=0, iplt=0,
        nunstab=-1, nstab=-1,
        iequib=-2,
        itwist=0,
        istart=2,
    )


def test_iequib_negative_2_solves_for_both_equilibria_once_continuation_advances():
    left_index = _capi.HOMCONT_EQUILIBRIUM_STATE_INDEX - 1
    right_index = left_index + 2
    result = _process.run_continuation(
        _pendulum_func, _pendulum_stpnt, _pendulum_settings(nmx=3),
        icu=[1, _capi.HOMCONT_ORBIT_LENGTH_INDEX],
    )
    points = [p for p in result.branches[0].points if p.all_parameters is not None]
    assert len(points) >= 2

    # the first point: both equilibria reported exactly at their own
    # deliberately-wrong stpnt guess, unmoved - the same real,
    # confirmed behavior test_homcont_family_continuation.py's own
    # IEQUIB=1 test already established (not re-derived here)
    first_point = points[0]
    first_left = first_point.all_parameters[left_index:left_index + 2]
    first_right = first_point.all_parameters[right_index:right_index + 2]
    assert math.isclose(first_left[0], _LEFT_GUESS[0], abs_tol=1e-9)
    assert math.isclose(first_left[1], _LEFT_GUESS[1], abs_tol=1e-9)
    assert math.isclose(first_right[0], _RIGHT_GUESS[0], abs_tol=1e-9)
    assert math.isclose(first_right[1], _RIGHT_GUESS[1], abs_tol=1e-9)

    # genuine continuation must actually have happened between the
    # first and last point (not merely re-reading the start point) -
    # k is the only ordinary continuation parameter here, so it must
    # have moved
    last_point = points[-1]
    assert not math.isclose(last_point.all_parameters[0], first_point.all_parameters[0], abs_tol=1e-9)

    # by the last point, both auto-appended equilibria have converged
    # onto their own true value, regardless of how wrong the original
    # stpnt guess for each was - IEQUIB=-2's own "solved for during
    # continuation" semantics, genuinely exercised for both ends of
    # the connection at once
    last_left = last_point.all_parameters[left_index:left_index + 2]
    last_right = last_point.all_parameters[right_index:right_index + 2]
    assert math.isclose(last_left[0], -math.pi, abs_tol=1e-6)
    assert math.isclose(last_left[1], 0.0, abs_tol=1e-6)
    assert math.isclose(last_right[0], math.pi, abs_tol=1e-6)
    assert math.isclose(last_right[1], 0.0, abs_tol=1e-6)

    # and the orbit itself still matches the closed form at that
    # point's own k, confirming the whole augmented system (orbit +
    # both solved-for equilibria together) genuinely converged
    orbit = last_point.homoclinic_orbit
    assert orbit is not None
    k = last_point.all_parameters[0]
    half_length = orbit.truncation_length / 2
    for normalized_time, state in zip(orbit.normalized_time, orbit.state):
        t = half_length * (2 * normalized_time - 1)
        expected_q1, expected_q2 = _exact_orbit(k, t)
        assert math.isclose(state[0], expected_q1, abs_tol=1e-3)
        assert math.isclose(state[1], expected_q2, abs_tol=1e-3)
