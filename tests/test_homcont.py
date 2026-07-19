"""End-to-end test of HomCont (Auto-07p's IPS_HOMCONT, its IPS=9) -
bifpy's fifth new problem type, after maps, general BVP, and time
integration (see tests/test_maps.py, tests/test_general_bvp.py,
tests/test_time_integration.py).

HomCont continues homoclinic orbits: trajectories that leave a saddle
equilibrium along its unstable manifold and return to it along its
stable manifold, in the infinite-time limit in both directions -
represented numerically by truncating to a long, finite interval of
time (see bifpy.results.HomoclinicOrbit's own docstring for exactly
what that means).

The model is q1'' = mu*q1 - q1**2 (written below as a first-order
system, q1'=q2, q2'=mu*q1-q1**2), a classic textbook example with a
saddle equilibrium at the origin (eigenvalues +/-sqrt(mu)) and an
EXACT closed-form homoclinic orbit, independently derived (not merely
asserted) by solving the energy integral (1/2)*q2**2 = (mu/2)*q1**2 -
(1/3)*q1**3 (from integrating q2*q2' = q2*(mu*q1-q1**2) and using the
boundary condition (q1,q2) -> (0,0) as t -> +/-infinity to fix the
constant of integration at 0) with a sech**2 ansatz and matching
coefficients:

    q1(t) = (3*mu/2) * sech(sqrt(mu)*t/2)**2

used directly below as both bifpy's own starting guess (stpnt) and the
answer the converged orbit is checked against.

Auto-07p's own AUTO-constants for this problem type are not read
through AUTOPARAMETERS the way every other bifpy_settings field is -
see auto/capi/bifpy_capi.f90's setup_and_call_autoho, which injects
them via Auto-07p's own INSTRHO instead (see that function's own
comment for why). settings["istart"]=2 here means "an explicit orbit
guess is supplied via stpnt" (the only HomCont starting mode bifpy has
been tested against); settings["iequib"]=0 means the saddle
equilibrium is held fixed (at the origin here) rather than itself
continued, so stpnt must set its coordinates explicitly (see
bifpy.auto.HOMCONT_EQUILIBRIUM_STATE_PARAMETER_INDEX_1_BASED).
"""

import math

from bifpy import _capi, _process


_MU = 1.0
_HALF_TRUNCATION_LENGTH = 10.0


def _saddle_homoclinic_func(state, parameters):
    q1, q2 = state[0], state[1]
    mu = parameters[0]
    return [q2, mu * q1 - q1 ** 2]


def _exact_orbit(mu, t):
    """The closed-form homoclinic orbit derived in this module's own
    docstring, evaluated at time t for growth rate mu.
    """
    k = math.sqrt(mu) / 2
    sech_squared = 1.0 / math.cosh(k * t) ** 2
    q1 = 1.5 * mu * sech_squared
    q2 = -3 * mu * k * sech_squared * math.tanh(k * t)
    return q1, q2


def _saddle_homoclinic_stpnt(state, parameters, normalized_time):
    parameters[0] = _MU
    parameters[_capi.HOMCONT_ORBIT_LENGTH_PARAMETER_INDEX_1_BASED - 1] = 2 * _HALF_TRUNCATION_LENGTH
    equilibrium_index = _capi.HOMCONT_EQUILIBRIUM_STATE_PARAMETER_INDEX_1_BASED - 1
    parameters[equilibrium_index] = 0.0      # the saddle equilibrium is the origin
    parameters[equilibrium_index + 1] = 0.0
    t = _HALF_TRUNCATION_LENGTH * (2 * normalized_time - 1)
    state[0], state[1] = _exact_orbit(_MU, t)


def _saddle_homoclinic_settings():
    return dict(
        ips=_capi.IPS_HOMCONT,
        ndim=2, nicu=2, npar=_capi.HOMCONT_EQUILIBRIUM_STATE_PARAMETER_INDEX_1_BASED + 1,
        nbc=0, nint=0, nmx=1,
        ntst=20, ncol=4, iad=3,
        ilp=0, isp=0, iads=1, itmx=8, itnw=7, nwtn=3, jac=0,
        ds=0.1, dsmin=0.001, dsmax=0.5,
        rl0=-1e300, rl1=1e300, a0=-1e300, a1=1e300,
        epsl=1e-6, epsu=1e-6, epss=1e-4,
        iid=0, iplt=0,
        nunstab=-1, nstab=-1,  # detect the saddle's stable/unstable manifold dimensions automatically
        iequib=0,              # the equilibrium is fixed (at the origin, set in stpnt above), not continued
        itwist=0,              # not a twisted homoclinic orbit
        istart=2,               # an explicit orbit guess is supplied via stpnt
    )


def test_converged_orbit_matches_closed_form_at_every_mesh_point():
    result = _process.run_continuation(
        _saddle_homoclinic_func, _saddle_homoclinic_stpnt, _saddle_homoclinic_settings(),
        icu=[1, _capi.HOMCONT_ORBIT_LENGTH_PARAMETER_INDEX_1_BASED],
    )
    labeled_points = [
        point for point in result.branches[0].points if point.homoclinic_orbit is not None
    ]
    assert len(labeled_points) >= 1

    point = labeled_points[0]
    orbit = point.homoclinic_orbit
    assert len(orbit.state) > 20

    mu = point.parameters[0]
    half_length = orbit.truncation_length / 2
    for normalized_time, state in zip(orbit.normalized_time, orbit.state):
        t = half_length * (2 * normalized_time - 1)
        expected_q1, expected_q2 = _exact_orbit(mu, t)
        assert math.isclose(state[0], expected_q1, abs_tol=1e-6)
        assert math.isclose(state[1], expected_q2, abs_tol=1e-6)


def test_orbit_approaches_the_saddle_equilibrium_at_both_ends():
    result = _process.run_continuation(
        _saddle_homoclinic_func, _saddle_homoclinic_stpnt, _saddle_homoclinic_settings(),
        icu=[1, _capi.HOMCONT_ORBIT_LENGTH_PARAMETER_INDEX_1_BASED],
    )
    point = next(p for p in result.branches[0].points if p.homoclinic_orbit is not None)
    orbit = point.homoclinic_orbit

    # both ends of the truncated interval should be close to the
    # saddle equilibrium (the origin) - this is the defining property
    # of a homoclinic orbit, checkable directly from the returned
    # state without any extra machinery
    left_end, right_end = orbit.state[0], orbit.state[-1]
    assert math.hypot(*left_end) < 1e-3
    assert math.hypot(*right_end) < 1e-3
