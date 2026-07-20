"""End-to-end test of HomCont's twisted homoclinic orbits
(bifpy._capi.IPS_HOMCONT with settings["itwist"]=1) - "the computation
of orientation" (Auto-07p manual, HomCont chapter), the last remaining
item from this session's HomCont research (see docs/TODO.md).

ITWIST=1 doubles the state Auto-07p continues: the model's own true
state (NDM components, "u") plus an "adjoint" direction ("v", also NDM
components) that measures whether the orbit's own stable/unstable
manifolds approach the equilibrium with a twist (an orientable vs.
non-orientable homoclinic orbit - see Sandstede's work on orbit-flip/
inclination-flip bifurcations, the phenomena this detects). Confirmed
directly by reading auto/src/homcont.f90 rather than assumed: STPNHO's
own ISTART=2 (cold-start) path (via toolboxbv.f90's STPNBV/STPNUB)
calls the user's stpnt with AP%NDIM already doubled (INHO's own
"IF(ITWIST==1) NDIM=NDM*2"), and never wires up a separate "adjoint
func" callback - FFHO/FNHO build the entire second half automatically,
from finite differences of the model's own ordinary func, so bifpy's
func callback is completely unchanged from every other HomCont test
(and jac=0 remains mandatory, for the same reason established there).

FNHO's own comment for what the second half of the doubled system
actually solves: "F = -(Df(u))^T U + PAR(10)*f(u)" - the adjoint
variational equation, forced by the model's own vector field, scaled
by PAR(10) (a free scalar Auto-07p auto-appends to the continuation
parameters, mirroring the auto-appended equilibrium coordinates
IEQUIB!=0 already established, using Auto-07p's own reserved PAR(10)
slot - see the manual: "For the adjoint variational equations, PAR(10)
is used").

This has an exact closed form for the same saddle-homoclinic model
tests/test_homcont.py already uses (q1'=q2, q2'=mu*q1-q1**2), derived
here independently (not merely asserted) rather than solved
numerically: writing out the two adjoint-equation components
(v = (v1, v2), Df(u) = [[0,1],[mu-2*q1,0]]),

    v1' = (2*q1-mu)*v2 + PAR(10)*q2
    v2' = -v1 + PAR(10)*(mu*q1-q1**2)

substituting v1 = -v2' + PAR(10)*(mu*q1-q1**2) (from the second
equation) into the first gives a single second-order equation for v2:

    v2'' = (mu-2*q1)*v2 + PAR(10)*q1'*[(mu-2*q1)-1]

Differentiating the model's own defining equation q1''=mu*q1-q1**2
once more gives q1'''=(mu-2*q1)*q1' - i.e. q1'(t)=q2(t) itself already
solves the *homogeneous* equation w''=(mu-2*q1)*w exactly. Since q2(t)
decays to 0 at both truncated ends (a soliton profile), it is exactly
the bounded solution the boundary conditions need - no PAR(10) forcing
is required for it (PAR(10)=0 makes the extra term vanish identically,
consistent - not merely convenient). Taking v2(t)=q2(t) and back-
substituting v1 = -v2' = -q1''(t) = -(mu*q1(t)-q1(t)**2) gives the
complete adjoint solution:

    v1(t) = -(mu*q1(t) - q1(t)**2)
    v2(t) = q2(t)

Used directly below as stpnt's own initial guess for the second half
of the doubled state - confirmed (not merely hoped) to already be the
exact answer: Auto-07p converges to this guess essentially unchanged
(residual at the level of solver round-off, not truncation error),
and PAR(10) converges to exactly 0, both confirming the derivation
above rather than an accidental close match.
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
    """The closed-form homoclinic orbit derived in tests/test_homcont.py's
    own docstring, evaluated at time t for growth rate mu.
    """
    k = math.sqrt(mu) / 2
    sech_squared = 1.0 / math.cosh(k * t) ** 2
    q1 = 1.5 * mu * sech_squared
    q2 = -3 * mu * k * sech_squared * math.tanh(k * t)
    return q1, q2


def _exact_adjoint(mu, q1, q2):
    """The closed-form adjoint direction derived in this module's own
    docstring, evaluated from the orbit's own state (q1, q2) at growth
    rate mu.
    """
    return -(mu * q1 - q1 ** 2), q2


def _saddle_homoclinic_stpnt(state, parameters, normalized_time):
    parameters[0] = _MU
    parameters[_capi.HOMCONT_ORBIT_LENGTH_INDEX - 1] = 2 * _HALF_TRUNCATION_LENGTH
    equilibrium_index = _capi.HOMCONT_EQUILIBRIUM_STATE_INDEX - 1
    parameters[equilibrium_index] = 0.0      # the saddle equilibrium is the origin
    parameters[equilibrium_index + 1] = 0.0
    t = _HALF_TRUNCATION_LENGTH * (2 * normalized_time - 1)
    q1, q2 = _exact_orbit(_MU, t)
    state[0], state[1] = q1, q2
    state[2], state[3] = _exact_adjoint(_MU, q1, q2)


def _saddle_homoclinic_settings():
    return dict(
        ips=_capi.IPS_HOMCONT,
        ndim=2, nicu=2, npar=_capi.HOMCONT_EQUILIBRIUM_STATE_INDEX + 1,
        nbc=0, nint=0, nmx=1,
        ntst=20, ncol=4, iad=3,
        ilp=0, isp=0, iads=1, itmx=8, itnw=7, nwtn=3, jac=0,
        ds=0.1, dsmin=0.001, dsmax=0.5,
        rl0=-1e300, rl1=1e300, a0=-1e300, a1=1e300,
        epsl=1e-6, epsu=1e-6, epss=1e-4,
        iid=0, iplt=0,
        nunstab=-1, nstab=-1,
        iequib=0,
        itwist=1,               # detect twist - the doubled adjoint system above
        istart=2,
    )


def test_orbit_and_adjoint_match_closed_form_at_every_mesh_point():
    result = _process.run_continuation(
        _saddle_homoclinic_func, _saddle_homoclinic_stpnt, _saddle_homoclinic_settings(),
        icu=[1, _capi.HOMCONT_ORBIT_LENGTH_INDEX],
    )
    point = next(p for p in result.branches[0].points if p.homoclinic_orbit is not None)
    orbit = point.homoclinic_orbit
    assert len(orbit.state) > 20
    # ITWIST=1 doubles NDIM - each mesh point carries the model's own
    # state (2 components) followed by the adjoint direction (2 more).
    assert len(orbit.state[0]) == 4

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


def test_adjoint_forcing_parameter_converges_to_zero():
    # PAR(10) (Auto-07p's own reserved slot for the adjoint's forcing
    # scalar - see this module's own docstring) should converge to
    # exactly 0 for this model, confirming the closed-form derivation
    # (the homogeneous adjoint solution above already satisfies the
    # boundary conditions with no forcing needed).
    result = _process.run_continuation(
        _saddle_homoclinic_func, _saddle_homoclinic_stpnt, _saddle_homoclinic_settings(),
        icu=[1, _capi.HOMCONT_ORBIT_LENGTH_INDEX],
    )
    point = next(p for p in result.branches[0].points if p.homoclinic_orbit is not None)
    assert math.isclose(point.all_parameters[9], 0.0, abs_tol=1e-8)
