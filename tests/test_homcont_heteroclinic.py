"""End-to-end test of HomCont's heteroclinic orbits
(bifpy._capi.IPS_HOMCONT with settings["iequib"]=-1) - "heteroclinic
orbits to hyperbolic equilibria; the equilibria are specified
explicitly in PVLS" (Auto-07p manual, HomCont chapter, section
"IEQUIB"), the last remaining item from this session's HomCont
research besides twisted orbits (settings["itwist"]=1, still open -
see docs/TODO.md).

The model is the undamped pendulum, q1'=q2, q2'=-k*sin(q1) (k a free
parameter, held fixed at 1 throughout - included in icu only because
every HomCont continuation needs at least the two "base" free
parameters INHO's own NFREE bookkeeping expects, matching every other
HomCont test/demo's own icu shape, not because this model's own
equilibria depend on k). Its equilibria are at q1 = n*pi for integer n;
linearizing, q1=0 is a center (eigenvalues +/-i*sqrt(k), not
hyperbolic - IEQUIB=-1 requires hyperbolic equilibria, so this one
cannot be used), while q1=+/-pi is a saddle (eigenvalues +/-sqrt(k)) -
hyperbolic, as required.

The classic heteroclinic orbit connecting these two saddles (q1=-pi to
q1=+pi, "going over the top") has an exact, well-known closed form,
independently re-derived here (not merely asserted) from the energy
integral (1/2)*q2**2 - k*cos(q1) = k (the energy at the saddle q1=pi,
q2=0, with k=1 below) - separating variables and integrating (using
sec(u)+tan(u) = e^t for u=q1/2, a standard integral) gives:

    q1(t) = 4*arctan(exp(sqrt(k)*t)) - pi
    q2(t) = 2*sqrt(k) / cosh(sqrt(k)*t)

confirmed to solve the original ODE by direct differentiation and by
substitution back into the energy integral. As t -> -/+infinity,
q1 -> -/+pi and q2 -> 0, approaching each saddle along its own
manifold, exactly the defining property of a heteroclinic orbit.

Unlike every HomCont test elsewhere in this project, this needs a
pvls callback (bifpy._worker's own docstring - same signature as
stpnt minus normalized_time), not just stpnt: the manual is explicit
that IEQUIB=-1's own two equilibria are set via PVLS, not STPNT -
confirmed directly in auto/src/homcont.f90's own FBHO ("IF
((IEQUIB==0).OR.(IEQUIB==-1)) THEN CALL PVLS(NDM,U0,PAR)"). The left
equilibrium goes at PAR(12)/PAR(13)
(bifpy._capi.HOMCONT_EQUILIBRIUM_STATE_INDEX), the right at
PAR(14)/PAR(15) (HOMCONT_EQUILIBRIUM_STATE_INDEX + NDIM) - the second
range confirmed directly from FBHO's own "XEQUIB2(I)=PAR(NDM+11+I)"
for IEQUIB<0.
"""

import math

from bifpy import _capi, _process


_HALF_TRUNCATION_LENGTH = 15.0


def _pendulum_func(state, parameters):
    q1, q2 = state[0], state[1]
    k = parameters[0]
    return [q2, -k * math.sin(q1)]


def _exact_orbit(k, t):
    """The closed-form heteroclinic orbit derived in this module's own
    docstring, evaluated at time t for pendulum-frequency parameter k.
    """
    root_k = math.sqrt(k)
    q1 = 4 * math.atan(math.exp(root_k * t)) - math.pi
    q2 = 2 * root_k / math.cosh(root_k * t)
    return q1, q2


def _pendulum_stpnt(state, parameters, normalized_time):
    parameters[0] = 1.0
    parameters[_capi.HOMCONT_ORBIT_LENGTH_INDEX - 1] = 2 * _HALF_TRUNCATION_LENGTH
    t = _HALF_TRUNCATION_LENGTH * (2 * normalized_time - 1)
    state[0], state[1] = _exact_orbit(1.0, t)


def _pendulum_pvls(state, parameters):
    left_index = _capi.HOMCONT_EQUILIBRIUM_STATE_INDEX - 1
    right_index = left_index + 2  # NDIM=2 - see this module's own docstring
    parameters[left_index] = -math.pi
    parameters[left_index + 1] = 0.0
    parameters[right_index] = math.pi
    parameters[right_index + 1] = 0.0


def _pendulum_settings():
    return dict(
        ips=_capi.IPS_HOMCONT,
        ndim=2, nicu=2, npar=_capi.HOMCONT_EQUILIBRIUM_STATE_INDEX + 3,
        nbc=0, nint=0, nmx=1,
        ntst=30, ncol=4, iad=3,
        ilp=0, isp=0, iads=1, itmx=8, itnw=7, nwtn=3, jac=0,
        ds=0.1, dsmin=0.001, dsmax=0.5,
        rl0=-1e300, rl1=1e300, a0=-1e300, a1=1e300,
        epsl=1e-6, epsu=1e-6, epss=1e-4,
        iid=0, iplt=0,
        nunstab=-1, nstab=-1,
        iequib=-1,
        itwist=0,
        istart=2,
    )


def test_heteroclinic_orbit_matches_closed_form_at_every_mesh_point():
    result = _process.run_continuation(
        _pendulum_func, _pendulum_stpnt, _pendulum_settings(),
        icu=[1, _capi.HOMCONT_ORBIT_LENGTH_INDEX], pvls=_pendulum_pvls,
    )
    point = next(p for p in result.branches[0].points if p.homoclinic_orbit is not None)
    orbit = point.homoclinic_orbit
    assert len(orbit.state) > 20

    k = point.parameters[0]
    half_length = orbit.truncation_length / 2
    for normalized_time, state in zip(orbit.normalized_time, orbit.state):
        t = half_length * (2 * normalized_time - 1)
        expected_q1, expected_q2 = _exact_orbit(k, t)
        assert math.isclose(state[0], expected_q1, abs_tol=1e-6)
        assert math.isclose(state[1], expected_q2, abs_tol=1e-6)


def test_pvls_reports_the_two_distinct_equilibria():
    result = _process.run_continuation(
        _pendulum_func, _pendulum_stpnt, _pendulum_settings(),
        icu=[1, _capi.HOMCONT_ORBIT_LENGTH_INDEX], pvls=_pendulum_pvls,
    )
    point = next(p for p in result.branches[0].points if p.homoclinic_orbit is not None)

    left_index = _capi.HOMCONT_EQUILIBRIUM_STATE_INDEX - 1
    right_index = left_index + 2
    assert math.isclose(point.all_parameters[left_index], -math.pi, abs_tol=1e-9)
    assert math.isclose(point.all_parameters[left_index + 1], 0.0, abs_tol=1e-9)
    assert math.isclose(point.all_parameters[right_index], math.pi, abs_tol=1e-9)
    assert math.isclose(point.all_parameters[right_index + 1], 0.0, abs_tol=1e-9)


def test_orbit_approaches_each_saddle_at_its_own_end():
    result = _process.run_continuation(
        _pendulum_func, _pendulum_stpnt, _pendulum_settings(),
        icu=[1, _capi.HOMCONT_ORBIT_LENGTH_INDEX], pvls=_pendulum_pvls,
    )
    point = next(p for p in result.branches[0].points if p.homoclinic_orbit is not None)
    orbit = point.homoclinic_orbit

    left_end, right_end = orbit.state[0], orbit.state[-1]
    assert math.isclose(left_end[0], -math.pi, abs_tol=1e-5)
    assert math.isclose(right_end[0], math.pi, abs_tol=1e-5)
    assert math.isclose(left_end[1], 0.0, abs_tol=1e-5)
    assert math.isclose(right_end[1], 0.0, abs_tol=1e-5)
