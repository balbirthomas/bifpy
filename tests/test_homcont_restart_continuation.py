"""End-to-end test of HomCont's restart_continuation support
(bifpy._capi.IPS_HOMCONT) - the sixth problem type to get it, after
algebraic systems/equilibria, periodic orbits, general BVP, maps, and
IPS_OPTIMIZATION_OF_PERIODIC_SOLUTIONS.

Unlike every other problem type's own restart support, this is NOT a
locus continuation (isw=ISW_SPECIAL_POINT_LOCUS): confirmed by reading
Auto-07p's own real HomCont demos directly (auto-07p Debian package,
/usr/lib/auto-07p/demos/mtn/*.auto and c.mtn.*) - every restart in
mtn's own chain uses isw=1 (plain continuation, not a locus), just with
a previously-found labeled point as the new starting point instead of
an stpnt callback. See docs/TODO.md for the full research (including
why porting mtn's own full demo chain is out of scope for this
milestone - it also needs IPSI/IFIXED support, general test-function/
fixed-condition control HomCont's own settings do not yet expose).

The model, closed form, and settings mirror tests/test_homcont.py's
own saddle-homoclinic orbit exactly (q1'=q2, q2'=mu*q1-q1**2, closed
form q1(t)=(3*mu/2)*sech(sqrt(mu)*t/2)**2) - see that module's own
docstring for the full derivation. This test picks up exactly where
that one leaves off: instead of a single nmx=1 run, an initial run
computes one point (nmx=1, matching test_homcont.py exactly, so its
own labeled point is bit-for-bit the same starting point), which is
then restarted (isw=1) into a second run that takes a few further
continuation steps of its own (nmx=3, small ds/dsmax - deliberately
gentle, since this session's own research separately found that a
*single* run continuing this exact model past its very first point is
already numerically delicate at ds=0.1/dsmax=0.5 in real, unpatched
Auto-07p too, not a bifpy limitation - see docs/TODO.md's "iequib"
entry). The restarted run's own points are checked against the same
closed form used for the very first point, confirming the restart
file round-trip (bifpy._parsing.write_homoclinic_orbit_restart_record,
reading back HomoclinicOrbit.tangent - previously discarded by
attach_homoclinic_orbits, now kept, see docs/TODO.md) produces a
genuinely continued, not merely re-read, orbit family.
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


def _saddle_homoclinic_stpnt(state, parameters, normalized_time):
    parameters[0] = _MU
    parameters[_capi.HOMCONT_ORBIT_LENGTH_INDEX - 1] = 2 * _HALF_TRUNCATION_LENGTH
    equilibrium_index = _capi.HOMCONT_EQUILIBRIUM_STATE_INDEX - 1
    parameters[equilibrium_index] = 0.0
    parameters[equilibrium_index + 1] = 0.0
    t = _HALF_TRUNCATION_LENGTH * (2 * normalized_time - 1)
    state[0], state[1] = _exact_orbit(_MU, t)


def _saddle_homoclinic_settings(nmx, ds, dsmax):
    return dict(
        ips=_capi.IPS_HOMCONT,
        ndim=2, nicu=2, npar=_capi.HOMCONT_EQUILIBRIUM_STATE_INDEX + 1,
        nbc=0, nint=0, nmx=nmx,
        ntst=20, ncol=4, iad=3,
        ilp=0, isp=0, iads=1, itmx=8, itnw=7, nwtn=3, jac=0,
        ds=ds, dsmin=0.0005, dsmax=dsmax,
        rl0=-1e300, rl1=1e300, a0=-1e300, a1=1e300,
        epsl=1e-6, epsu=1e-6, epss=1e-4,
        iid=0, iplt=0,
        nunstab=-1, nstab=-1,
        iequib=0,
        itwist=0,
        istart=2,
    )


def _find_initial_point():
    result = _process.run_continuation(
        _saddle_homoclinic_func, _saddle_homoclinic_stpnt,
        _saddle_homoclinic_settings(nmx=1, ds=0.1, dsmax=0.5),
        icu=[1, _capi.HOMCONT_ORBIT_LENGTH_INDEX],
    )
    return next(p for p in result.branches[0].points if p.homoclinic_orbit is not None)


def test_restart_carries_tangent_data_the_original_run_needs():
    point = _find_initial_point()
    assert point.homoclinic_orbit.tangent is not None
    assert point.homoclinic_orbit.tangent.active_parameters == (1, _capi.HOMCONT_ORBIT_LENGTH_INDEX)


def test_restarted_orbits_match_closed_form_at_every_mesh_point():
    point = _find_initial_point()

    restarted = _process.restart_continuation(
        _saddle_homoclinic_func,
        _saddle_homoclinic_settings(nmx=3, ds=0.01, dsmax=0.02),
        icu=[1, _capi.HOMCONT_ORBIT_LENGTH_INDEX],
        restart_point=point, isw=1,
    )
    labeled_points = [p for p in restarted.branches[0].points if p.homoclinic_orbit is not None]
    assert len(labeled_points) >= 1

    for restarted_point in labeled_points:
        orbit = restarted_point.homoclinic_orbit
        mu = restarted_point.parameters[0]
        half_length = orbit.truncation_length / 2
        for normalized_time, state in zip(orbit.normalized_time, orbit.state):
            t = half_length * (2 * normalized_time - 1)
            expected_q1, expected_q2 = _exact_orbit(mu, t)
            assert math.isclose(state[0], expected_q1, abs_tol=1e-4)
            assert math.isclose(state[1], expected_q2, abs_tol=1e-4)


def test_restart_genuinely_continues_the_branch_not_just_rereads_it():
    point = _find_initial_point()
    starting_mu = point.parameters[0]

    restarted = _process.restart_continuation(
        _saddle_homoclinic_func,
        _saddle_homoclinic_settings(nmx=3, ds=0.01, dsmax=0.02),
        icu=[1, _capi.HOMCONT_ORBIT_LENGTH_INDEX],
        restart_point=point, isw=1,
    )
    final_point = restarted.branches[0].points[-1]
    assert final_point.parameters[0] != starting_mu
