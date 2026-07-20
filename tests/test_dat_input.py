"""End-to-end test of run_continuation's own dat= parameter (Auto-07p's
"dat" AUTO-constant - manual, "Starting Strategies", mechanism (ii)):
supplying a cold start's whole starting-orbit shape directly, instead
of computing it point by point in stpnt. See
bifpy._parsing.write_dat_file and bifpy._process.run_continuation's own
docstrings for the exact mechanism (reverse-engineered directly from
STPNUB, auto/src/toolboxbv.f90 - the routine that reads it back in).

This module covers the two array-like shapes dat= accepts (an object
with normalized_time/state attributes - i.e. an orbit straight out of
an earlier bifpy result - and a plain (times, states) pair); the file-
path shape is covered separately in
tests/test_dat_input_saddle_node_homoclinic.py, which ports a real
Auto-07p demo's own bundled .dat file.

Both tests here reuse the exact saddle-homoclinic model and closed form
already independently derived and verified in tests/test_homcont.py
(q1'=q2, q2'=mu*q1-q1**2, q1(t)=(3*mu/2)*sech(sqrt(mu)*t/2)**2) - a
cold-start run computes a converged orbit the ordinary way (via
stpnt), then a *second*, entirely separate run_continuation call is
fed that orbit's own data via dat=, with a stpnt that only sets
parameters and leaves state alone (state stpnt computes is discarded
by Auto-07p itself whenever dat is used - confirmed directly from
STPNUB's own source, not assumed) - directly demonstrating the
ergonomic goal dat= exists for: taking an orbit from an earlier bifpy
run and feeding it straight into a fresh one, with no reshaping.

**A real, quantitatively-confirmed numerical effect worth documenting
explicitly, not just tolerated with a loose tolerance**: Auto-07p's own
STPNUB unconditionally resamples dat= data onto its own working mesh
via ADAPT2 whenever a dat file is used (confirmed independent of the
iad AUTO-constant - tried iad=0 and iad=3, identical result down to
every printed digit), introducing a modest, genuine discretization
error even when the input orbit is already essentially exact - checked
directly, not assumed: the error scales as roughly O(h^2) in the mesh
spacing (quartering as ntst doubles: ~6e-3, ~1.5e-3, ~3.7e-4, ~9.3e-5
for ntst=20/40/80/160 respectively), exactly the signature of a
genuine resampling/discretization effect, not a bug. The tests below
use a mesh fine enough (ntst=80) for a tight, still-meaningful
tolerance, and document why a much looser one would also be legitimate
at a coarser mesh.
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
    """The closed-form homoclinic orbit derived in
    tests/test_homcont.py's own docstring.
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


def _saddle_homoclinic_stpnt_parameters_only(state, parameters, normalized_time):
    # deliberately does not set state at all - dat= supplies it, and
    # whatever state a model's own stpnt computes is discarded by
    # Auto-07p itself in this case (see this module's own docstring),
    # so a real model needs no special-casing to also support dat=;
    # this variant just demonstrates that state can be left untouched.
    parameters[0] = _MU
    parameters[_capi.HOMCONT_ORBIT_LENGTH_INDEX - 1] = 2 * _HALF_TRUNCATION_LENGTH
    equilibrium_index = _capi.HOMCONT_EQUILIBRIUM_STATE_INDEX - 1
    parameters[equilibrium_index] = 0.0
    parameters[equilibrium_index + 1] = 0.0


def _saddle_homoclinic_settings(ntst=80):
    return dict(
        ips=_capi.IPS_HOMCONT,
        ndim=2, nicu=2, npar=_capi.HOMCONT_EQUILIBRIUM_STATE_INDEX + 1,
        nbc=0, nint=0, nmx=1,
        ntst=ntst, ncol=4, iad=3,
        ilp=0, isp=0, iads=1, itmx=8, itnw=7, nwtn=3, jac=0,
        ds=0.1, dsmin=0.001, dsmax=0.5,
        rl0=-1e300, rl1=1e300, a0=-1e300, a1=1e300,
        epsl=1e-6, epsu=1e-6, epss=1e-4,
        iid=0, iplt=0,
        nunstab=-1, nstab=-1,
        iequib=0, itwist=0, istart=2,
    )


def _cold_start_orbit():
    result = _process.run_continuation(
        _saddle_homoclinic_func, _saddle_homoclinic_stpnt, _saddle_homoclinic_settings(),
        icu=[1, _capi.HOMCONT_ORBIT_LENGTH_INDEX],
    )
    point = next(p for p in result.branches[0].points if p.homoclinic_orbit is not None)
    return point


def _assert_matches_closed_form(point, abs_tol):
    orbit = point.homoclinic_orbit
    mu = point.parameters[0]
    half_length = orbit.truncation_length / 2
    for normalized_time, state in zip(orbit.normalized_time, orbit.state):
        t = half_length * (2 * normalized_time - 1)
        expected_q1, expected_q2 = _exact_orbit(mu, t)
        assert math.isclose(state[0], expected_q1, abs_tol=abs_tol)
        assert math.isclose(state[1], expected_q2, abs_tol=abs_tol)


def test_dat_accepts_an_orbit_object_from_an_earlier_run():
    first_point = _cold_start_orbit()
    orbit = first_point.homoclinic_orbit

    result = _process.run_continuation(
        _saddle_homoclinic_func, _saddle_homoclinic_stpnt_parameters_only,
        _saddle_homoclinic_settings(), icu=[1, _capi.HOMCONT_ORBIT_LENGTH_INDEX],
        dat=orbit,
    )
    point = next(p for p in result.branches[0].points if p.homoclinic_orbit is not None)

    # the truncation length and mu still come from stpnt as usual (dat
    # only supplies the state profile, never parameters)
    assert math.isclose(point.homoclinic_orbit.truncation_length, 2 * _HALF_TRUNCATION_LENGTH)
    assert math.isclose(point.parameters[0], _MU, rel_tol=1e-6)
    _assert_matches_closed_form(point, abs_tol=5e-4)


def test_dat_accepts_a_plain_times_states_pair():
    first_point = _cold_start_orbit()
    orbit = first_point.homoclinic_orbit
    # unpacked into plain lists rather than passed as the orbit object
    # itself - the shape external data (e.g. reshaped from
    # scipy.integrate.solve_ivp's own t/y arrays) would take
    times = list(orbit.normalized_time)
    states = [list(s) for s in orbit.state]

    result = _process.run_continuation(
        _saddle_homoclinic_func, _saddle_homoclinic_stpnt_parameters_only,
        _saddle_homoclinic_settings(), icu=[1, _capi.HOMCONT_ORBIT_LENGTH_INDEX],
        dat=(times, states),
    )
    point = next(p for p in result.branches[0].points if p.homoclinic_orbit is not None)
    _assert_matches_closed_form(point, abs_tol=5e-4)
