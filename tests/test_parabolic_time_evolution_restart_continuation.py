"""End-to-end test of restart_continuation for
IPS_PARABOLIC_TIME_EVOLUTION_PERIODIC (IPS=14) and
IPS_PARABOLIC_TIME_EVOLUTION (IPS=16) - the last item in
docs/TODO.md's "Sub-feature gaps" section, Parabolic PDEs entry:
"structurally identical to IPS_PARABOLIC_STATIONARY_STATE's own [restart],
now verified, so high confidence, but never itself independently
checked."

Confirmed here: both work, the same plain branch-extension (isw=1)
restart already verified for IPS_PARABOLIC_STATIONARY_STATE in
tests/test_parabolic_stationary_state_restart_continuation.py's own
docstring (AUTOPE's own CASE(14)/CASE(16)/CASE(17) all call AUTOBV
directly, bypassing the extended-system machinery general BVP's own
locus continuations need) - reusing the exact decaying-Fourier-mode
models already verified in tests/test_parabolic_time_evolution.py.

**A genuine methodology point worth a docstring note, not a bug**:
Auto-07p only ever attaches full-mesh profile data
(`point.boundary_value_solution`) to *labeled* points (`NPR=0` by
default - not exposed as a bifpy setting - means only special/end
points get one, the same convention already documented for
`IPS_PARABOLIC_WAVE_TRAIN`'s own fold-locus tests) - restarting must
therefore pick the *last* labeled point of the cold-start run, not
simply the first one found, to genuinely continue from where that run
left off rather than restarting the whole evolution over from t=0 (an
easy mistake to make when first trying this, caught directly by
checking that the restarted run's own final time is later than the
point restarted from, not merely assumed).
"""

import math

from bifpy import _capi, _process


_DIFFUSION_COEFFICIENT = 1.0
_DOMAIN_LENGTH = 2 * math.pi


def _cosine_mode_func(state, parameters):
    return [0.0]  # f(u) = 0: the plain heat equation


def _cosine_wavenumber():
    return 2 * math.pi / _DOMAIN_LENGTH


def _exact_cosine_mode(x, t):
    """The closed-form decaying cosine mode derived in
    tests/test_parabolic_time_evolution.py's own docstring.
    """
    k = _cosine_wavenumber()
    decay = math.exp(-_DIFFUSION_COEFFICIENT * k ** 2 * t)
    return math.cos(k * x) * decay, -k * math.sin(k * x) * decay


def _cosine_mode_stpnt(state, parameters, normalized_time):
    parameters[_capi.TIME_INDEX - 1] = 0.0
    parameters[_capi.PARABOLIC_PREVIOUS_TIME_INDEX - 1] = 0.0
    parameters[_capi.PARABOLIC_DOMAIN_LENGTH_INDEX - 1] = _DOMAIN_LENGTH
    parameters[_capi.WAVE_DIFFUSION_COEFFICIENT_INDEX - 1] = _DIFFUSION_COEFFICIENT
    x = _DOMAIN_LENGTH * normalized_time
    state[0], state[1] = _exact_cosine_mode(x, 0.0)


def _periodic_settings(nmx):
    return dict(
        ips=_capi.IPS_PARABOLIC_TIME_EVOLUTION_PERIODIC,
        ndim=1, nicu=1, npar=_capi.WAVE_DIFFUSION_COEFFICIENT_INDEX,
        nbc=0, nint=0, nmx=nmx,
        ntst=30, ncol=4, iad=3,
        ilp=0, isp=0, iads=1, itmx=8, itnw=7, nwtn=3, jac=0,
        ds=0.002, dsmin=0.0001, dsmax=0.01,
        rl0=-1e300, rl1=1e300, a0=-1e300, a1=1e300,
        epsl=1e-7, epsu=1e-7, epss=1e-5,
        iid=0, iplt=0,
    )


def test_periodic_time_evolution_restart_continues_and_matches_closed_form():
    result = _process.run_continuation(
        _cosine_mode_func, _cosine_mode_stpnt, _periodic_settings(nmx=5),
        icu=[_capi.TIME_INDEX],
    )
    # the *last* labeled point, not the first - see this module's own
    # docstring for why that distinction matters here
    point = next(p for p in reversed(result.branches[0].points) if p.boundary_value_solution is not None)
    assert point.boundary_value_solution.tangent is not None
    starting_time = point.parameters[0]

    restarted = _process.restart_continuation(
        _cosine_mode_func, _periodic_settings(nmx=15), icu=[_capi.TIME_INDEX],
        restart_point=point, isw=1,
    )
    final_point = next(
        p for p in reversed(restarted.branches[0].points) if p.boundary_value_solution is not None
    )
    # confirms the restart genuinely continued the evolution forward
    # in time, not merely re-solved the same starting point
    assert final_point.parameters[0] > starting_time

    max_error = 0.0
    for p in restarted.branches[0].points:
        t = p.parameters[0]
        expected_u, _ = _exact_cosine_mode(0.0, t)
        max_error = max(max_error, abs(p.state[0] - expected_u))
    # loose, deliberately: implicit Euler is only first-order accurate
    # (see tests/test_parabolic_time_evolution.py's own docstring)
    assert max_error < 1e-2


def _sine_mode_func(state, parameters):
    return [0.0]


def _sine_wavenumber():
    return math.pi / _DOMAIN_LENGTH


def _exact_sine_mode(x, t):
    """The closed-form decaying sine mode derived in
    tests/test_parabolic_time_evolution.py's own docstring.
    """
    k = _sine_wavenumber()
    decay = math.exp(-_DIFFUSION_COEFFICIENT * k ** 2 * t)
    return math.sin(k * x) * decay, k * math.cos(k * x) * decay


def _sine_mode_stpnt(state, parameters, normalized_time):
    parameters[_capi.TIME_INDEX - 1] = 0.0
    parameters[_capi.PARABOLIC_PREVIOUS_TIME_INDEX - 1] = 0.0
    parameters[_capi.PARABOLIC_DOMAIN_LENGTH_INDEX - 1] = _DOMAIN_LENGTH
    parameters[_capi.WAVE_DIFFUSION_COEFFICIENT_INDEX - 1] = _DIFFUSION_COEFFICIENT
    x = _DOMAIN_LENGTH * normalized_time
    state[0], state[1] = _exact_sine_mode(x, 0.0)


def _sine_mode_bcnd(state_at_left, state_at_right, parameters):
    return [state_at_left[0], state_at_right[0]]


def _user_bc_settings(nmx):
    settings = _periodic_settings(nmx)
    settings["ips"] = _capi.IPS_PARABOLIC_TIME_EVOLUTION
    settings["nbc"] = 2
    return settings


def test_user_supplied_bc_time_evolution_restart_continues_and_matches_closed_form():
    result = _process.run_continuation(
        _sine_mode_func, _sine_mode_stpnt, _user_bc_settings(nmx=5),
        icu=[_capi.TIME_INDEX], bcnd=_sine_mode_bcnd,
    )
    point = next(p for p in reversed(result.branches[0].points) if p.boundary_value_solution is not None)
    assert point.boundary_value_solution.tangent is not None
    starting_time = point.parameters[0]

    restarted = _process.restart_continuation(
        _sine_mode_func, _user_bc_settings(nmx=15), icu=[_capi.TIME_INDEX],
        restart_point=point, isw=1, bcnd=_sine_mode_bcnd,
    )
    final_point = next(
        p for p in reversed(restarted.branches[0].points) if p.boundary_value_solution is not None
    )
    assert final_point.parameters[0] > starting_time

    max_error = 0.0
    for p in restarted.branches[0].points:
        t = p.parameters[0]
        # the domain's own midpoint, not x=0 - see
        # tests/test_parabolic_time_evolution.py's own docstring for
        # why (x=0 is fixed at exactly 0 by this model's own boundary
        # condition, so checking against it would be uninformative)
        expected_u, _ = _exact_sine_mode(_DOMAIN_LENGTH / 2, t)
        max_error = max(max_error, abs(p.state[0] - expected_u))
    assert max_error < 1e-2
