"""End-to-end test of restart_continuation for
IPS_PARABOLIC_STATIONARY_STATE (IPS=17) - a plain branch extension
(isw=1), not a locus continuation. Confirmed by reading
auto/src/parabolic.f90's own AUTOPE directly: CASE(17) (and its two
siblings, IPS=14/16) calls AUTOBV *directly*, bypassing
toolboxbv.f90's own INITBVP/ISW-dispatch logic general BVP's own
fold-of-BVP locus continuation needs (see
tests/test_general_bvp_restart_continuation.py) - so none of these
three parabolic sub-modes ever get INITBVP's own extended-system
doubling for a fold or branch-point locus, unlike general BVP or
IPS_PARABOLIC_WAVE_TRAIN (IPS=12, which reuses periodic.f90's own
machinery and does support one). Only "continue this exact run
further" is possible for these three.

The model, closed form and settings are the same bistable
(Nagumo) front already verified in
tests/test_parabolic_stationary_state.py (see that module's own
docstring for the full derivation) - this test picks up exactly where
that one leaves off: an initial short run finds a labeled point at the
model's own starting domain length, which is then restarted (isw=1)
to extend the domain length further. The restarted profile is checked
against the same closed form at the *new*, larger domain length -
confirming the restart genuinely continues the branch (not just
re-solves the same point), and that fixing the domain length longer
does not break the front profile's own accuracy.
"""

import math

from bifpy import _capi, _process


_BISTABILITY_PARAMETER = 0.5
_DIFFUSION_COEFFICIENT = 1.0
_TRANSITION_WIDTH = math.sqrt(2 * _DIFFUSION_COEFFICIENT)
_INITIAL_DOMAIN_LENGTH = 10.0


def _exact_profile(xi):
    u = 1.0 / (1.0 + math.exp(-xi / _TRANSITION_WIDTH))
    v = (1.0 / _TRANSITION_WIDTH) * u * (1 - u)
    return u, v


def _bistable_reaction_func(state, parameters):
    u = state[0]
    return [u * (1 - u) * (u - _BISTABILITY_PARAMETER)]


def _bistable_reaction_stpnt(state, parameters, normalized_time):
    parameters[_capi.PARABOLIC_DOMAIN_LENGTH_INDEX - 1] = _INITIAL_DOMAIN_LENGTH
    parameters[_capi.WAVE_DIFFUSION_COEFFICIENT_INDEX - 1] = _DIFFUSION_COEFFICIENT
    x = _INITIAL_DOMAIN_LENGTH * normalized_time
    state[0], state[1] = _exact_profile(x - _INITIAL_DOMAIN_LENGTH / 2)


def _bistable_reaction_bcnd(state_at_left, state_at_right, parameters):
    domain_length = parameters[_capi.PARABOLIC_DOMAIN_LENGTH_INDEX - 1]
    left_u, _ = _exact_profile(0 - domain_length / 2)
    right_u, _ = _exact_profile(domain_length - domain_length / 2)
    return [state_at_left[0] - left_u, state_at_right[0] - right_u]


def _settings(nmx):
    return dict(
        ips=_capi.IPS_PARABOLIC_STATIONARY_STATE,
        ndim=1, nicu=1, npar=_capi.WAVE_DIFFUSION_COEFFICIENT_INDEX,
        nbc=2, nint=0, nmx=nmx,
        ntst=20, ncol=4, iad=3,
        ilp=0, isp=0, iads=1, itmx=8, itnw=7, nwtn=3, jac=0,
        ds=0.5, dsmin=0.01, dsmax=2.0,
        rl0=-1e300, rl1=1e300, a0=-1e300, a1=1e300,
        epsl=1e-7, epsu=1e-7, epss=1e-5,
        iid=0, iplt=0,
    )


def _find_initial_point():
    result = _process.run_continuation(
        _bistable_reaction_func, _bistable_reaction_stpnt, _settings(nmx=3),
        icu=[_capi.PARABOLIC_DOMAIN_LENGTH_INDEX], bcnd=_bistable_reaction_bcnd,
    )
    return next(p for p in result.branches[0].points if p.boundary_value_solution is not None)


def test_restart_carries_tangent_data_the_original_run_needs():
    point = _find_initial_point()
    assert point.boundary_value_solution.tangent is not None


def test_restarted_front_matches_closed_form_at_the_new_domain_length():
    point = _find_initial_point()
    starting_length = point.all_parameters[_capi.PARABOLIC_DOMAIN_LENGTH_INDEX - 1]

    restarted = _process.restart_continuation(
        _bistable_reaction_func, _settings(nmx=5), icu=[_capi.PARABOLIC_DOMAIN_LENGTH_INDEX],
        restart_point=point, isw=1, bcnd=_bistable_reaction_bcnd,
    )
    final_point = next(
        p for p in reversed(restarted.branches[0].points) if p.boundary_value_solution is not None
    )
    domain_length = final_point.all_parameters[_capi.PARABOLIC_DOMAIN_LENGTH_INDEX - 1]
    # confirms the restart genuinely extended the branch, not just
    # re-solved the same starting point
    assert not math.isclose(domain_length, starting_length, rel_tol=1e-6)

    profile = final_point.boundary_value_solution
    for normalized_position, state in zip(profile.normalized_time, profile.state):
        x = domain_length * normalized_position
        expected_u, expected_v = _exact_profile(x - domain_length / 2)
        assert math.isclose(state[0], expected_u, abs_tol=1e-5)
        assert math.isclose(state[1], expected_v, abs_tol=1e-5)
