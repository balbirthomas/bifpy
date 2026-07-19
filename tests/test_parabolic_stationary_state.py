"""End-to-end test of parabolic stationary-state continuation
(Auto-07p's IPS_PARABOLIC_STATIONARY_STATE, its IPS=17) - the second
parabolic-PDE sub-mode bifpy supports, after IPS_PARABOLIC_WAVES (see
tests/test_parabolic_waves.py).

Unlike IPS_PARABOLIC_WAVES (which continues the trivial, spatially-
constant solutions of a reaction-diffusion equation's own associated
travelling-wave ODE - see that module's own docstring), this sub-mode
computes a genuine, non-constant spatial profile directly: a solution
of D*u_xx + f(u) = 0 (a standing, non-travelling stationary state)
over a finite spatial domain [0, L], with boundary conditions supplied
via bcnd (the same callback general boundary value problems use - see
bifpy._worker's own docstring) - confirmed by reading FNSP directly:
auto/src/parabolic.f90's FNSP builds exactly this ODE (no wave-speed
term, unlike FNWS), reusing auto/src/toolboxbv.f90's own FNCSBV (the
identical test-function dispatcher general BVP uses) for its fort.8/
fort.9 output.

The model is the classic bistable (Nagumo) reaction, f(u) = u(1-u)(u-a),
with a = 1/2 specifically - the one value at which a standing
(zero-speed) front connecting u=0 and u=1 exists, confirmed
independently (not merely asserted) via the energy integral
(D/2)*(u')**2 + F(u) = const (from multiplying D*u'' + f(u) = 0 by u'
and integrating), which only permits a front connecting u=0 and u=1
(both being equilibria, F'(u)=f(u)=0 there) when F(0) = F(1) - solving
this condition for the cubic f(u) above gives exactly a = 1/2. This is
also a direct cross-check against the closed form independently
derived for the *travelling* version of the same reaction (see
docs/TODO.md) - that front's own exact speed formula,
c = sqrt(2*D)*(a - 1/2), correctly predicts c = 0 exactly at a = 1/2,
the standing-front case computed here.

Solving the same energy integral at a = 1/2 with a sech**2 ansatz
gives the exact profile:

    u(x) = 1 / (1 + exp(-(x - L/2) / sqrt(2*D)))

used directly below both as bifpy's own starting guess (stpnt) and the
boundary-condition targets (bcnd, evaluated at the domain's own two
ends, x=0 and x=L, rather than at the idealised limits 0 and 1 a
front only truly reaches as x -> +/-infinity) - this makes the exact
profile above a genuine, exact solution of the discretised boundary
value problem at every continued domain length L, not just
approximately for a sufficiently long one.
"""

import math
import pathlib
import shutil

from bifpy import _capi, _parsing, _process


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
    parameters[_capi.PARABOLIC_DOMAIN_LENGTH_PARAMETER_INDEX_1_BASED - 1] = _INITIAL_DOMAIN_LENGTH
    parameters[_capi.WAVE_DIFFUSION_COEFFICIENT_START_INDEX_1_BASED - 1] = _DIFFUSION_COEFFICIENT
    x = _INITIAL_DOMAIN_LENGTH * normalized_time
    state[0], state[1] = _exact_profile(x - _INITIAL_DOMAIN_LENGTH / 2)


def _bistable_reaction_bcnd(state_at_left, state_at_right, parameters):
    domain_length = parameters[_capi.PARABOLIC_DOMAIN_LENGTH_PARAMETER_INDEX_1_BASED - 1]
    left_u, _ = _exact_profile(0 - domain_length / 2)
    right_u, _ = _exact_profile(domain_length - domain_length / 2)
    return [state_at_left[0] - left_u, state_at_right[0] - right_u]


def _settings():
    return dict(
        ips=_capi.IPS_PARABOLIC_STATIONARY_STATE,
        ndim=1, nicu=1, npar=_capi.WAVE_DIFFUSION_COEFFICIENT_START_INDEX_1_BASED,
        nbc=2, nint=0, nmx=10,
        ntst=20, ncol=4, iad=3,
        ilp=0, isp=0, iads=1, itmx=8, itnw=7, nwtn=3, jac=0,
        ds=0.5, dsmin=0.01, dsmax=2.0,
        rl0=-1e300, rl1=1e300, a0=-1e300, a1=1e300,
        epsl=1e-7, epsu=1e-7, epss=1e-5,
        iid=0, iplt=0,
    )


def test_stationary_front_matches_closed_form_at_every_mesh_point():
    # general-BVP-family problem types (this one included) do not yet
    # attach a full mesh profile through the public API (see
    # docs/TODO.md) - read fort.8 directly instead, the same way
    # this milestone's own research did, keeping the raw output
    # directory around rather than letting run_continuation delete it.
    captured_output_dir = {}
    original_rmtree = shutil.rmtree

    def capture_then_skip_rmtree(path, *args, **kwargs):
        captured_output_dir["path"] = path

    shutil.rmtree = capture_then_skip_rmtree
    try:
        result = _process.run_continuation(
            _bistable_reaction_func, _bistable_reaction_stpnt, _settings(),
            icu=[_capi.PARABOLIC_DOMAIN_LENGTH_PARAMETER_INDEX_1_BASED],
            bcnd=_bistable_reaction_bcnd,
        )
        fort8_path = pathlib.Path(captured_output_dir["path"]) / "fort.8"
        orbits_by_label, all_parameters_by_label = _parsing.parse_fort8_periodic_orbits(fort8_path)
    finally:
        shutil.rmtree = original_rmtree
        shutil.rmtree(captured_output_dir["path"])

    assert len(result.branches[0].points) > 5
    assert len(orbits_by_label) >= 2

    for label, profile in orbits_by_label.items():
        domain_length = all_parameters_by_label[label][
            _capi.PARABOLIC_DOMAIN_LENGTH_PARAMETER_INDEX_1_BASED - 1
        ]
        for normalized_position, state in zip(profile.normalized_time, profile.state):
            x = domain_length * normalized_position
            expected_u, expected_v = _exact_profile(x - domain_length / 2)
            assert math.isclose(state[0], expected_u, abs_tol=1e-5)
            assert math.isclose(state[1], expected_v, abs_tol=1e-5)
