"""End-to-end test of parabolic wave-train continuation (Auto-07p's
IPS_PARABOLIC_WAVE_TRAIN, its IPS=12) - the third parabolic-PDE
sub-mode bifpy supports, after IPS_PARABOLIC_WAVES and
IPS_PARABOLIC_STATIONARY_STATE (see tests/test_parabolic_waves.py,
tests/test_parabolic_stationary_state.py).

This sub-mode computes a genuine, non-constant, *periodic* solution of
a parabolic PDE's own associated wave ODE, D*u_xx + f(u) = 0 (a
"standing" wave train, wave speed 0 - the same wave ODE
IPS_PARABOLIC_WAVES's own FNWS builds, confirmed directly:
auto/src/parabolic.f90's FNWP calls FNWS itself before scaling by the
wave train's own spatial period) - and, confirmed by reading
AUTOPE's own IPS=12 dispatch directly, reuses periodic.f90's own
BCPS/ICPS/STPNPS/FNCSPS *verbatim* - the exact same periodicity
boundary condition, phase condition, starting-point convention and
test-function dispatcher IPS_PERIODIC_ORBIT itself uses, just with
FNWP (wrapping FNWS) in place of plain FUNI. No new callback is
needed - the same as IPS_PARABOLIC_WAVES and IPS_PARABOLIC_STATIONARY_STATE.

The model is u_t = D*u_xx + lambda*sin(u) (a linear-in-lambda,
sine-nonlinear-in-u reaction), whose standing wave train (wave speed
0) satisfies D*u_xx + lambda*sin(u) = 0 - the classic pendulum
equation after rescaling x by sqrt(lambda/D) - with the exact, closed-
form periodic (libration) solution

    u(x) = 2*arcsin(k*sn(sqrt(lambda/D)*x, k))

(k the elliptic modulus, sn a Jacobi elliptic function - see
scipy.special.ellipj) and exact spatial period (wavelength)
L = sqrt(D/lambda) * 4*K(k) (K the complete elliptic integral of the
first kind - see scipy.special.ellipk). Both the profile formula and
its own derivative were independently verified by finite-difference
substitution back into the governing ODE before being used here (see
docs/TODO.md), not merely recalled from memory.
"""

import math
import pathlib
import shutil

from scipy.special import ellipj, ellipk

from bifpy import _capi, _parsing, _process


_DIFFUSION_COEFFICIENT = 1.0
_ELLIPTIC_MODULUS = 0.6
_INITIAL_GROWTH_RATE = 1.0


def _exact_profile(x, growth_rate):
    argument = math.sqrt(growth_rate / _DIFFUSION_COEFFICIENT) * x
    sn, cn, dn, _ = ellipj(argument, _ELLIPTIC_MODULUS ** 2)
    u = 2 * math.asin(_ELLIPTIC_MODULUS * sn)
    v = (
        2 * _ELLIPTIC_MODULUS * cn * dn / math.sqrt(1 - _ELLIPTIC_MODULUS ** 2 * sn ** 2)
        * math.sqrt(growth_rate / _DIFFUSION_COEFFICIENT)
    )
    return u, v


def _exact_wavelength(growth_rate):
    return math.sqrt(_DIFFUSION_COEFFICIENT / growth_rate) * 4 * ellipk(_ELLIPTIC_MODULUS ** 2)


def _sine_reaction_func(state, parameters):
    u = state[0]
    growth_rate = parameters[0]
    return [growth_rate * math.sin(u)]


def _sine_reaction_stpnt(state, parameters, normalized_time):
    parameters[0] = _INITIAL_GROWTH_RATE
    parameters[_capi.WAVE_SPEED_PARAMETER_INDEX_1_BASED - 1] = 0.0  # a standing, not travelling, wave train
    parameters[_capi.WAVE_DIFFUSION_COEFFICIENT_START_INDEX_1_BASED - 1] = _DIFFUSION_COEFFICIENT
    wavelength = _exact_wavelength(_INITIAL_GROWTH_RATE)
    parameters[_capi.WAVE_TRAIN_WAVELENGTH_PARAMETER_INDEX_1_BASED - 1] = wavelength
    x = wavelength * normalized_time
    state[0], state[1] = _exact_profile(x, _INITIAL_GROWTH_RATE)


def _settings():
    return dict(
        ips=_capi.IPS_PARABOLIC_WAVE_TRAIN,
        ndim=1, nicu=2, npar=_capi.WAVE_DIFFUSION_COEFFICIENT_START_INDEX_1_BASED,
        nbc=0, nint=0, nmx=3,
        ntst=30, ncol=4, iad=3,
        ilp=0, isp=0, iads=1, itmx=8, itnw=7, nwtn=3, jac=0,
        ds=0.05, dsmin=0.001, dsmax=0.1,
        rl0=-1e300, rl1=1e300, a0=-1e300, a1=1e300,
        epsl=1e-7, epsu=1e-7, epss=1e-5,
        iid=0, iplt=0,
    )


def test_wave_train_matches_closed_form_at_every_mesh_point():
    # general-BVP-family problem types do not yet attach a full mesh
    # profile through the public API (see docs/TODO.md) - read fort.8
    # directly instead, the same way test_parabolic_stationary_state's
    # own verification does.
    captured_output_dir = {}
    original_rmtree = shutil.rmtree

    def capture_then_skip_rmtree(path, *args, **kwargs):
        captured_output_dir["path"] = path

    shutil.rmtree = capture_then_skip_rmtree
    try:
        result = _process.run_continuation(
            _sine_reaction_func, _sine_reaction_stpnt, _settings(),
            icu=[1, _capi.WAVE_TRAIN_WAVELENGTH_PARAMETER_INDEX_1_BASED],
        )
        fort8_path = pathlib.Path(captured_output_dir["path"]) / "fort.8"
        profiles_by_label, all_parameters_by_label = _parsing.parse_fort8_periodic_orbits(fort8_path)
    finally:
        shutil.rmtree = original_rmtree
        shutil.rmtree(captured_output_dir["path"])

    assert len(result.branches[0].points) > 1
    assert len(profiles_by_label) >= 1

    for label, profile in profiles_by_label.items():
        growth_rate = all_parameters_by_label[label][0]
        wavelength = all_parameters_by_label[label][
            _capi.WAVE_TRAIN_WAVELENGTH_PARAMETER_INDEX_1_BASED - 1
        ]
        assert len(profile.state) > 20
        for normalized_position, state in zip(profile.normalized_time, profile.state):
            x = wavelength * normalized_position
            expected_u, expected_v = _exact_profile(x, growth_rate)
            assert math.isclose(state[0], expected_u, abs_tol=1e-6)
            assert math.isclose(state[1], expected_v, abs_tol=1e-6)
