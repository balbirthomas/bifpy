"""End-to-end test of parabolic time evolution (Auto-07p's
IPS_PARABOLIC_TIME_EVOLUTION_PERIODIC and IPS_PARABOLIC_TIME_EVOLUTION,
its IPS=14 and IPS=16) - the fourth and fifth parabolic-PDE sub-modes
bifpy supports, after IPS_PARABOLIC_WAVES, IPS_PARABOLIC_STATIONARY_STATE
and IPS_PARABOLIC_WAVE_TRAIN.

Unlike every other parabolic-PDE sub-mode (which all continue some
kind of *stationary* structure of the wave ODE - a constant solution,
a standing front, a standing wave train), this pair of sub-modes
marches the *full* PDE, u_t = D*u_xx + f(u), forward in time directly -
combining implicit Euler in time (the same discretisation
IPS_TIME_INTEGRATION itself uses, confirmed by reading FNPE directly:
it reads PAR(ICP(1)) as the current time and PAR(12) as the previous
time, forming (U-UOLD)/DT exactly the way FNTI does) with orthogonal
collocation in space (the same machinery every other AUTOBV-based
problem type this session has used). Auto-07p's own manual carries the
same caveat implicit Euler always does: only first-order accurate, so
results should be interpreted with that in mind - the tolerances below
are chosen accordingly, not tightened to machine precision.

IPS=14 imposes periodic boundary conditions internally (BCPS, the same
routine IPS_PARABOLIC_WAVE_TRAIN reuses - confirmed by reading
AUTOPE's own dispatch directly); IPS=16 uses a model's own bcnd
callback instead (BCNI, the same interface general boundary value
problems already use) - both tested here, against different exact
solutions of the same underlying heat equation, u_t = D*u_xx (f = 0),
chosen so each boundary condition is the natural one for its own
solution:

- IPS=14 (periodic): a single decaying cosine Fourier mode,
  u(x,t) = cos(2*pi*x/L) * exp(-D*(2*pi/L)**2*t), which already
  satisfies u(0,t) = u(L,t) for every t - the periodic condition BCPS
  imposes automatically.
- IPS=16 (user-supplied bcnd): a single decaying sine mode,
  u(x,t) = sin(pi*x/L) * exp(-D*(pi/L)**2*t), which vanishes at both
  x=0 and x=L for every t - imposed explicitly via bcnd, exercising
  that callback for a genuinely different boundary condition than any
  other example uses it for.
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
    k = _cosine_wavenumber()
    decay = math.exp(-_DIFFUSION_COEFFICIENT * k ** 2 * t)
    return math.cos(k * x) * decay, -k * math.sin(k * x) * decay


def _cosine_mode_stpnt(state, parameters, normalized_time):
    parameters[_capi.TIME_PARAMETER_INDEX_1_BASED - 1] = 0.0
    parameters[_capi.PARABOLIC_PREVIOUS_TIME_PARAMETER_INDEX_1_BASED - 1] = 0.0
    parameters[_capi.PARABOLIC_DOMAIN_LENGTH_PARAMETER_INDEX_1_BASED - 1] = _DOMAIN_LENGTH
    parameters[_capi.WAVE_DIFFUSION_COEFFICIENT_START_INDEX_1_BASED - 1] = _DIFFUSION_COEFFICIENT
    x = _DOMAIN_LENGTH * normalized_time
    state[0], state[1] = _exact_cosine_mode(x, 0.0)


def _periodic_settings():
    return dict(
        ips=_capi.IPS_PARABOLIC_TIME_EVOLUTION_PERIODIC,
        ndim=1, nicu=1, npar=_capi.WAVE_DIFFUSION_COEFFICIENT_START_INDEX_1_BASED,
        nbc=0, nint=0, nmx=20,
        ntst=30, ncol=4, iad=3,
        ilp=0, isp=0, iads=1, itmx=8, itnw=7, nwtn=3, jac=0,
        ds=0.002, dsmin=0.0001, dsmax=0.01,
        rl0=-1e300, rl1=1e300, a0=-1e300, a1=1e300,
        epsl=1e-7, epsu=1e-7, epss=1e-5,
        iid=0, iplt=0,
    )


def test_periodic_time_evolution_matches_cosine_mode_decay():
    result = _process.run_continuation(
        _cosine_mode_func, _cosine_mode_stpnt, _periodic_settings(),
        icu=[_capi.TIME_PARAMETER_INDEX_1_BASED],
    )
    points = result.branches[0].points
    assert len(points) > 10

    times = [point.parameters[0] for point in points]
    assert all(b > a for a, b in zip(times, times[1:]))

    max_error = 0.0
    for point in points:
        t = point.parameters[0]
        expected_u, _ = _exact_cosine_mode(0.0, t)
        max_error = max(max_error, abs(point.state[0] - expected_u))
    # loose, deliberately: implicit Euler is only first-order accurate
    assert max_error < 1e-2


def _sine_mode_func(state, parameters):
    return [0.0]


def _sine_wavenumber():
    return math.pi / _DOMAIN_LENGTH


def _exact_sine_mode(x, t):
    k = _sine_wavenumber()
    decay = math.exp(-_DIFFUSION_COEFFICIENT * k ** 2 * t)
    return math.sin(k * x) * decay, k * math.cos(k * x) * decay


def _sine_mode_stpnt(state, parameters, normalized_time):
    parameters[_capi.TIME_PARAMETER_INDEX_1_BASED - 1] = 0.0
    parameters[_capi.PARABOLIC_PREVIOUS_TIME_PARAMETER_INDEX_1_BASED - 1] = 0.0
    parameters[_capi.PARABOLIC_DOMAIN_LENGTH_PARAMETER_INDEX_1_BASED - 1] = _DOMAIN_LENGTH
    parameters[_capi.WAVE_DIFFUSION_COEFFICIENT_START_INDEX_1_BASED - 1] = _DIFFUSION_COEFFICIENT
    x = _DOMAIN_LENGTH * normalized_time
    state[0], state[1] = _exact_sine_mode(x, 0.0)


def _sine_mode_bcnd(state_at_left, state_at_right, parameters):
    # u = 0 at both ends of the domain, for every t - the sine mode's
    # own exact boundary behaviour, imposed explicitly here rather
    # than relying on IPS=14's own internal periodicity condition.
    return [state_at_left[0], state_at_right[0]]


def _user_bc_settings():
    settings = _periodic_settings()
    settings["ips"] = _capi.IPS_PARABOLIC_TIME_EVOLUTION
    settings["nbc"] = 2
    return settings


def test_user_supplied_bc_time_evolution_matches_sine_mode_decay():
    result = _process.run_continuation(
        _sine_mode_func, _sine_mode_stpnt, _user_bc_settings(),
        icu=[_capi.TIME_PARAMETER_INDEX_1_BASED],
        bcnd=_sine_mode_bcnd,
    )
    points = result.branches[0].points
    assert len(points) > 10

    times = [point.parameters[0] for point in points]
    assert all(b > a for a, b in zip(times, times[1:]))

    # unlike the periodic case above, x=0 is fixed at exactly 0 by
    # this model's own boundary condition, so checking against it
    # would be trivially uninformative - bifpy's own reported state
    # here is at the domain's own midpoint instead (confirmed
    # empirically, not assumed), where the sine mode's amplitude is
    # actually meaningful
    max_error = 0.0
    for point in points:
        t = point.parameters[0]
        expected_u, _ = _exact_sine_mode(_DOMAIN_LENGTH / 2, t)
        max_error = max(max_error, abs(point.state[0] - expected_u))
    assert max_error < 1e-2
