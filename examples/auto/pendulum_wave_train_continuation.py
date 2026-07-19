"""Continuing a periodic (standing) wave train of a parabolic PDE, with
bifpy's Auto Python API (bifpy.auto).

This is a supplementary example - not a port of a specific Auto-07p
demo (see examples/auto/README.md for the full demo correspondence
table) - the first bifpy example for IPS_PARABOLIC_WAVE_TRAIN,
Auto-07p's problem type for continuing genuine, non-constant periodic
solutions of a parabolic PDE's own associated wave ODE.

Unlike parabolic_wave_equilibrium_continuation.py's own problem type
(IPS_PARABOLIC_WAVES, which only ever continues *constant* solutions),
and bistable_front_continuation.py's own (IPS_PARABOLIC_STATIONARY_STATE,
a non-constant but non-repeating profile over a finite domain), this
problem type computes a genuinely periodic spatial profile - one that
repeats every "wavelength" - reusing, confirmed by reading Auto-07p's
own source directly, bifpy's existing periodic-orbit machinery
*verbatim*: the same periodicity boundary condition, phase condition
and starting-point convention periodic_orbit_continuation.py's own
IPS_PERIODIC_ORBIT already uses, just applied to the wave ODE
u_x = v, D*v_x = -(c*v + f(u)) (the same one
parabolic_wave_equilibrium_continuation.py's own docstring derives)
rather than the model's own equation of motion directly.

The reaction here, unrelated to bifpy, is f(u) = lambda*sin(u) - with
wave speed c = 0 (a standing wave train, not a travelling one), the
governing equation D*u_xx + lambda*sin(u) = 0 is exactly the classic
pendulum equation (after rescaling x by sqrt(lambda/D)), whose
periodic (libration) solutions have a well-known exact closed form in
terms of the Jacobi elliptic function sn:

    u(x) = 2*arcsin(k*sn(sqrt(lambda/D)*x, k))

with exact wavelength L = sqrt(D/lambda) * 4*K(k), K the complete
elliptic integral of the first kind (see scipy.special.ellipj/ellipk)
- used below both to seed bifpy's own starting guess and to check its
computed profile against, point for point.

Run this example with:

    source .venv/bin/activate
    python examples/auto/pendulum_wave_train_continuation.py
"""

import math

from scipy.special import ellipj, ellipk

from bifpy import auto

_DIFFUSION_COEFFICIENT = 1.0
_ELLIPTIC_MODULUS = 0.6
_INITIAL_GROWTH_RATE = 1.0


def exact_profile(x, growth_rate):
    """This model's own closed-form standing wave train (derived in
    this module's own docstring), evaluated at position x for the
    given growth rate.
    """
    argument = math.sqrt(growth_rate / _DIFFUSION_COEFFICIENT) * x
    sn, cn, dn, _ = ellipj(argument, _ELLIPTIC_MODULUS ** 2)
    u = 2 * math.asin(_ELLIPTIC_MODULUS * sn)
    v = (
        2 * _ELLIPTIC_MODULUS * cn * dn / math.sqrt(1 - _ELLIPTIC_MODULUS ** 2 * sn ** 2)
        * math.sqrt(growth_rate / _DIFFUSION_COEFFICIENT)
    )
    return u, v


def exact_wavelength(growth_rate):
    """This model's own closed-form exact spatial period, for the
    given growth rate.
    """
    return math.sqrt(_DIFFUSION_COEFFICIENT / growth_rate) * 4 * ellipk(_ELLIPTIC_MODULUS ** 2)


def sine_reaction(state, parameters):
    """The reaction term f(u) = lambda*sin(u) alone - func for this
    problem type returns just this, the same way it would for a plain
    equilibrium continuation; Auto-07p builds the full wave ODE around
    it internally, and continues its own periodic solutions.
    """
    u = state[0]
    growth_rate = parameters[0]
    return [growth_rate * math.sin(u)]


def starting_point(state, parameters, normalized_time):
    """Sets bifpy's starting guess for the wave train: the exact
    closed-form profile itself, sampled at normalized_time's own
    position along one full wavelength - called once per point of the
    mesh, the same way periodic_orbit_continuation.py's own
    starting_point is.
    """
    parameters[0] = _INITIAL_GROWTH_RATE
    parameters[auto.WAVE_SPEED_PARAMETER_INDEX_1_BASED - 1] = 0.0  # standing, not travelling
    parameters[auto.WAVE_DIFFUSION_COEFFICIENT_START_INDEX_1_BASED - 1] = _DIFFUSION_COEFFICIENT
    wavelength = exact_wavelength(_INITIAL_GROWTH_RATE)
    parameters[auto.WAVE_TRAIN_WAVELENGTH_PARAMETER_INDEX_1_BASED - 1] = wavelength
    x = wavelength * normalized_time
    state[0], state[1] = exact_profile(x, _INITIAL_GROWTH_RATE)


def main():
    settings = dict(
        ips=auto.IPS_PARABOLIC_WAVE_TRAIN,  # continuing a periodic wave train
        ndim=1,                    # one state variable: u
        nicu=2,                    # continuing in two parameters: the growth rate and the wavelength
        npar=auto.WAVE_DIFFUSION_COEFFICIENT_START_INDEX_1_BASED,  # must fit the diffusion coefficient's own slot
        nbc=0, nint=0,             # Auto-07p works these out itself for this problem type
        nmx=3,                     # this example only converges the starting wave train; see docs/TODO.md
        ntst=30, ncol=4, iad=3,    # mesh: 30 intervals, 4 collocation points each, re-adapted every 3 steps
        ilp=0,                     # folds are not exercised by this example
        isp=0,                     # nor other special points
        iads=1,                    # let Auto-07p adapt its step size automatically
        itmx=8, itnw=7, nwtn=3,    # Auto-07p's own Newton-iteration tuning constants
        jac=0,                     # let Auto-07p compute the equations' Jacobian itself
        ds=0.05,                   # initial step size along the branch
        dsmin=0.001, dsmax=0.1,    # allowed range for the (adapted) step size
        rl0=-1e300, rl1=1e300,     # no bound on either free parameter
        a0=-1e300, a1=1e300,       # no bound on the solution measure
        epsl=1e-7, epsu=1e-7, epss=1e-5,  # convergence tolerances
    )

    icu = [1, auto.WAVE_TRAIN_WAVELENGTH_PARAMETER_INDEX_1_BASED]
    result = auto.run_continuation(sine_reaction, starting_point, settings, icu=icu)

    points = result.branches[0].points
    print(f"Computed {len(points)} points along the wave train's own family.")

    labeled_point = next(p for p in points if p.periodic_orbit is not None)
    profile = labeled_point.periodic_orbit
    growth_rate = labeled_point.parameters[0]
    wavelength = profile.period

    print(
        f"Labeled wave train at growth rate = {growth_rate:.6f}, "
        f"wavelength = {wavelength:.6f} ({len(profile.state)} sampled points):"
    )
    print()
    print(f"{'x':>10}  {'u (bifpy)':>12}  {'u (exact)':>12}  {'v (bifpy)':>12}  {'v (exact)':>12}")
    for normalized_position, state in list(zip(profile.normalized_time, profile.state))[::15]:
        x = wavelength * normalized_position
        exact_u, exact_v = exact_profile(x, growth_rate)
        print(f"{x:10.4f}  {state[0]:12.6f}  {exact_u:12.6f}  {state[1]:12.6f}  {exact_v:12.6f}")


if __name__ == "__main__":
    main()
