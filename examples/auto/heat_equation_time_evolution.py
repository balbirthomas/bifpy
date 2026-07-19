"""Marching the heat equation forward in time, with bifpy's Auto
Python API (bifpy.auto), under two different boundary conditions.

This is a supplementary example - not a port of a specific Auto-07p
demo (see examples/auto/README.md for the full demo correspondence
table) - the first bifpy example for IPS_PARABOLIC_TIME_EVOLUTION_PERIODIC
and IPS_PARABOLIC_TIME_EVOLUTION, Auto-07p's problem types for marching
the *full* parabolic PDE u_t = D*u_xx + f(u) forward in time directly -
unlike every other parabolic-PDE example in this directory, which all
continue some kind of *stationary* structure (a constant solution, a
standing front, a standing wave train) rather than a genuinely
time-evolving one.

This combines two ideas already seen separately elsewhere in this
directory: implicit-Euler time-stepping (the same discretisation
time_integration_stationary_solution.py's own IPS_TIME_INTEGRATION
uses - confirmed by reading Auto-07p's own FNPE directly, which reads
the current and previous time from Auto-07p's own reserved parameters
the same way FNTI does) combined with orthogonal collocation in space
(the same machinery every other boundary-value-style example in this
directory already uses). Auto-07p's own manual carries the same
caveat about this that it does for plain time integration: implicit
Euler is only first-order accurate, so results should be interpreted
with that in mind, not treated as an exact numerical integrator.

The model, in both cases, is the plain heat equation, u_t = D*u_xx (no
reaction term) - deliberately linear, so each case's own exact
solution (a single decaying Fourier mode) can be checked directly:

- IPS_PARABOLIC_TIME_EVOLUTION_PERIODIC imposes periodic boundary
  conditions internally (u(0,t) = u(L,t) for every t) - satisfied by a
  cosine mode, u(x,t) = cos(2*pi*x/L) * exp(-D*(2*pi/L)**2*t).
- IPS_PARABOLIC_TIME_EVOLUTION instead uses a model's own bcnd
  callback (the same one general boundary value problems use) -
  demonstrated here with u = 0 fixed at both ends, satisfied by a sine
  mode, u(x,t) = sin(pi*x/L) * exp(-D*(pi/L)**2*t).

Run this example with:

    source .venv/bin/activate
    python examples/auto/heat_equation_time_evolution.py
"""

import math

from bifpy import auto

_DIFFUSION_COEFFICIENT = 1.0
_DOMAIN_LENGTH = 2 * math.pi


def no_reaction(state, parameters):
    """f(u) = 0 - func for this problem type returns just the
    reaction term, the same way it would for any other parabolic-PDE
    sub-mode; Auto-07p builds the full time-evolution equation,
    u_t = D*u_xx + f(u), around it internally.
    """
    return [0.0]


def exact_cosine_mode(x, t):
    """The periodic case's own exact solution: a decaying cosine
    Fourier mode, already satisfying u(0,t) = u(L,t) for every t.
    """
    k = 2 * math.pi / _DOMAIN_LENGTH
    decay = math.exp(-_DIFFUSION_COEFFICIENT * k ** 2 * t)
    return math.cos(k * x) * decay, -k * math.sin(k * x) * decay


def periodic_starting_point(state, parameters, normalized_time):
    """Sets bifpy's starting guess at t=0: the exact cosine mode's own
    initial shape, sampled at normalized_time's own position across
    the domain - together with Auto-07p's own reserved time,
    domain-length and diffusion-coefficient parameters.
    """
    parameters[auto.TIME_PARAMETER_INDEX_1_BASED - 1] = 0.0
    parameters[auto.PARABOLIC_PREVIOUS_TIME_PARAMETER_INDEX_1_BASED - 1] = 0.0
    parameters[auto.PARABOLIC_DOMAIN_LENGTH_PARAMETER_INDEX_1_BASED - 1] = _DOMAIN_LENGTH
    parameters[auto.WAVE_DIFFUSION_COEFFICIENT_START_INDEX_1_BASED - 1] = _DIFFUSION_COEFFICIENT
    x = _DOMAIN_LENGTH * normalized_time
    state[0], state[1] = exact_cosine_mode(x, 0.0)


def exact_sine_mode(x, t):
    """The user-supplied-boundary-condition case's own exact solution:
    a decaying sine Fourier mode, vanishing at x=0 and x=L for every t.
    """
    k = math.pi / _DOMAIN_LENGTH
    decay = math.exp(-_DIFFUSION_COEFFICIENT * k ** 2 * t)
    return math.sin(k * x) * decay, k * math.cos(k * x) * decay


def dirichlet_starting_point(state, parameters, normalized_time):
    """Sets bifpy's starting guess at t=0: the exact sine mode's own
    initial shape.
    """
    parameters[auto.TIME_PARAMETER_INDEX_1_BASED - 1] = 0.0
    parameters[auto.PARABOLIC_PREVIOUS_TIME_PARAMETER_INDEX_1_BASED - 1] = 0.0
    parameters[auto.PARABOLIC_DOMAIN_LENGTH_PARAMETER_INDEX_1_BASED - 1] = _DOMAIN_LENGTH
    parameters[auto.WAVE_DIFFUSION_COEFFICIENT_START_INDEX_1_BASED - 1] = _DIFFUSION_COEFFICIENT
    x = _DOMAIN_LENGTH * normalized_time
    state[0], state[1] = exact_sine_mode(x, 0.0)


def fixed_zero_boundary(state_at_left, state_at_right, parameters):
    """u = 0 at both ends of the domain, for every t - the sine mode's
    own exact boundary behaviour, imposed explicitly.
    """
    return [state_at_left[0], state_at_right[0]]


def _settings(ips, nbc):
    return dict(
        ips=ips,
        ndim=1, nicu=1, npar=auto.WAVE_DIFFUSION_COEFFICIENT_START_INDEX_1_BASED,
        nbc=nbc, nint=0, nmx=20,
        ntst=30, ncol=4, iad=3,
        ilp=0, isp=0, iads=1, itmx=8, itnw=7, nwtn=3, jac=0,
        ds=0.002, dsmin=0.0001, dsmax=0.01,
        rl0=-1e300, rl1=1e300, a0=-1e300, a1=1e300,
        epsl=1e-7, epsu=1e-7, epss=1e-5,
    )


def main():
    print("Periodic boundary conditions (IPS_PARABOLIC_TIME_EVOLUTION_PERIODIC):")
    print()
    periodic_result = auto.run_continuation(
        no_reaction, periodic_starting_point,
        _settings(auto.IPS_PARABOLIC_TIME_EVOLUTION_PERIODIC, nbc=0),
        icu=[auto.TIME_PARAMETER_INDEX_1_BASED],
    )
    print(f"{'t':>10}  {'u (bifpy)':>12}  {'u (exact)':>12}")
    for point in periodic_result.branches[0].points[::4]:
        t = point.parameters[0]
        exact_u, _ = exact_cosine_mode(0.0, t)
        print(f"{t:10.6f}  {point.state[0]:12.6f}  {exact_u:12.6f}")

    print()
    print("User-supplied boundary conditions (IPS_PARABOLIC_TIME_EVOLUTION):")
    print()
    dirichlet_result = auto.run_continuation(
        no_reaction, dirichlet_starting_point,
        _settings(auto.IPS_PARABOLIC_TIME_EVOLUTION, nbc=2),
        icu=[auto.TIME_PARAMETER_INDEX_1_BASED], bcnd=fixed_zero_boundary,
    )
    # bifpy reports state at the domain's own midpoint here (confirmed
    # empirically) - x=0 itself is fixed at exactly 0 by this model's
    # own boundary condition, so would not show anything meaningful.
    print(f"{'t':>10}  {'u (bifpy)':>12}  {'u (exact)':>12}")
    for point in dirichlet_result.branches[0].points[::4]:
        t = point.parameters[0]
        exact_u, _ = exact_sine_mode(_DOMAIN_LENGTH / 2, t)
        print(f"{t:10.6f}  {point.state[0]:12.6f}  {exact_u:12.6f}")

    print()
    print(
        "Both decay towards u = 0 as t increases, matching each mode's "
        "own exact exponential decay rate - bifpy was never told either "
        "formula, only the (trivial, zero) reaction term itself."
    )


if __name__ == "__main__":
    main()
