"""Continuing a stationary front connecting two states of a bistable
reaction-diffusion equation, with bifpy's Auto Python API
(bifpy.auto).

This is a supplementary example - not a port of a specific Auto-07p
demo (see examples/auto/README.md for the full demo correspondence
table) - the first bifpy example for IPS_PARABOLIC_STATIONARY_STATE,
Auto-07p's problem type for continuing stationary (time-independent,
non-travelling) spatial profiles of a reaction-diffusion equation,
u_t = D*u_xx + f(u), directly: D*u_xx + f(u) = 0.

Unlike parabolic_wave_equilibrium_continuation.py's own problem type
(IPS_PARABOLIC_WAVES, which only ever continues *constant* solutions,
to find where a genuine non-constant wave bifurcates off), this
problem type computes the non-constant spatial profile itself, over a
finite domain [0, L] - conceptually the same kind of problem
bratu_equation_fold_continuation.py's own general boundary value
problem is, with one addition: the domain's own length L is itself a
quantity bifpy continues (Auto-07p's reserved parameter 11 - see
bifpy.auto.PARABOLIC_DOMAIN_LENGTH_INDEX), not fixed
in advance.

The reaction, f(u) = u(1-u)(u-a) with a = 1/2 specifically, is the
classic bistable (Nagumo) equation - u = 0 and u = 1 are both stable
states, and a = 1/2 is the one value at which a *standing* front (no
net motion) connecting them exists, rather than one that travels at
some nonzero speed: multiplying D*u'' + f(u) = 0 by u' and integrating
gives the energy identity (D/2)*(u')**2 + F(u) = const, and a front
connecting the two equilibria u=0/u=1 - both places u'=0 - requires
F(0) = F(1), which solving for this particular f gives exactly
a = 1/2. Solving that same energy identity with a sech**2 ansatz gives
the exact profile:

    u(x) = 1 / (1 + exp(-(x - L/2) / sqrt(2*D)))

used below both as bifpy's own starting guess and, evaluated at the
domain's own two ends x=0 and x=L (not at the idealised limits 0 and 1
a front only truly reaches as x approaches +/- infinity), as the exact
boundary conditions bcnd imposes - this makes the formula above an
exact solution of the discretised problem at any domain length L, not
merely a good approximation for a sufficiently long one, so bifpy's
own computed profile can be checked against it directly, point for
point, the same standard every other example in this directory holds
its own model to.

Run this example with:

    source .venv/bin/activate
    python examples/auto/bistable_front_continuation.py
"""

import math

from bifpy import auto

_BISTABILITY_PARAMETER = 0.5
_DIFFUSION_COEFFICIENT = 1.0
_TRANSITION_WIDTH = math.sqrt(2 * _DIFFUSION_COEFFICIENT)
_INITIAL_DOMAIN_LENGTH = 10.0


def exact_profile(xi):
    """This model's own closed-form standing front (derived in this
    module's own docstring), evaluated at position xi relative to the
    front's own centre - used to seed bifpy's starting guess and to
    impose exact boundary conditions at any domain length.
    """
    u = 1.0 / (1.0 + math.exp(-xi / _TRANSITION_WIDTH))
    v = (1.0 / _TRANSITION_WIDTH) * u * (1 - u)
    return u, v


def bistable_reaction(state, parameters):
    """The bistable (Nagumo) reaction term f(u) = u(1-u)(u-a), with
    a = 1/2 fixed - func for this problem type returns just this, the
    same way it would for a plain equilibrium continuation; Auto-07p
    builds the full stationary-state equation, D*u_xx + f(u) = 0,
    around it internally.
    """
    u = state[0]
    return [u * (1 - u) * (u - _BISTABILITY_PARAMETER)]


def starting_point(state, parameters, normalized_time):
    """Sets bifpy's starting guess for the front: the exact closed-form
    profile itself, centred in a domain of length 10, sampled at
    normalized_time's own position along it - called once per point of
    the mesh, the same way periodic_orbit_continuation.py's own
    starting_point is.
    """
    parameters[auto.PARABOLIC_DOMAIN_LENGTH_INDEX - 1] = _INITIAL_DOMAIN_LENGTH
    parameters[auto.WAVE_DIFFUSION_COEFFICIENT_INDEX - 1] = _DIFFUSION_COEFFICIENT
    x = _INITIAL_DOMAIN_LENGTH * normalized_time
    state[0], state[1] = exact_profile(x - _INITIAL_DOMAIN_LENGTH / 2)


def boundary_conditions(state_at_left, state_at_right, parameters):
    """The two boundary conditions: u matches the exact closed-form
    profile's own value at each end of the (possibly since continued,
    hence read from parameters rather than assumed fixed) domain -
    not the idealised limits 0 and 1 a front only reaches at infinity.
    """
    domain_length = parameters[auto.PARABOLIC_DOMAIN_LENGTH_INDEX - 1]
    left_u, _ = exact_profile(0 - domain_length / 2)
    right_u, _ = exact_profile(domain_length - domain_length / 2)
    return [state_at_left[0] - left_u, state_at_right[0] - right_u]


def main():
    settings = dict(
        ips=auto.IPS_PARABOLIC_STATIONARY_STATE,  # continuing a stationary spatial profile
        ndim=1,                    # one state variable: u
        nicu=1,                    # continuing in one parameter: the domain's own length
        npar=auto.WAVE_DIFFUSION_COEFFICIENT_INDEX,  # must fit the diffusion coefficient's own slot
        nbc=2,                     # two boundary conditions: u at each end of the domain
        nint=0,                    # no integral constraints
        nmx=10,                    # stop after at most 10 computed points
        ntst=20, ncol=4, iad=3,    # mesh: 20 intervals, 4 collocation points each, re-adapted every 3 steps
        ilp=0,                     # folds are not exercised by this example
        isp=0,                     # nor other special points
        mxbf=10,                   # max branch points to auto-trace from a branch point; positive traces mxbf in both directions, negative traces abs(mxbf) in one
        iads=1,                    # let Auto-07p adapt its step size automatically
        itmx=8, itnw=7, nwtn=3,    # Auto-07p's own Newton-iteration tuning constants
        jac=0,                     # let Auto-07p compute the equations' Jacobian itself
        ds=0.5,                    # initial step size along the branch
        dsmin=0.01, dsmax=2.0,     # allowed range for the (adapted) step size
        rl0=-1e300, rl1=1e300,     # no bound on the domain length - rely on nmx to stop
        a0=-1e300, a1=1e300,       # no bound on the solution measure
        epsl=1e-7, epsu=1e-7, epss=1e-5,  # convergence tolerances
    )

    result = auto.run(
        bistable_reaction, starting_point, settings,
        icu=[auto.PARABOLIC_DOMAIN_LENGTH_INDEX],
        bcnd=boundary_conditions,
    )

    points = result.branches[0].points
    print(f"Computed {len(points)} points, growing the domain from length 10:")
    print()
    print(f"{'L':>10}  {'point type':<20}")
    for point in points:
        print(f"{point.parameters[0]:10.4f}  {point.point_type.name:<20}")

    print()
    final = points[-1]
    domain_length = final.parameters[0]
    right_u, _ = exact_profile(domain_length - domain_length / 2)
    print(
        f"At L = {domain_length:.4f}, u should reach {right_u:.6f} at the "
        f"domain's right-hand end (exact closed form) - bifpy was never "
        f"told this formula, only the reaction term f(u) itself."
    )


if __name__ == "__main__":
    main()
