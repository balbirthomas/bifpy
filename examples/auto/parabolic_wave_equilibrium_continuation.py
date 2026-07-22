"""Continuing a spatially-homogeneous solution of a parabolic PDE's own
associated travelling-wave ODE, with bifpy's Auto Python API
(bifpy.auto).

This is a supplementary example - not a port of a specific Auto-07p
demo (see examples/auto/README.md for the full demo correspondence
table; the closest real demo is "bru", the spatially-extended
Brusselator - see brusselator_hopf_locus_continuation.py's own
docstring for the plain-ODE version of that same reaction) - the first
bifpy example for IPS_PARABOLIC_WAVES, Auto-07p's problem type for
continuing spatially-homogeneous solutions of a reaction-diffusion
equation, for the purpose of finding bifurcations to genuine
travelling waves.

A parabolic (reaction-diffusion) PDE, u_t = D*u_xx + f(u), has a
family of travelling-wave solutions u(x, t) = U(x - c*t) exactly when
U solves the associated ordinary differential equation
D*U'' + c*U' + f(U) = 0 - Auto-07p builds this ODE automatically from
just f (func, unchanged - the same equation-of-motion callback every
problem type uses) and continues its own spatially-homogeneous
solutions (constant U, i.e. U' = 0 and f(U) = 0 - exactly the
reaction's own equilibria) as a problem parameter varies, reporting
the eigenvalues of this wave ODE's own linearization at each one -
this is what a Hopf-type bifurcation of the wave ODE marks: a point
where a genuine, non-constant (periodic in x - c*t) travelling wave
train bifurcates off. Finding the wave train profile itself is a
different problem type (IPS=12, not yet implemented by bifpy).

The reaction here, unrelated to bifpy, is simple exponential decay,
f(u) = -r*u (a model of a substance that decays at rate r, with no
other dynamics) - deliberately linear, so that the wave ODE's own
Jacobian at the trivial equilibrium u=0 - and hence its exact
eigenvalues - can be worked out by hand and checked directly:

    lambda**2 + (c/D)*lambda - r/D = 0

used below both to confirm bifpy's own reported eigenvalues exactly,
and to show how they change as r is continued.

Run this example with:

    source .venv/bin/activate
    python examples/auto/parabolic_wave_equilibrium_continuation.py
"""

import cmath

from bifpy import auto

_WAVE_SPEED = 1.0
_DIFFUSION_COEFFICIENT = 1.0


def decay_reaction(state, parameters):
    """The reaction term f(u) = -r*u alone - func for this problem
    type returns just this, the same way it would for a plain
    equilibrium continuation; Auto-07p builds the full travelling-wave
    ODE, D*U'' + c*U' + f(U) = 0, around it internally.
    """
    u = state[0]
    r = parameters[0]
    return [-r * u]


def starting_point(state, parameters, normalized_time):
    """Sets bifpy's starting point: the trivial equilibrium u = 0
    (which solves f(u) = 0 for every r), at r = 0.1, together with the
    wave's own fixed speed and diffusion coefficient.

    state is twice func's own length for this problem type - Auto-07p
    internally works with the wave ODE's own extended state (u, and
    its derivative with respect to x - c*t) - see this module's own
    docstring and bifpy.auto._worker's own docstring for exactly why. Both
    halves are 0 here, matching the trivial equilibrium (u, u') = (0, 0).
    """
    parameters[0] = 0.1
    parameters[auto.WAVE_SPEED_INDEX - 1] = _WAVE_SPEED
    parameters[auto.WAVE_DIFFUSION_COEFFICIENT_INDEX - 1] = _DIFFUSION_COEFFICIENT
    state[0] = 0.0
    state[1] = 0.0


def exact_eigenvalues(r):
    """The wave ODE's own exact eigenvalues at the trivial equilibrium
    (derived in this module's own docstring), for growth/decay rate r.
    """
    c_over_d = _WAVE_SPEED / _DIFFUSION_COEFFICIENT
    discriminant = c_over_d ** 2 + 4 * r / _DIFFUSION_COEFFICIENT
    root = cmath.sqrt(discriminant)
    return (-c_over_d + root) / 2, (-c_over_d - root) / 2


def main():
    settings = dict(
        ips=auto.IPS_PARABOLIC_WAVES,  # continuing spatially-homogeneous solutions of a parabolic PDE's wave ODE
        ndim=1,                    # one state variable: u
        nicu=1,                    # continuing in one parameter: r
        npar=auto.WAVE_DIFFUSION_COEFFICIENT_INDEX,  # must fit the diffusion coefficient's own slot
        nbc=0, nint=0,             # unused for this problem type
        nmx=30,                    # stop after at most 30 computed points
        ntst=20, ncol=4, iad=3,    # unused for this problem type; Auto-07p's own defaults
        ilp=0,                     # folds are not exercised by this example
        isp=2,                     # detect every kind of special point Auto-07p knows about, including Hopf-type bifurcations of the wave ODE
        mxbf=10,                   # max branch points to auto-trace from a branch point; positive traces mxbf in both directions, negative traces abs(mxbf) in one
        iads=1,                    # let Auto-07p adapt its step size automatically
        itmx=8, itnw=5, nwtn=3,    # Auto-07p's own Newton-iteration tuning constants
        jac=0,                     # let Auto-07p compute the equations' Jacobian itself
        ds=0.05,                   # initial step size along the branch
        dsmin=0.001, dsmax=0.2,    # allowed range for the (adapted) step size
        rl0=-1e300, rl1=1e300,     # no bound on r - rely on nmx to stop
        a0=-1e300, a1=1e300,       # no bound on the solution measure
        epsl=1e-7, epsu=1e-7, epss=1e-5,  # convergence tolerances
        iid=2,                     # write regular diagnostic output to fort.9 - this is what populates point.eigenvalues below
        iplt=0,                    # report the L2-norm as the solution measure (Auto-07p's own default)
    )

    result = auto.run(decay_reaction, starting_point, settings, icu=[1])

    points = result.branches[0].points
    print(f"Computed {len(points)} points along the trivial branch:")
    print()
    print(f"{'r':>8}  {'eigenvalues (bifpy)':<32}  {'eigenvalues (exact)':<32}")
    for point in points[::3]:
        r = point.parameters[0]
        exact = exact_eigenvalues(r)
        actual = ", ".join(f"{v.real:+.4f}{v.imag:+.4f}j" for v in point.eigenvalues)
        expected = ", ".join(f"{v.real:+.4f}{v.imag:+.4f}j" for v in exact)
        print(f"{r:8.4f}  {actual:<32}  {expected:<32}")

    print()
    print(
        "One eigenvalue always has a negative real part and the other "
        "a positive one here (r > 0 throughout this branch), so the "
        "wave ODE's trivial equilibrium is always a saddle - bifpy "
        "was never told the closed-form eigenvalue formula above, "
        "only the reaction term f(u) = -r*u itself."
    )


if __name__ == "__main__":
    main()
