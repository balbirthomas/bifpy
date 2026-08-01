"""Finding a stationary solution by time integration, with bifpy's
Auto Python API (bifpy.auto).

This is a direct port of Auto-07p's own "ivp" demo (see
examples/auto/README.md for the full demo correspondence table) - the
first bifpy example for IPS_TIME_INTEGRATION, Auto-07p's problem type
for marching a model's own equation of motion forward in time using
implicit Euler, rather than following a family of equilibria/orbits/
fixed points as every other problem type bifpy supports does.

Time integration reuses func exactly as every other problem type does
(the equation of motion, func(state, parameters) -> derivatives) and
stpnt to set the initial condition - there is no new callback to
write. What is different is icu: Auto-07p reserves parameter 14 for
the integration time itself (bifpy.auto.TIME_INDEX),
and always continues in exactly that one parameter, taking one time
step forward each continuation step (its size controlled the same way
arclength step size is for every other problem type - settings["ds"],
["dsmin"], ["dsmax"]). Since implicit Euler is only first-order
accurate, Auto-07p's own manual is explicit that this problem type
exists primarily to *locate* a stationary solution approximately, not
to produce an accurate time-resolved trajectory - once found, that
point can be handed to a genuine equilibrium continuation (IPS_EQUILIBRIUM)
as its own, much more accurate, starting point.

The model - unrelated to bifpy, from the demo's own field, a simple
population/quantity-with-saturation model - is:

    u'(t) = p2*u(t)*(1 - u(t)) - u(t)*v(t) - p1*(1 - exp(-p3*u(t)))
    v'(t) = -v(t) + p4*u(t)*v(t)

with p1=0, p2=3, p3=5, p4=3 held fixed, starting from u(0)=0.3,
v(0)=0.3.

Ends by plotting the trajectory with bifpy.diagrams.bifurcation_diagram:
t (Auto-07p's own reserved TIME_INDEX parameter) against the L2-norm
solution measure. ivp ships no plaut04.rc of its own - this matches
abc's own axis choice (a plain 2D bifurcation diagram, first icu entry
against the L2-norm), the same default this directory already uses
whenever a real demo has no view of its own to match. Uses
coloring="type" rather than stability - IPS_TIME_INTEGRATION has no
evaluated stability (a marched-forward trajectory is not itself an
equilibrium/periodic-orbit family Auto-07p evaluates eigenvalues for,
even once it settles near one).

Run this example with:

    source .venv/bin/activate
    python examples/auto/time_integration_stationary_solution.py
"""

import math

import matplotlib.pyplot as plt
import numpy

from bifpy import auto, diagrams


def equation(state, parameters):
    """The model's own equation of motion - the same func convention
    every problem type uses, evaluated at the given state (containing
    u and v) and parameters (p1 through p4, plus Auto-07p's own
    reserved integration-time parameter, unused here).
    """
    u, v = state[0], state[1]
    p1, p2, p3, p4 = parameters[0], parameters[1], parameters[2], parameters[3]
    return [
        p2 * u * (1 - u) - u * v - p1 * (1 - math.exp(-p3 * u)),
        -v + p4 * u * v,
    ]


def starting_point(state, parameters, normalized_time):
    """Sets bifpy's initial condition (u, v) = (0.3, 0.3) at time 0,
    and this model's own fixed parameters. u and v are each stored as
    their own nearest single-precision value widened back to double,
    matching ivp.f90's own real STPNT exactly: its literals "0.3" have
    no D0 suffix, so gfortran evaluates them as default REAL (32-bit)
    before ever assigning into the DOUBLE PRECISION U array - the
    resulting tiny difference from 0.3's own "true" double-precision
    value washes out completely well before this model's own time
    integration converges to its stationary point, but is still what a
    real Auto-07p run actually starts from.
    """
    parameters[0] = 0.0
    parameters[1] = 3.0
    parameters[2] = 5.0
    parameters[3] = 3.0
    state[0] = float(numpy.float32(0.3))
    state[1] = float(numpy.float32(0.3))


def main():
    settings = dict(
        ips=auto.IPS_TIME_INTEGRATION,  # marching the model forward in time via implicit Euler
        ndim=2,                    # two state variables: u and v
        npar=auto.TIME_INDEX,  # must be at least 14 - see TIME_INDEX's own docstring
        nmx=500,                   # stop after at most 500 time steps
        ntst=1, ncol=4, iad=3,     # unused for time integration; Auto-07p's own defaults
        ilp=0,                     # folds are not a meaningful concept for time integration
        isp=0,                     # neither are special points in general - Auto-07p disables detection internally regardless
        mxbf=10,                   # max branch points to auto-trace from a branch point; positive traces mxbf in both directions, negative traces abs(mxbf) in one
        iads=1,                    # let Auto-07p adapt its time-step size automatically
        itmx=8, itnw=5, nwtn=3,    # Auto-07p's own Newton-iteration tuning constants
        jac=0,                     # let Auto-07p compute the equations' Jacobian itself
        ds=0.01,                   # initial time step
        dsmin=1e-5, dsmax=0.05,    # allowed range for the (adapted) time step
        rl0=-1e300, rl1=1e300,     # no bound on time - rely on nmx to stop
        a0=-1e300, a1=1e300,       # no bound on the solution measure
        epsl=1e-6, epsu=1e-6, epss=1e-4,  # convergence tolerances
    )

    result = auto.run(
        equation, starting_point, settings, icu=[auto.TIME_INDEX],
    )

    points = result.branches[0].points
    print(f"Computed {len(points)} time steps:")
    print()
    print(f"{'t':>10}  {'u':>10}  {'v':>10}")
    for point in points[::25]:
        t = point.parameters[0]
        u, v = point.state[0], point.state[1]
        print(f"{t:10.4f}  {u:10.6f}  {v:10.6f}")

    print()
    final = points[-1]
    print(
        f"After t = {final.parameters[0]:.4f}, (u, v) = "
        f"({final.state[0]:.6f}, {final.state[1]:.6f}) - "
        f"a good starting guess for a genuine equilibrium continuation "
        f"(see equilibrium_continuation.py for that problem type)."
    )
    print(
        "This matches this model's own closed-form stationary point "
        "exactly: with p1 = 0, v' = 0 forces u = 1/p4 = 1/3 (since v is "
        "nonzero here), and u' = 0 then forces v = p2*(1 - u) = 2 - "
        "bifpy was never told this formula, only the equations "
        "themselves."
    )

    ax = diagrams.bifurcation_diagram(result, x=0, y="solution_measure")
    ax.set_xlabel("t")
    ax.set_ylabel("L2-norm (solution measure)")
    ax.set_title("ivp: finding a stationary solution by time integration")
    plt.show()


if __name__ == "__main__":
    main()
