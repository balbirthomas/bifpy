"""Growing an unstable manifold's own initial orbit by continuation,
then continuing it further as the model's own eps parameter shrinks,
then continuing the same orbit's own starting point around a full
circle - with bifpy's Auto Python API (bifpy.auto).

This is a direct port of Auto-07p's own "um2" demo (see
examples/auto/README.md for the full demo correspondence table) - same
model, boundary conditions, `parnames`/`unames` AUTO-constants, and
settings as the real demo's own three-run script (um2.f90/c.um2.1-3/
um2.auto).

The model:

    x' = Period * (eps*x - y^3)
    y' = Period * (y + x^3)

is continued on [0, 1] (a general BVP, IPS=4) rather than directly in
time - Period (PAR(11), the same reserved slot a periodic orbit's own
period occupies, matching this project's own established convention -
see auto.PERIOD_INDEX) rescales the domain so that a trajectory of
that real, unscaled duration corresponds to exactly one pass over
[0, 1], the same technique
nonautonomous_boundary_value_continuation.py's own docstring already
establishes for a different reason (making the independent variable
itself available inside the equations, not rescaling time as such).
The origin is an unstable equilibrium (eps > 0 makes both eigenvalues
of its own linearization positive) - orbits starting close to it on
its own unstable manifold grow outward from there.

The boundary conditions pin the orbit's own starting point to a circle
of radius r0 around the origin, at angle theta (x(0) = r0*cos(2*pi*
theta), y(0) = r0*sin(2*pi*theta) - matching the unstable manifold's
own local linear approximation for small r0, the real demo's own
STPNT), and its own end point to a circle of radius r1 (sqrt(x(1)^2 +
y(1)^2) = r1) - not to a specific point on it, leaving the orbit free
to land anywhere on that circle.

Run 1 grows the orbit by continuing r1 from the same small radius as
r0 out to r1 = 0.6, with Period free alongside it (the orbit's own
duration growing as it takes longer to reach further away from the
unstable, slowly-repelling origin). Run 2 restarts from there,
continuing in eps instead (Period again free alongside it) as eps
shrinks from 0.5 down to 0.1 - a slower unstable direction stretches
the same manifold out further for the same r0/r1. Run 3 restarts from
there and continues in theta instead (Period again free), letting the
orbit's own starting point sweep all the way around the r0-circle and
part way past a second lap (Auto-07p's own two-sided
UZSTOP={theta: [1.25, -0.75]}, both a full turn past theta's own
starting value of 0.25) - printing every single computed point
(Auto-07p's own NPR=1), to show the manifold's own full shape as theta
sweeps around, not just a handful of samples.

Every value below matches the real installed Auto-07p (the auto-07p
Debian package) running um2.auto unmodified.

Ends by plotting Run 3's own every labeled orbit together with
bifpy.diagrams.solution_diagram, matching the real demo's own default
PLAUT04 view (its own plaut04.rc: "Graph Type = 0" - a solution
diagram, not a bifurcation diagram - "3D = No", "X/Y Axis Solution =
1, 2" - x against y in phase space, "Coloring Method = -2" - by label,
"Labels = -3" - every labeled solution shown): with NPR=1, Run 3 saves
every single computed point as its own labeled orbit, so overlaying
them all - each one plain x-versus-y curve, coloring="label" - directly
shows the unstable manifold's own overall fan shape as theta sweeps
around the r0-circle, verified directly against a live real plaut04
window (the same fan shape, same central gap where the circle itself
sits). PLAUT04's own "LABL" coloring is a smooth, continuous hue-by-label
gradient, not bifpy.diagrams's own coloring="label" default (a small,
discrete, repeating color_list, cycled - see
bifpy.diagrams._style.assign_category_colors); color_list below (see
_label_gradient_colors) instead samples one distinct color per label
from a continuous rainbow colormap, approximating that same gradient
with bifpy's own existing discrete-cycling mechanism - no bifpy source
changes needed. legend=False: with as many labeled orbits as this run
computes, a legend entry per curve would be unreadable (and a rainbow-
gradient legend with one entry per label would not be a legend a reader
could use anyway) - the same reason PLAUT04's own "LABL" coloring mode
has no legend of its own either.

Run this example with:

    source .venv/bin/activate
    python examples/auto/unstable_manifold_growth_continuation.py
"""

import math

import matplotlib
import matplotlib.colors
import matplotlib.pyplot as plt

from bifpy import auto, diagrams

PARNAMES = {1: "theta", 2: "eps", 3: "r0", 4: "r1", auto.PERIOD_INDEX: "Period"}
UNAMES = {1: "x", 2: "y"}


def _label_gradient_colors(count):
    """count evenly-spaced colors sampled across a continuous rainbow
    colormap - see this module's own docstring for why (approximating
    PLAUT04's own smooth "color by label" gradient).
    """
    colormap = matplotlib.colormaps["rainbow"]
    return [
        matplotlib.colors.rgb2hex(colormap(index / max(count - 1, 1)))
        for index in range(count)
    ]


def unstable_manifold_orbit(state, parameters):
    """The right-hand side of the unstable-manifold-growth model,
    evaluated at the given state (containing x, y) and parameters
    (containing theta, eps, r0, r1, ..., Period, in that order -
    matching Auto-07p's own um2 demo's own parnames above).
    """
    x, y = state[0], state[1]
    eps = parameters[1]
    period = parameters[auto.PERIOD_INDEX - 1]
    return [period * (eps * x - y ** 3), period * (y + x ** 3)]


def boundary_conditions(state_at_left, state_at_right, parameters):
    """x(0) = r0*cos(2*pi*theta), y(0) = r0*sin(2*pi*theta) (pinning
    the starting point to the r0-circle, at angle theta) and
    sqrt(x(1)^2 + y(1)^2) = r1 (pinning the end point to the
    r1-circle, anywhere on it) - matching Auto-07p's own um2 demo's
    own BCND.
    """
    theta, r0, r1 = parameters[0], parameters[2], parameters[3]
    x0, y0 = state_at_left
    x1, y1 = state_at_right
    return [
        x0 - r0 * math.cos(2 * math.pi * theta),
        y0 - r0 * math.sin(2 * math.pi * theta),
        math.sqrt(x1 ** 2 + y1 ** 2) - r1,
    ]


def starting_point(state, parameters, normalized_time):
    """Sets bifpy's starting point: theta=0.25, eps=0.5, r0=r1=0.1, at
    a Period of 1e-4 (a short initial orbit, close to the unstable
    equilibrium at the origin) - exactly Auto-07p's own um2 demo's own
    STPNT. normalized_time is not used directly here (the starting
    guess is the same constant point everywhere on the domain, quickly
    overwritten by Auto-07p's own corrector).
    """
    theta, eps, r0, r1 = 0.25, 0.5, 0.1, 0.1
    parameters[0] = theta
    parameters[1] = eps
    parameters[2] = r0
    parameters[3] = r1
    parameters[auto.PERIOD_INDEX - 1] = 1e-4
    state[0] = r0 * math.cos(2 * math.pi * theta)
    state[1] = r0 * math.sin(2 * math.pi * theta)


def print_points(points, columns):
    for point in points:
        if point.point_type.name == "REGULAR":
            continue
        parameter_values = "  ".join(f"{name}={point.parameters[index]:10.6f}" for name, index in columns)
        print(f"  {point.point_type.name:<20}  label={point.label:<3}  {parameter_values}  "
              f"max(x,y)=({point.state[0]:.6f}, {point.state[1]:.6f})")


def main():
    base = dict(
        ips=auto.IPS_GENERAL_BVP,  # continuing solutions of a general two-point boundary value problem
        ndim=2,                    # two state variables: x, y
        npar=11,                   # must fit PERIOD_INDEX (Period lives in PAR(11))
        nbc=3,                     # three boundary conditions: x(0), y(0) pinned to the r0-circle, sqrt(x(1)^2+y(1)^2)=r1
        nint=0,                    # no integral constraints
        ntst=60, ncol=4, iad=3,    # mesh discretization settings
        ilp=1,                     # detect folds
        isp=2,                     # detect every kind of special point Auto-07p knows about
        mxbf=10,                   # max branch points to auto-trace from a branch point; positive traces mxbf in both directions, negative traces abs(mxbf) in one
        iads=1,                    # let Auto-07p adapt its step size automatically
        itmx=9, itnw=7, nwtn=3,    # Auto-07p's own Newton-iteration tuning constants
        jac=0,                     # let Auto-07p compute the equations' Jacobian itself
        dsmin=1e-5,                # lower bound on the (adapted) step size
        rl0=-1e300, rl1=1e300,     # no bound beyond uzstop below
        a0=-1e300, a1=1e300,       # no bound on the solution measure
        epsl=1e-7, epsu=1e-7, epss=1e-5,  # convergence tolerances
        iid=2,                     # write regular diagnostic output to fort.9
        iplt=3,                    # report a derived integral quantity as the solution measure - not used by this port's own printed output
    )
    thl = {auto.PERIOD_INDEX: 0.0}  # see predator_prey_chain_hopf_continuation.py's own "A note on THL" for why this matters once Period is a free parameter

    print("Run 1: growing the initial orbit (r1 from 0.1 to 0.6)...")
    settings_1 = dict(base, ds=0.05, dsmax=10.0)
    icu_1 = [auto.PERIOD_INDEX, 4]
    result_1 = auto.run(
        unstable_manifold_orbit, starting_point, settings_1, icu=icu_1,
        bcnd=boundary_conditions, thl=thl, uzstop={4: 0.6},
        parnames=PARNAMES, unames=UNAMES,
    )
    print_points(result_1.branches[0].points, [("Period", 0), ("r1", 1)])
    seed_1 = result_1.branches[0].points[-1]

    print("\nRun 2: decreasing eps (from 0.5 to 0.1)...")
    settings_2 = dict(base, ds=-0.05, dsmax=1.0)
    icu_2 = [2, auto.PERIOD_INDEX]
    result_2 = auto.restart(
        unstable_manifold_orbit, settings_2, icu=icu_2, restart_point=seed_1,
        isw=1, bcnd=boundary_conditions, thl=thl, uzstop={2: 0.1},
        parnames=PARNAMES, unames=UNAMES,
    )
    print_points(result_2.branches[0].points, [("eps", 0), ("Period", 1)])
    seed_2 = result_2.branches[0].points[-1]

    print("\nRun 3: sweeping theta all the way around the r0-circle...")
    settings_3 = dict(base, ds=0.05, dsmax=1.0, npr=1)
    icu_3 = [1, auto.PERIOD_INDEX]
    result_3 = auto.restart(
        unstable_manifold_orbit, settings_3, icu=icu_3, restart_point=seed_2,
        isw=1, bcnd=boundary_conditions, thl=thl, uzstop={1: [1.25, -0.75]},
        parnames=PARNAMES, unames=UNAMES,
    )
    print_points(result_3.branches[0].points, [("theta", 0), ("Period", 1)])

    gradient = _label_gradient_colors(len(result_3.branches[0].labeled_points))
    ax = diagrams.solution_diagram(
        result_3.branches[0], x=0, y=1, labels=True,
        coloring="label", color_list=gradient, legend=False,
    )
    ax.set_xlabel("x")
    ax.set_ylabel("y")
    ax.set_title("um2: unstable manifold growth")
    plt.show()


if __name__ == "__main__":
    main()
