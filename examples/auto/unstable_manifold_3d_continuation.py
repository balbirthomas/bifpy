"""Computing a 2D unstable manifold of a 3D vector field, as a phase
portrait built from a one-parameter family of orbits - with bifpy's
Auto Python API (bifpy.auto).

This is a direct port of Auto-07p's own "um3" demo (see
examples/auto/README.md for the full demo correspondence table) - same
model, boundary conditions, `parnames`/`unames` AUTO-constants, and
settings as the real demo's own four-run script (um3.f90/um3.auto -
the real demo sets every AUTO-constant directly in its own `run()`
calls rather than through separate `c.*` files).

The model:

    x' = Period * (eps*x - y^3 + z^3)
    y' = Period * (y + x^3)
    z' = Period * (-z + x^2)

is continued on [0, 1] rather than directly in time (a general BVP,
IPS=4) - Period (PAR(11), the same reserved slot a periodic orbit's
own period occupies, matching this project's own established
convention - see auto.PERIOD_INDEX) rescales the domain so that a
trajectory of that real, unscaled duration corresponds to exactly one
pass over [0, 1] - the same technique
`unstable_manifold_growth_continuation.py`'s own um2 demo already
establishes for a 2D version of this same idea (x, y only, no z). The
origin here is again an unstable equilibrium; orbits starting close to
it on its own unstable manifold grow outward from there, tracing out a
genuinely two-dimensional surface in the 3D phase space rather than a
single curve.

The boundary conditions pin the orbit's own starting point to a circle
of radius r0 around the origin in the (x, y)-plane, at angle theta
(x(0) = r0*cos(2*pi*theta), y(0) = r0*sin(2*pi*theta), z(0) = 0 -
matching the unstable manifold's own local linear approximation for
small r0, the real demo's own STPNT), and its own end point to a
sphere of radius r1 (sqrt(x(1)^2 + y(1)^2 + z(1)^2) = r1) - not to a
specific point on it, leaving the orbit free to land anywhere on that
sphere.

Neither NMX nor NPR is ever set explicitly by the real demo's own
`um3.auto` - both default to 0 (Auto-07p's own real default for both -
see this project's own settings/AUTO-constant defaults task). NMX=0 is
not "stop immediately": Auto-07p's own stopping test is
`NTOT.EQ.NMX` (an *exact* equality, `auto/src/bvp.f90`), which a step
count that only ever increases from 1 can never satisfy once NMX is
0 - so NMX=0 in practice means "no step-count limit at all", relying
entirely on UZSTOP/numerical failure to end each run. NPR=0 similarly
disables periodic "regular-point" output entirely (`IF(NPR.NE.0)`, same
file) - `Run 1`/`Run 2` below rely on that (only their own UZSTOP-bound
endpoints are printed), while `Run 3`'s own two directions explicitly
set `npr=1` instead, printing every single computed point to show the
manifold's own full shape, the same choice
`unstable_manifold_growth_continuation.py`'s own Run 3 already makes.

Run 1 (`init`) grows the initial orbit by continuing r1 from the same
small radius as r0 out to r1=1 (with Period free alongside it). Run 2
(`decr`) restarts from Run 1's own final point (Auto-07p's own
`run(init, ...)` convention: passing a whole bifurcation-diagram
object, rather than indexing it by a label, restarts from its own last
computed solution - see the manual's own `run` docstring), continuing
eps down from 0.5 to 0.01 instead (Period again free alongside it).
Run 3 restarts from Run 2's own final point and continues theta itself
(Period again free), in both directions from the same restart point
(`part1`, `ds` positive, and `part2`, `ds` negative) - unlike
`unstable_manifold_growth_continuation.py`'s own single-direction theta
sweep, both directions are needed here to build out the full manifold.
Both directions reach their own UZSTOP bound on Period (1e4) rather
than on theta, well before theta's own two-sided UZSTOP bound
([1.25, -0.75]): theta itself stalls near +-0.5 while Period grows
without bound instead - a genuine feature of this particular unstable
manifold's own shape (Auto-07p's own pseudo-arclength continuation
trading which parameter actually advances once theta's own component
of the tangent direction shrinks towards zero), not a bifpy artifact.

Run 1 and Run 2 match the real installed Auto-07p (the auto-07p Debian
package) running um3.auto unmodified, digit for digit. Run 3's own two
directions match every label, every theta and Period value, and most
of x/y/z to full precision too, but not all of it: this run's own
genuinely near-degenerate direction (theta stalling while Period grows
without bound, see above) amplifies ordinary last-few-digit floating-
point differences along the way, most visibly in x (which itself stays
pinned at exactly -0.03 throughout) - typically still agreeing to
7-9 significant figures, the same kind of sensitivity already
documented for other near-degenerate points elsewhere in this
directory (e.g. `chemical_reaction_chain_limit_cycle_locus_continuation.py`'s
own docstring).

Ends by plotting both of Run 3's own directions together with
bifpy.views.Viewer.solution_view - not bifpy.diagrams, unlike every
other demo in this directory: a genuinely 3D manifold this dense (over
400 overlaid orbits combined) rotates far more slowly under
matplotlib's own software-rendered Axes3D than it does under
bifpy.views's own PyVista-backed, GPU-accelerated Viewer, which is
built for exactly this "many overlaid 3D curves, rotated interactively"
case - see that module's own docstring. Matches the real demo's own
default PLAUT04 view otherwise (its own plaut04.rc: "Graph Type = 0" -
a solution diagram - "3D = Yes", "Graph Style = 0" - lines, not tubes
or a stitched surface - "X/Y/Z Axis Solution = 1, 2, 3" - x, y and z in
phase space, "Coloring Method = -2" - by label, "Labels = -3" - every
labeled solution shown): with npr=1, both parts save every single
computed point as its own labeled orbit, directly showing the
2-dimensional unstable manifold's own genuine surface shape in 3D
phase space - the same idea unstable_manifold_growth_continuation.py's
own um2 demo already establishes in 2D (still with bifpy.diagrams
there - a single ~70-orbit 2D manifold rotates/pans fine under
matplotlib; this one, over 5 times as many orbits and genuinely 3D,
does not).

The real demo's own script merges and relabels both parts into one
continuous label sequence before saving them together
(`save(relabel(merge(part1+part2)),'3')`); this plot instead overlays
them as two separate solution_view calls on shared axes, each given its
own slice of one shared, continuously-sampled rainbow color_list (see
_label_gradient_colors below) sized to both parts' own combined label
count together - so the gradient itself still runs smoothly from part1's
own first orbit through part2's own last one, exactly matching what a
genuine merge would produce, even though the two parts are never
actually concatenated into one Python object. PLAUT04's own "LABL"
coloring is this same kind of smooth, continuous hue-by-label gradient,
not bifpy.views's own coloring="label" default (a small, discrete,
repeating color_list, cycled - see bifpy.views._style.assign_category_colors) -
passing a color_list this size (one distinct color per label, no
repeats) is what turns that same discrete-cycling mechanism into a
smooth-looking gradient here, with no bifpy source changes needed.
legend=False, the same reason um2's own docstring already gives for
this many labeled orbits (also: a rainbow-gradient legend with one
entry per label would not be a legend a reader could use anyway).

Needs bifpy's own "views" extra (PyVista) installed - the first example
in this directory to require it, since every other one only ever needs
bifpy.diagrams (matplotlib, already a core bifpy dependency regardless).

Run this example with:

    source .venv/bin/activate
    python examples/auto/unstable_manifold_3d_continuation.py
"""

import math

import matplotlib
import matplotlib.colors

from bifpy import auto, results, views

PARNAMES = {1: "theta", 2: "eps", 3: "r0", 4: "r1", auto.PERIOD_INDEX: "Period"}
UNAMES = {1: "x", 2: "y", 3: "z"}

# Suppresses every start-point marker glyph entirely (point_markers
# maps every results.PointType to None) - with this many overlaid
# orbits already crowding this one 3D scene, marker glyphs are only
# clutter that obscures the manifold's own shape, not useful
# information.
NO_MARKERS = {point_type: None for point_type in results.PointType}


def _label_gradient_colors(count):
    """count evenly-spaced colors sampled across a continuous rainbow
    colormap - approximates PLAUT04's own smooth "color by label"
    gradient (its own "Coloring Method = -2", LABL) using bifpy's own
    existing discrete-color_list-cycling mechanism (see this module's
    own docstring): giving it as many distinct colors as there are
    labels, in label order, means each label gets its own point along
    the gradient rather than repeating a small palette.
    """
    colormap = matplotlib.colormaps["rainbow"]
    return [
        matplotlib.colors.rgb2hex(colormap(index / max(count - 1, 1)))
        for index in range(count)
    ]


def unstable_manifold_3d_orbit(state, parameters):
    """The right-hand side of the 3D unstable-manifold model, evaluated
    at the given state (containing x, y, z) and parameters (containing
    theta, eps, r0, r1, ..., Period, in that order - matching
    Auto-07p's own um3 demo's own parnames above).
    """
    x, y, z = state[0], state[1], state[2]
    eps = parameters[1]
    period = parameters[auto.PERIOD_INDEX - 1]
    return [
        period * (eps * x - y ** 3 + z ** 3),
        period * (y + x ** 3),
        period * (-z + x ** 2),
    ]


def boundary_conditions(state_at_left, state_at_right, parameters):
    """x(0) = r0*cos(2*pi*theta), y(0) = r0*sin(2*pi*theta), z(0) = 0
    (pinning the starting point to the r0-circle in the (x, y)-plane,
    at angle theta) and sqrt(x(1)^2 + y(1)^2 + z(1)^2) = r1 (pinning
    the end point to the r1-sphere, anywhere on it) - matching
    Auto-07p's own um3 demo's own BCND.
    """
    theta, r0, r1 = parameters[0], parameters[2], parameters[3]
    x0, y0, z0 = state_at_left
    x1, y1, z1 = state_at_right
    return [
        x0 - r0 * math.cos(2 * math.pi * theta),
        y0 - r0 * math.sin(2 * math.pi * theta),
        z0,
        math.sqrt(x1 ** 2 + y1 ** 2 + z1 ** 2) - r1,
    ]


def starting_point(state, parameters, normalized_time):
    """Sets bifpy's starting point: theta=0.25, eps=0.5, r0=r1=0.03, at
    a Period of 1e-4 (a short initial orbit, close to the unstable
    equilibrium at the origin) - exactly Auto-07p's own um3 demo's own
    STPNT. normalized_time is not used directly here (the starting
    guess is the same constant point everywhere on the domain, quickly
    overwritten by Auto-07p's own corrector).
    """
    theta, eps, r0, r1 = 0.25, 0.5, 0.03, 0.03
    parameters[0] = theta
    parameters[1] = eps
    parameters[2] = r0
    parameters[3] = r1
    parameters[auto.PERIOD_INDEX - 1] = 1e-4
    state[0] = r0 * math.cos(2 * math.pi * theta)
    state[1] = r0 * math.sin(2 * math.pi * theta)
    state[2] = 0.0


def print_points(points, columns):
    for point in points:
        if point.point_type.name == "REGULAR":
            continue
        parameter_values = "  ".join(f"{name}={point.parameters[name]:12.6f}" for name in columns)
        print(f"  {point.point_type.name:<21}  label={point.label:<4}  {parameter_values}  "
              f"max(x,y,z)=({point.state[0]:.6f}, {point.state[1]:.6f}, {point.state[2]:.6f})")


def main():
    base = dict(
        ips=auto.IPS_GENERAL_BVP,  # continuing solutions of a general two-point boundary value problem
        ndim=3,                    # three state variables: x, y, z
        npar=11,                   # must fit PERIOD_INDEX (Period lives in PAR(11))
        nbc=4,                     # x(0), y(0), z(0) pinned to the r0-circle, sqrt(x(1)^2+y(1)^2+z(1)^2)=r1
        nint=0,                    # no integral constraints
        ntst=60, ncol=4, iad=3,    # mesh discretization settings
        ilp=0,                     # no fold detection - matching the real demo's own settings
        isp=0,                     # no special-point detection at all - matching the real demo's own settings
        mxbf=10,                   # Auto-07p's own default; irrelevant with isp=0 (no branch points to find)
        iads=1,                    # let Auto-07p adapt its step size automatically
        itmx=9, itnw=5, nwtn=3,    # Auto-07p's own Newton-iteration tuning constants (its own defaults - never set by um3.auto)
        jac=0,                     # let Auto-07p compute the equations' Jacobian itself
        rl0=-1e300, rl1=1e300,     # no bound on the continued parameter beyond uzstop
        a0=-1e300, a1=1e300,       # no bound on the solution measure
        epsl=1e-7, epsu=1e-7, epss=1e-5,  # convergence tolerances (Auto-07p's own defaults)
        iid=2,                     # write regular diagnostic output to fort.9
        iplt=3,                    # report a derived integral quantity as the solution measure - not used by this port's own printed output
        nmx=0, npr=0,              # unbounded step count, no periodic output - see the module's own docstring
    )
    thl = {auto.PERIOD_INDEX: 0.0}  # see predator_prey_chain_hopf_continuation.py's own "A note on THL" for why this matters once Period is a free parameter

    print("Run 1 (init): growing the initial orbit (r1 from 0.03 to 1)...")
    settings_1 = dict(base, ds=0.05, dsmin=1e-5, dsmax=10.0)
    icu_1 = [auto.PERIOD_INDEX, 4]
    result_1 = auto.run(
        unstable_manifold_3d_orbit, starting_point, settings_1, icu=icu_1,
        bcnd=boundary_conditions, thl=thl, uzstop={4: 1.0},
        parnames=PARNAMES, unames=UNAMES,
    )
    print_points(result_1.branches[0].points, ["Period", "r1"])
    seed_1 = result_1.branches[0].points[-1]

    print("\nRun 2 (decr): decreasing eps (from 0.5 to 0.01)...")
    # DS='-' in the real demo's own um3.auto negates Run 1's own ds=0.05,
    # not an independent new value - it does not become -0.01.
    settings_2 = dict(base, ds=-0.05, dsmin=1e-5, dsmax=1.0)
    icu_2 = [2, auto.PERIOD_INDEX]
    result_2 = auto.restart(
        unstable_manifold_3d_orbit, settings_2, icu=icu_2, restart_point=seed_1,
        isw=1, bcnd=boundary_conditions, thl=thl, uzstop={2: 0.01},
        parnames=PARNAMES, unames=UNAMES,
    )
    print_points(result_2.branches[0].points, ["eps", "Period"])
    seed_man = result_2.branches[0].points[-1]

    print("\nRun 3, part 1: sweeping theta forward...")
    settings_man = dict(base, ds=0.05, dsmin=1e-5, dsmax=1.0, npr=1)
    icu_man = [1, auto.PERIOD_INDEX]
    part1 = auto.restart(
        unstable_manifold_3d_orbit, settings_man, icu=icu_man, restart_point=seed_man,
        isw=1, bcnd=boundary_conditions, thl=thl,
        uzstop={1: [1.25, -0.75], auto.PERIOD_INDEX: 1e4},
        parnames=PARNAMES, unames=UNAMES,
    )
    print_points(part1.branches[0].points, ["theta", "Period"])

    print("\nRun 3, part 2: sweeping theta backward...")
    part2 = auto.restart(
        unstable_manifold_3d_orbit, dict(settings_man, ds=-0.05), icu=icu_man, restart_point=seed_man,
        isw=1, bcnd=boundary_conditions, thl=thl,
        uzstop={1: [1.25, -0.75], auto.PERIOD_INDEX: 1e4},
        parnames=PARNAMES, unames=UNAMES,
    )
    print_points(part2.branches[0].points, ["theta", "Period"])

    label_count_1 = len(part1.branches[0].labeled_points)
    label_count_2 = len(part2.branches[0].labeled_points)
    gradient = _label_gradient_colors(label_count_1 + label_count_2)

    viewer = views.Viewer()
    viewer.solution_view(
        part1.branches[0], x=0, y=1, z=2, labels=True,
        coloring="label", color_list=gradient[:label_count_1], legend=False,
        xlabel="x", ylabel="y", zlabel="z", point_markers=NO_MARKERS,
    )
    viewer.solution_view(
        part2.branches[0], x=0, y=1, z=2, labels=True,
        coloring="label", color_list=gradient[label_count_1:], legend=False,
        point_markers=NO_MARKERS,
    )
    viewer.plotter.add_text("um3: unstable manifold growth (3D)")
    viewer.show()


if __name__ == "__main__":
    main()
