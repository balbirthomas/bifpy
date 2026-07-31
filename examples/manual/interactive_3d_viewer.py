"""bifpy.views.Viewer: an interactive, rotatable 3D window onto the
same kind of results bifpy.diagrams already plots statically - built on
PyVista rather than Matplotlib.

WHY A SEPARATE TOOL, NOT JUST A 3D MATPLOTLIB PLOT
===================================================

bifpy.diagrams's own solution_diagram/bifurcation_diagram already
support a 3D Matplotlib Axes - so bifpy.views is not "the only way to
get 3D." What it adds is genuine *interactivity*: rotate/pan/zoom with
the mouse, several draw styles a static plot has no equivalent of
("tube" - a solid swept tube, radius chosen from the data's own scale;
"point" - a dense point cloud), and, past what this file covers,
click-to-pick eigenvalue/Floquet-multiplier data and orbit animation
(see interactive_3d_viewer_advanced.py).

WHETHER A GIVEN BRANCH OR ORBIT ACTUALLY *NEEDS* 3D
====================================================

Rotating something in 3D is only worth doing if it is not already,
more or less, flat - so this file checks that directly, by fitting the
best-fit plane through each dataset's own points (numpy.linalg.svd)
and measuring how far the data actually strays from it, as a fraction
of its own overall size. A ratio near 0 means "this could have been
drawn in 2D and you would lose nothing."

Part 1 below (reusing van_der_pol_periodic_orbit.py's own branch
verbatim - no new science, nothing to cross-check against a closed
form or Scipy that file has not already covered) turns out to measure
only about 0.2% out of its own best-fit plane - confirmed below, not
asserted - because *any* single branch from a plain one-parameter
continuation is fundamentally a curve parametrized by one real number,
and such curves generically have very little torsion (out-of-plane
bending) unless the underlying model specifically produces some; this
one does not, over the modest mu range it stays within - so Part 1's
own single plot draws this branch with its own amplitude axis visually
exaggerated around its own mean (built by hand, not through
bifurcation_view - see van_der_pol_part's own comment for why), just to
make the real, small bend the ratio already quantifies visible at all;
it does not change the ratio itself. Genuine
non-planarity in bifpy.views instead comes from style="surface"
(stitching several branches into a pleated sheet - see
interactive_3d_viewer_advanced.py, where the cusp catastrophe's own
surface measures dramatically higher on this same test), or from an
orbit with three genuinely independent state variables, not a
synthetic third axis like "t" - which is exactly what Part 2 below
adds: the Rössler system (Rössler, "An equation for continuous
chaos", Physics Letters A, 57(5):397-398, 1976), a real, historically
significant model chosen specifically because its own periodic orbit's
shape does not fit in any single plane at all - confirmed below to
measure around 70% on the same test, not the fraction of a percent
Part 1 does.

Needs the "views" extra (not installed by plain bifpy itself, since it
pulls in PyVista/VTK, one of the heavier additions in the scientific
Python stack):

    pip install bifpy[views]

Run this example with:

    source .venv/bin/activate
    python examples/manual/interactive_3d_viewer.py

Closing the window (or pressing "q") moves on to the next one.
"""

import math

import numpy as np
import pyvista as pv
from scipy.integrate import solve_ivp

from bifpy import auto, views

STARTING_MU = 0.1


def out_of_plane_ratio(points):
    """How far points (an (n, 3) array) stray from their own best-fit
    plane, as a fraction of their own overall size - 0.0 for a
    perfectly flat set of points, growing as they genuinely bend out of
    any single plane. Computed via the singular value decomposition of
    points about their own centroid: the smallest singular value is
    exactly the root-sum-of-squares deviation along the one direction a
    best-fit plane could not absorb (the plane's own normal); dividing
    by points' own bounding-box diagonal turns that into a
    scale-independent fraction, comparable across completely different
    models/units. Not part of bifpy's own API - a plain diagnostic
    local to this file, checking a claim about the *data*, not
    something bifpy.views itself needs to know or compute.
    """
    points = np.asarray(points, dtype=float)
    centroid = points.mean(axis=0)
    singular_values = np.linalg.svd(points - centroid, compute_uv=False)
    diagonal = np.linalg.norm(points.max(axis=0) - points.min(axis=0))
    return singular_values[-1] / diagonal if diagonal > 0 else 0.0


# --- Part 1: van der Pol - reusing van_der_pol_periodic_orbit.py's own --
# --- model/settings/results verbatim; see that file for everything ------
# --- about it. -----------------------------------------------------------

def van_der_pol_equation(state, parameters):
    x1, x2 = state[0], state[1]
    mu = parameters[0]
    return [
        x2,
        mu * (1 - x1 ** 2) * x2 - x1,
    ]


def van_der_pol_starting_point(state, parameters, normalized_time):
    parameters[0] = STARTING_MU
    parameters[auto.PERIOD_INDEX - 1] = 2 * math.pi
    state[0] = 2 * math.cos(2 * math.pi * normalized_time)
    state[1] = -2 * math.sin(2 * math.pi * normalized_time)


def van_der_pol_part():
    settings = dict(
        ips=auto.IPS_PERIODIC_ORBIT,
        ndim=2, npar=1, nmx=40,
        ntst=40, ncol=4, iad=3,
        ilp=1, isp=2, mxbf=10, iads=1, itmx=9, itnw=5, nwtn=3, jac=0,
        ds=0.1, dsmin=0.001, dsmax=0.3,
        rl0=0.05, rl1=4.0,
        a0=-1e300, a1=1e300,
        epsl=1e-7, epsu=1e-7, epss=1e-5,
        iid=2, iplt=0,
        npr=5,
    )
    icu = [1, auto.PERIOD_INDEX]

    result = auto.run(
        van_der_pol_equation, van_der_pol_starting_point, settings, icu=icu,
        unames={1: "x1", 2: "x2"}, parnames={1: "mu", auto.PERIOD_INDEX: "period"},
    )
    branch = result.branches[0]

    print(f"Part 1: van der Pol - {len(branch.points)} orbits, mu from "
          f"{branch.points[0].parameters[0]:.3f} to {branch.points[-1].parameters[0]:.3f} "
          f"(see van_der_pol_periodic_orbit.py for the full printed table and Scipy cross-check "
          f"already covering this same data).")

    mu = np.array([p.parameters[0] for p in branch.points])
    amplitude = np.array([p.state["x1"] for p in branch.points])
    period = np.array([p.parameters["period"] for p in branch.points])
    ratio = out_of_plane_ratio(np.column_stack([mu, amplitude, period]))
    print(f"Out-of-plane ratio for this branch's own (mu, amplitude, period): {ratio:.4f} "
          f"({ratio * 100:.2f}% of its own bounding-box diagonal) - nearly flat: rotating this")
    print("one will not reveal much a single static 2D snapshot could not already show you.")

    # amplitude's own real (but tiny - see the ratio above) variation is
    # visually exaggerated around its own mean below, so the bend is
    # actually visible - built by hand (mu/amplitude/period are already
    # plain arrays above) rather than through bifurcation_view itself:
    # pyvista.Plotter.set_scale, the obvious-looking way to do this,
    # turned out to be the wrong tool (confirmed by rendering it) - a
    # whole-scene transform, it also stretches every text actor
    # (illegibly enlarging the axis titles/tick labels) and warps
    # style="tube"'s own circular cross-section into a flat ribbon
    # wherever the curve has any extent in the scaled direction, which
    # is exactly the "surface" that should not be there. Rescaling the
    # data itself, before ever building anything from it, avoids both:
    # the tube is a genuine tube because it was swept along the
    # already-exaggerated points directly, and text stays exactly the
    # size it always was.
    y_scale = ((mu.max() - mu.min()) + (period.max() - period.min())) / 2 / (amplitude.max() - amplitude.min())
    exaggerated_amplitude = (amplitude - amplitude.mean()) * y_scale + amplitude.mean()
    points = np.column_stack([mu, exaggerated_amplitude, period])
    diagonal = np.linalg.norm(points.max(axis=0) - points.min(axis=0))

    viewer = views.Viewer()
    tube = pv.lines_from_points(points).tube(radius=diagonal * 0.008)
    viewer.plotter.add_mesh(tube, color="tab:blue")
    # location="origin" - as bifpy.views.Viewer's own internal show_bounds
    # calls all use, and for the same reason: PyVista's own default
    # ("closest") re-decides which bounding-box edges to actually draw
    # on every frame, based on camera position, so rotating the scene
    # at all makes them visibly jump between edges - "origin" instead
    # picks its own triad once, from the data alone, never the camera.
    # This call is not one of Viewer's own (see this function's own
    # comment for why this plot is built by hand) - the same fix still
    # applies, since it is the same underlying pyvista.Plotter.show_bounds
    # call either way.
    viewer.plotter.show_bounds(
        xtitle="mu", ytitle="amplitude, exaggerated (not to scale)", ztitle="period",
        location="origin",
    )
    print()
    print(f"Showing the branch of orbits in 3D, with amplitude's own real variation exaggerated "
          f"{y_scale:.0f}x around its own mean (true range: {amplitude.min():.4f} to "
          f"{amplitude.max():.4f}) - the axis's own tick numbers are this exaggerated value, not")
    print("the true amplitude (labeled as such). Built by hand, not through bifurcation_view, for")
    print("exactly this reason: rescaling the underlying data is safe; rescaling the rendered scene")
    print("(pyvista.Plotter.set_scale) is not - see this function's own comment for what broke.")
    viewer.show()


# --- Part 2: the Rössler system - a real, historically significant model -
# --- whose periodic orbit genuinely leaves any single plane; chosen ------
# --- specifically to contrast with Part 1 above. --------------------------

ROSSLER_A = 0.2
ROSSLER_B = 0.2
STARTING_C = 2.2


def rossler_equation(state, parameters):
    """The right-hand side of the Rössler system, x' = -y - z,
    y' = x + a*y, z' = b + z*(x - c), evaluated at the given state
    (containing x, y, and z) and parameters (containing c) - a and b
    are fixed at their own classic values (0.2, 0.2 - see Rössler,
    1976), not continued."""
    x, y, z = state[0], state[1], state[2]
    c = parameters[0]
    return [
        -y - z,
        x + ROSSLER_A * y,
        ROSSLER_B + z * (x - c),
    ]


def _rossler_reference_orbit():
    """A direct numerical integration (Scipy) of one full period of the
    Rössler system's own stable periodic orbit at c=STARTING_C, well
    within the simple, single-loop ("period-1") regime this system is
    known to have for c roughly in [2.0, 2.7] before its own famous
    period-doubling route to chaos begins (checked directly: the time
    between successive local maxima of x stays constant across this
    range, not alternating between two different values the way it
    does once period-doubling starts) - integrated long enough to
    discard the initial transient and settle onto the orbit itself,
    then resampled onto 400 evenly-spaced points covering exactly one
    period, for use as bifpy's own cold-start guess below. Unlike every
    earlier periodic-orbit example in this manual, Rössler has no
    closed-form periodic orbit at all (it is a chaotic system for other
    parameter ranges) - the same reason no closed-form guess is
    possible here, only a numerically-integrated one; this is also why
    this example, like van_der_pol_periodic_orbit.py, cross-checks
    bifpy's own converged orbit against a second, independent Scipy
    integration below, rather than a formula.
    """
    def equation(t, state):
        return rossler_equation(state, [STARTING_C])

    solution = solve_ivp(
        equation, (0.0, 300.0), [1.0, 1.0, 1.0],
        max_step=0.01, rtol=1e-11, atol=1e-13, dense_output=True,
    )

    # Locate two consecutive local maxima of x late in the integration
    # (the transient has long since decayed by t=250) - the time between
    # them is this orbit's own period.
    from scipy.signal import find_peaks
    sample_times = np.linspace(250.0, 300.0, 200_000)
    x_values = solution.sol(sample_times)[0]
    peak_indices, _ = find_peaks(x_values)
    peak_times = sample_times[peak_indices]
    period = peak_times[-2] - peak_times[-3]

    orbit_times = np.linspace(peak_times[-3], peak_times[-2], 400, endpoint=False)
    orbit_state = solution.sol(orbit_times)
    orbit_phase = np.linspace(0.0, 1.0, 400, endpoint=False)
    return orbit_phase, orbit_state, period


_REFERENCE_PHASE, _REFERENCE_STATE, _REFERENCE_PERIOD = _rossler_reference_orbit()


def rossler_starting_point(state, parameters, normalized_time):
    """Interpolates the numerically-integrated reference orbit (see
    _rossler_reference_orbit) at normalized_time - only needs to be
    roughly right, exactly like every other cold start in this manual;
    Auto-07p's own solver refines it into the true orbit."""
    parameters[0] = STARTING_C
    parameters[auto.PERIOD_INDEX - 1] = _REFERENCE_PERIOD
    for index, name in enumerate(("x", "y", "z")):
        state[index] = np.interp(
            normalized_time, _REFERENCE_PHASE, _REFERENCE_STATE[index], period=1.0,
        )


def rossler_part():
    settings = dict(
        ips=auto.IPS_PERIODIC_ORBIT,
        ndim=3, npar=1, nmx=30,
        ntst=50, ncol=4, iad=3,
        ilp=1, isp=2, mxbf=10, iads=1, itmx=9, itnw=7, nwtn=3, jac=0,
        ds=0.02, dsmin=0.0005, dsmax=0.05,
        rl0=2.0, rl1=2.6,  # stay within the period-1 regime - see _rossler_reference_orbit
        a0=-1e300, a1=1e300,
        epsl=1e-7, epsu=1e-7, epss=1e-5,
        iid=2, iplt=0, npr=5,
    )
    icu = [1, auto.PERIOD_INDEX]

    result = auto.run(
        rossler_equation, rossler_starting_point, settings, icu=icu,
        unames={1: "x", 2: "y", 3: "z"}, parnames={1: "c", auto.PERIOD_INDEX: "period"},
    )
    branch = result.branches[0]
    print()
    print(f"Part 2: Rössler system - {len(branch.points)} orbits, c from "
          f"{branch.points[0].parameters[0]:.3f} to {branch.points[-1].parameters[0]:.3f} "
          f"(every one STABLE - {sum(1 for p in branch.points if p.stability.name == 'STABLE')} "
          f"of {len(branch.points)}).")

    # --- Cross-check against direct numerical integration, exactly as ---
    # --- van_der_pol_periodic_orbit.py's own equivalent check does. -----
    last_point = branch.labeled_points[-1]
    orbit = last_point.periodic_orbit
    c = last_point.parameters["c"]
    initial_state = [orbit.state[0]["x"], orbit.state[0]["y"], orbit.state[0]["z"]]
    integration = solve_ivp(
        lambda t, state: rossler_equation(state, [c]),
        t_span=(0.0, orbit.period), y0=initial_state, rtol=1e-9, atol=1e-9,
    )
    final_state = integration.y[:, -1]
    print(f"Cross-check at c={c:.4f} (period={orbit.period:.6f}), via direct Scipy integration:")
    print(f"  orbit's own starting point:                     "
          f"x={initial_state[0]:+.6f}  y={initial_state[1]:+.6f}  z={initial_state[2]:+.6f}")
    print(f"  same point, integrated forward one full period:  "
          f"x={final_state[0]:+.6f}  y={final_state[1]:+.6f}  z={final_state[2]:+.6f}")

    orbit_points = np.array([[s["x"], s["y"], s["z"]] for s in orbit.state])
    ratio = out_of_plane_ratio(orbit_points)
    print(f"Out-of-plane ratio for this orbit's own (x, y, z) shape: {ratio:.4f} "
          f"({ratio * 100:.1f}% of its own bounding-box diagonal) - compare Part 1's own well")
    print("under 1%: this orbit's own shape genuinely could not be drawn accurately in any single")
    print("2D plane, at any rotation - the reason interactive 3D, not just a rotated screenshot")
    print("of a flat curve, is worth having at all.")

    # coloring="label" has no way to know a more meaningful name for
    # each orbit than its own bare label number (Auto-07p's own label
    # is just a bookkeeping integer - bifpy.diagrams's own equivalent
    # legend makes the same choice, for the same reason), so its own
    # default legend would read "Label 1", "Label 2", ... - not
    # especially informative here, where each one's own c value is the
    # actually meaningful thing to distinguish. legend=False suppresses
    # that default, and an explicit color_list (rather than the
    # default color cycle) lets this replace it with one built from
    # each orbit's own c value directly - assign_category_colors (what
    # coloring="label" uses internally) is documented to assign colors
    # in the order each distinct label is first seen, in a plain
    # repeating cycle through color_list, so labeled_points's own order
    # here reproduces exactly which color each orbit actually got.
    # point_markers, mapping every PointType to None, turns off the
    # small glyph solution_view would otherwise draw at each orbit's
    # own first mesh point - which, here, marks nothing mathematically
    # meaningful: it is only ever wherever Auto-07p's own npr=5 happened
    # to save a labeled point along this plain continuation (no fold,
    # Hopf, or other genuine special point occurs anywhere in this c
    # range - contrast interactive_3d_viewer_advanced.py's own
    # coloring="type" glyphs, which do mark real ones). Leaving them in
    # would just be visual noise repeating what color already shows.
    labeled_points = branch.labeled_points
    color_list = ["tab:blue", "tab:orange", "tab:green", "tab:red", "tab:purple"]
    viewer = views.Viewer()
    viewer.solution_view(
        branch, labels=[point.label for point in labeled_points], coloring="label",
        style="line", x="x", y="y", z="z", glyph_scale=0.4,
        color_list=color_list, legend=False,
        point_markers={point_type: None for point_type in auto.PointType},
    )
    viewer.plotter.add_legend(
        [
            [f"c={point.parameters['c']:.3f}", color_list[index % len(color_list)], "-"]
            for index, point in enumerate(labeled_points)
        ],
        name="bifpy_views_legend",
    )
    print()
    print(f"Showing all {len(labeled_points)} labeled orbits overlaid, one color each, in real")
    print("(x, y, z) space - no synthetic third axis this time. Rotate to see the fold each one's")
    print("own loop makes as it swings out past x's own local maximum and z briefly kicks up -")
    print("visible from directly above too, but only as a self-crossing tangle, not as the actual")
    print("banded, twisted shape it is.")
    viewer.show()


def main():
    van_der_pol_part()
    rossler_part()


if __name__ == "__main__":
    main()
