"""bifpy.views.Viewer: an interactive, rotatable 3D window onto the
same kind of results bifpy.diagrams already plots statically - built on
PyVista rather than Matplotlib. This example introduces no new science
at all: it reuses van_der_pol_periodic_orbit.py's own model and results
verbatim, and simply looks at them through this second, interactive
tool instead - so there is nothing new here to cross-check against a
closed form or Scipy; that verification already happened there. Read
that file first if you have not already.

WHY A SEPARATE TOOL, NOT JUST A 3D MATPLOTLIB PLOT
===================================================

bifpy.diagrams's own solution_diagram/bifurcation_diagram already
support a 3D Matplotlib Axes (van_der_pol_periodic_orbit.py's own helix
plot is exactly this) - so bifpy.views is not "the only way to get 3D."
What it adds is genuine *interactivity*: rotate/pan/zoom with the
mouse, several draw styles a static plot has no equivalent of ("tube" -
a solid swept tube, radius chosen from the data's own scale; "point" -
a dense point cloud), and, past what this file covers,
click-to-pick eigenvalue/Floquet-multiplier data and orbit animation
(see interactive_3d_viewer_advanced.py).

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

from bifpy import auto, views

STARTING_MU = 0.1


def equation(state, parameters):
    """The right-hand side of the van der Pol equation - identical to
    van_der_pol_periodic_orbit.py's own equation; see that file for
    what it means and where it comes from."""
    x1, x2 = state[0], state[1]
    mu = parameters[0]
    return [
        x2,
        mu * (1 - x1 ** 2) * x2 - x1,
    ]


def starting_point(state, parameters, normalized_time):
    """Identical to van_der_pol_periodic_orbit.py's own starting_point
    - a circle of radius 2, period 2*pi, the exact mu -> 0+ limit."""
    parameters[0] = STARTING_MU
    parameters[auto.PERIOD_INDEX - 1] = 2 * math.pi
    state[0] = 2 * math.cos(2 * math.pi * normalized_time)
    state[1] = -2 * math.sin(2 * math.pi * normalized_time)


def main():
    # Identical settings/run to van_der_pol_periodic_orbit.py - see
    # that file for what each one means; nothing here is new.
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
        equation, starting_point, settings, icu=icu,
        unames={1: "x1", 2: "x2"}, parnames={1: "mu", auto.PERIOD_INDEX: "period"},
    )
    branch = result.branches[0]

    print(f"Computed {len(branch.points)} orbits, mu from {branch.points[0].parameters[0]:.3f} "
          f"to {branch.points[-1].parameters[0]:.3f} - see van_der_pol_periodic_orbit.py for the "
          f"full printed table and Scipy cross-check already covering this same data.")

    # --- bifurcation_view: the branch of orbits, in 3D ------------------
    #
    # x="mu", y="x1" (each orbit's own maximum x1, i.e. its amplitude -
    # see van_der_pol_periodic_orbit.py's own comment on point.state for
    # a periodic orbit), z="period" - all three genuinely vary across
    # this branch (unlike, say, hopf_bifurcation.py's own equilibrium,
    # which sits at the origin for every parameter value - flat in every
    # axis but one), so this is a real, non-degenerate 3D curve, not
    # just a 2D one artificially given a third axis.
    #
    # style="tube" draws a solid swept tube instead of solution_diagram's
    # own flat line - there is no 2D equivalent of this style at all.
    # coloring="type" marks each branch's own special points with a 3D
    # glyph (see bifpy.views._style.DEFAULT_POINT_TYPE_GLYPHS) - a
    # cylinder for PointType.END_POINT here (the only special point type
    # this particular branch has, at its own start and end - rotate the
    # scene to see both). Both the tube's own radius and every glyph's
    # own size default to a fraction of the scene's own bounding-box
    # diagonal (2%/5% - see _style.default_tube_radius/default_glyph_size),
    # not a fixed absolute size, since a model's own coordinate scale
    # varies arbitrarily from one problem to the next - tube_scale/
    # glyph_scale multiply that default directly (0.5 halves it, 2.0
    # doubles it) if it still looks too thick/thin for your own
    # screen/model once you see it.
    viewer = views.Viewer()
    viewer.bifurcation_view(
        result, x="mu", y="x1", z="period",
        style="tube", coloring="type", tube_scale=0.5, glyph_scale=0.5,
        xlabel="mu", ylabel="amplitude (max x1)", zlabel="period",
    )
    print()
    print("Showing the branch of orbits in 3D (mu, amplitude, period) - rotate/pan/zoom with")
    print("the mouse; the two cylinder glyphs mark PointType.END_POINT at each end of the branch.")
    viewer.show()

    # --- solution_view: several orbits overlaid, and one in 3D ---------
    #
    # Mirrors van_der_pol_periodic_orbit.py's own two plots - the same
    # labeled orbits overlaid in the (x1, x2) phase plane
    # (coloring="label", one color per orbit - watch the shape flatten
    # away from a circle as mu grows), then the branch's own last orbit
    # alone, as a genuine 3D helix (x1, x2, and t together) - but now on
    # one interactive Viewer instead of two separate static Matplotlib
    # Axes. clear=False keeps the first solution_view call's own curves
    # on screen while the second one adds to the same scene (see
    # Viewer.solution_view's own clear argument for the full overlay
    # rule - the default here would already do this, since both calls
    # are solution_view; clear=False makes that explicit).
    labels_to_show = [point.label for point in branch.labeled_points]
    viewer2 = views.Viewer()
    viewer2.solution_view(
        branch, labels=labels_to_show, coloring="label", style="line",
        x="x1", y="x2", z="t",
    )
    print()
    print(f"Showing all {len(labels_to_show)} labeled orbits overlaid, one color each, as (x1, x2, t)")
    print("helices - in the flat matplotlib version (van_der_pol_periodic_orbit.py) this same")
    print("overlay had to stay in the (x1, x2) plane alone to stay legible; here, rotating the")
    print("scene lets every one of them be told apart along t too, not just by color.")
    viewer2.show()


if __name__ == "__main__":
    main()
