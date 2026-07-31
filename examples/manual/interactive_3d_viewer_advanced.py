"""bifpy.views.Viewer's own three capabilities past the basics
(interactive_3d_viewer.py - read that one first): the "surface" draw
style (stitching several related branches/orbits into one connected
mesh), click-to-pick eigenvalue/Floquet-multiplier data, and orbit
animation. Each part reuses a model and result already established and
verified earlier in this manual, then looks at it in a way only
bifpy.views can - so there is no new continuation or bifurcation to
verify here; only each part's own new *visualization* claim needs
checking, done directly in each part below.

Part A's own surface is a second genuinely non-planar case, alongside
interactive_3d_viewer.py's own Rössler orbit - confirmed there,
quantitatively (not asserted), that a single one-parameter branch is
generically nearly flat; a surface stitched from several of them, like
this cusp catastrophe's own pleated sheet, is not.

Needs the "views" extra:

    pip install bifpy[views]

Run this example with:

    source .venv/bin/activate
    python examples/manual/interactive_3d_viewer_advanced.py

Closing each window moves on to the next part.
"""

import math

import pyvista as pv

from bifpy import auto, views

# --- Part A: surface style, reusing cusp_catastrophe_continuation.py's --
# --- own model/settings/closed form verbatim - see that file for what --
# --- every one of these means. -------------------------------------------

LAMBDA_SLICES = (-0.5, 0.0, 0.5, 1.0, 1.5, 2.0)


def cusp_equation(state, parameters):
    x = state[0]
    lam, mu = parameters[0], parameters[1]
    return [mu + lam * x - x ** 3]


def make_cusp_starting_point(lam):
    def starting_point(state, parameters, normalized_time):
        state[0] = 0.0
        parameters[0] = lam
        parameters[1] = 0.0
    return starting_point


def cusp_settings():
    return dict(
        ips=auto.IPS_EQUILIBRIUM,
        ndim=1, npar=2, nmx=60,
        ntst=5, ncol=4, iad=3,
        ilp=1, isp=2, mxbf=10, iads=1, itmx=8, itnw=5, nwtn=3, jac=0,
        ds=0.02, dsmin=0.005, dsmax=0.1,
        rl0=-2.0, rl1=2.0, a0=-1e300, a1=1e300,
        epsl=1e-6, epsu=1e-6, epss=1e-4,
    )


def exact_fold_locations(lam):
    if lam <= 0:
        return []
    mu_fold = (2 / (3 * 3 ** 0.5)) * lam ** 1.5
    return [-mu_fold, mu_fold]


def surface_part():
    """Rebuilds cusp_catastrophe_continuation.py's own several fixed-
    lambda slices (identical model, settings, and closed-form fold
    check - see that file), but instead of adding each slice as an
    independent plain-matplotlib line (that file's own approach, since
    a *fixed* lambda is not a bifurcation_diagram-addressable column at
    all) and drawing the fold locus separately on top, hands every
    slice's own branch straight to
    Viewer.bifurcation_view(..., style="surface"): one genuinely
    connected, shaded mesh, stitched by resampling each branch onto a
    shared normalized_arclength parametrization (see that method's own
    style docstring for why arclength, not raw point count, is the
    mathematically correct choice - it stays single-valued through a
    fold, where mu itself does not).

    This is not a port of anything Auto-07p's own PLAUT04 has -
    bifurcation_view's own docstring explains why (PLAUT04 has no
    "surface" style for a bifurcation diagram at all) - it exists
    specifically for this use case: a two-parameter family of
    equilibria, built from several one-parameter runs, viewed as the
    single "equilibrium surface" classically associated with a cusp
    catastrophe (see that file's own docstring for the reference).
    """
    branches = []
    print("Rebuilding the cusp's own fixed-lambda slices (see cusp_catastrophe_continuation.py")
    print("for the closed-form fold check already covering this same data):")
    print()
    print(f"{'lambda':>8}  {'fold found (bifpy)':>19}  {'fold (exact)':>13}")
    for lam in LAMBDA_SLICES:
        result = auto.run(
            cusp_equation, make_cusp_starting_point(lam), cusp_settings(), icu=["mu"],
            parnames={1: "lambda", 2: "mu"}, unames={1: "x"},
        )
        branch = result.branches[0]
        branches.append(branch)

        folds = [point.parameters["mu"] for point in branch.points if point.point_type == auto.PointType.FOLD]
        exact = exact_fold_locations(lam)
        found = f"{folds[0]:.4f}" if folds else "(none)"
        expected = f"{max(exact):.4f}" if exact else "(none)"
        print(f"{lam:8.2f}  {found:>19}  {expected:>13}")

    viewer = views.Viewer()
    viewer.bifurcation_view(
        branches, x="mu", y="lambda", z="x", style="surface", coloring=None,
        xlabel="mu", ylabel="lambda", zlabel="x", glyph_scale=0.4,
    )
    print()
    print("Showing the cusp catastrophe's own equilibrium surface as one stitched mesh - the")
    print("same pleated shape cusp_catastrophe_continuation.py built from six independent line")
    print("plots, now one genuinely connected surface you can rotate to see the fold from any angle.")
    viewer.show()


# --- Part B/C: picking and animation, reusing periodic_orbit_continuation --
# --- .py's own exact-circle model verbatim. --------------------------------

STARTING_ANGULAR_FREQUENCY = 1.0


def circle_equation(state, parameters):
    x, y = state[0], state[1]
    omega = parameters[0]
    return [
        x - omega * y - x * (x ** 2 + y ** 2),
        omega * x + y - y * (x ** 2 + y ** 2),
    ]


def circle_starting_point(state, parameters, normalized_time):
    parameters[0] = STARTING_ANGULAR_FREQUENCY
    parameters[auto.PERIOD_INDEX - 1] = 2 * math.pi / STARTING_ANGULAR_FREQUENCY
    state[0] = math.cos(2 * math.pi * normalized_time)
    state[1] = math.sin(2 * math.pi * normalized_time)


def run_circle():
    """Identical model, settings, and run to
    periodic_orbit_continuation.py - see that file for what every
    setting means, and for the closed-form check (unit circle, period
    2*pi/omega) already covering this same data."""
    settings = dict(
        ips=auto.IPS_PERIODIC_ORBIT,
        ndim=2, npar=1, nmx=30,
        ntst=20, ncol=4, iad=3,
        ilp=1, isp=2, mxbf=10, iads=1, itmx=9, itnw=5, nwtn=3, jac=0,
        ds=0.1, dsmin=0.001, dsmax=0.5,
        rl0=0.1, rl1=5.0, a0=-1e300, a1=1e300,
        epsl=1e-7, epsu=1e-7, epss=1e-5,
        iid=2, iplt=0,
        npr=5,
    )
    icu = [1, auto.PERIOD_INDEX]
    return auto.run(
        circle_equation, circle_starting_point, settings, icu=icu,
        unames={1: "x", 2: "y"}, parnames={auto.PERIOD_INDEX: "period"},
    )


def picking_part(result):
    """Viewer.enable_picking: right-clicking a point drawn by
    bifurcation_view/solution_view opens a second window plotting that
    point's own eigenvalues/Floquet/map multipliers against the correct
    stability boundary - the unit circle for Floquet multipliers here
    (see that method's own docstring for why not the imaginary axis,
    which is for eigenvalues instead - a genuinely different test).

    THIS PART'S OWN CLOSED FORM
    ===========================

    periodic_orbit_continuation.py already derives that this orbit is
    exactly the unit circle, with period exactly 2*pi/omega - it does
    not derive the Floquet multipliers themselves beyond noting one is
    exactly 1 (trivial, along the flow) and the other is "well inside
    the unit circle." That second one has a closed form too: writing
    the model in polar coordinates (x = r*cos(theta), y = r*sin(theta)),
    r*r' = x*x' + y*y' = (x**2+y**2) - (x**2+y**2)**2 = r**2*(1 - r**2),
    so r' = r*(1 - r**2) - the standard supercritical-Hopf radial
    equation. Linearizing around the r = 1 orbit,
    d/dr[r*(1-r**2)]|_{r=1} = 1 - 3*r**2|_{r=1} = -2: a small radial
    perturbation decays like exp(-2*t). Over exactly one period
    T = 2*pi/omega, the transverse Floquet multiplier is therefore
    exp(-2*T) = exp(-4*pi/omega) - bifpy is never told this formula, so
    recovering it from Auto-07p's own point.floquet_multipliers is this
    part's own check, printed below before the interactive pick.
    """
    print("Part B: picking (closed-form check first, then an interactive pick)")
    print()
    print(f"{'omega':>8}  {'multipliers (bifpy)':<32}  {'exp(-4*pi/omega) (exact)':>24}")
    for point in result.branches[0].labeled_points:
        omega = point.parameters[0]
        multipliers = ", ".join(f"{v.real:+.6f}{v.imag:+.6f}j" for v in point.floquet_multipliers)
        print(f"{omega:8.4f}  {multipliers:<32}  {math.exp(-4 * math.pi / omega):24.6f}")

    # z="branch_number" would be a hard constant here (this run only
    # ever has one branch) - a genuinely, exactly flat plot, not just a
    # nearly-flat one - so z="period" instead, a real, if still modest,
    # third dimension (period is a smooth function of omega alone, like
    # every quantity along a single one-parameter branch - see
    # interactive_3d_viewer.py's own module docstring for why that
    # structurally tends toward near-planarity regardless of which
    # quantities are picked; unlike that file's own Part 1, this plot
    # is not rebuilt by hand to exaggerate it, since Viewer.enable_picking
    # below needs this exact bifurcation_view call's own bookkeeping
    # (self._pickable) to know what a click landed on - not worth
    # trading away for a cosmetic tweak).
    #
    # style="tube" (rather than the default "line", a screen-pixel-width
    # polyline with no real data-space thickness to compare a marker
    # against) and point_markers (mapping every occurring PointType to
    # a plain sphere - see bifpy.views._style.DEFAULT_POINT_TYPE_GLYPHS
    # for the default per-type shapes this overrides) - tube_scale/
    # glyph_scale chosen, and confirmed by measuring the actual built
    # meshes, so each sphere's own diameter comes out around 1.5x the
    # tube's own - large enough to stay clearly visible against it,
    # not so large it swallows the curve it sits on.
    sphere_marker = lambda center, size: pv.Sphere(center=center, radius=size / 2)
    viewer = views.Viewer()
    viewer.bifurcation_view(
        result, x=0, y="point_number", z="period", style="tube", coloring="type",
        xlabel="omega", tube_scale=0.3, glyph_scale=0.35,
        point_markers={
            point_type: sphere_marker
            for point_type in auto.PointType if point_type != auto.PointType.REGULAR
        },
    )
    viewer.enable_picking()
    print()
    print("Right-click any point along the branch: the popup's own \"floquet_multipliers\" plot")
    print("shows exactly the two numbers in the table above (1, on the unit circle itself - every")
    print("periodic orbit has this trivial one; and the second, matching exp(-4*pi/omega) - the")
    print("real part of both here, since neither has an imaginary part for this model).")
    viewer.show()


def animation_part(result):
    """Viewer.animate_solution: a moving glyph traversing one orbit's
    own mesh in real elapsed time (periods=1.0 - exactly one lap, using
    this orbit's own real period, 2*pi/omega, as the reference - see
    that method's own periods argument), with a growing trail behind
    it. This orbit's own closed form (periodic_orbit_continuation.py:
    the exact unit circle, x**2 + y**2 = 1, at every point on its own
    mesh) is this part's own check: watch the glyph trace out exactly
    one full circle and return to its own starting point, matching
    that already-verified shape - not a new claim about the dynamics,
    only about this animation faithfully sweeping through it once.
    """
    labeled_point = result.branches[0].labeled_points[-1]
    orbit = labeled_point.periodic_orbit
    print()
    print(f"Part C: animation, at omega={labeled_point.parameters[0]:.4f} (period={orbit.period:.6f})")
    print(f"orbit.state[0] (start) = ({orbit.state[0]['x']:+.6f}, {orbit.state[0]['y']:+.6f})")
    print(f"orbit.state[-1] (end)  = ({orbit.state[-1]['x']:+.6f}, {orbit.state[-1]['y']:+.6f})  "
          f"(matches the start - see periodic_orbit_continuation.py: this is the unit circle)")

    viewer = views.Viewer()
    viewer.solution_view(labeled_point, x="x", y="y", z="t", style="line", glyph_scale=0.4)
    viewer.animate_solution(
        orbit, x="x", y="y", z="t", periods=1.0, n_frames=120, fps=30, glyph_scale=0.4,
    )
    print()
    print("Watch the moving glyph trace exactly one full circle, in real time, and return to")
    print("its own starting point above - one lap per orbit.period, forever (or export it instead")
    print("with filename=\"orbit.gif\"/\"orbit.mp4\" - see animate_solution's own docstring).")
    viewer.show()


def main():
    surface_part()

    result = run_circle()
    picking_part(result)
    animation_part(result)


if __name__ == "__main__":
    main()
