"""End-to-end test of bifpy.views (Task #103 in docs/TODO.md, "Phase
2"): Viewer, and the solution_view/bifurcation_view convenience
functions - Auto-07p's own PLAUT04 tool's direct equivalent, drawn
with PyVista.

pyvista.OFF_SCREEN is set to True before importing anything else that
touches PyVista, so this suite never needs a real display, whether run
locally or in a headless environment - confirmed directly (see
docs/TODO.md's own Task #103 "Phase 2" entry, point 19) that PyVista
falls back to genuine software rendering rather than merely failing
silently.

Verification here inspects the underlying PyVista scene object model
directly (actor count, actor.prop.color, the underlying mesh's own
point coordinates/bounds) rather than comparing rendered pixels - the
same discipline tests/test_diagrams.py already uses (inspecting
ax.lines/.get_color()/ax.collections/ax.texts rather than screenshots),
for the same reason: pixel comparison is fragile (anti-aliasing, font
and graphics-driver differences - already visible directly as
driver-fallback noise on stderr in this very environment), whereas the
object model is the thing bifpy.views actually controls.

The models below are the same real, closed-form-understood systems
tests/test_diagrams.py already uses, run through the actual
bifpy.auto.run path - not hand-built results.* dataclasses - for the
same reason: bifpy.views only ever consumes what those calls actually
produce.
"""

import math

import pyvista as pv
pv.OFF_SCREEN = True

import pytest

from bifpy import auto, results, views


# --- fixtures: a fold, a periodic orbit, an algebraic point -----------

def _cusp_func(state, parameters):
    x = state[0]
    mu, lam = parameters[0], parameters[1]
    return [mu + lam * x - x ** 3]


def _cusp_stpnt(state, parameters, normalized_time):
    state[0] = 0.0
    parameters[0] = 0.0
    parameters[1] = 1.0


def _cusp_settings():
    return dict(
        ips=auto.IPS_EQUILIBRIUM,
        ndim=1, npar=2, nmx=100,
        ntst=5, ncol=4, iad=3,
        ilp=1, isp=2, mxbf=10, iads=1, itmx=8, itnw=5, nwtn=3, jac=0,
        ds=0.01, dsmin=0.005, dsmax=0.1,
        rl0=-100.0, rl1=100.0, a0=-1e300, a1=1e300,
        epsl=1e-6, epsu=1e-6, epss=1e-4,
    )


def _cusp_result():
    # A fold (results.PointType.FOLD) is guaranteed along this branch -
    # see tests/test_diagrams.py's own _cusp_result, which relies on
    # the same model for the same reason.
    return auto.run(_cusp_func, _cusp_stpnt, _cusp_settings(), icu=[1], parnames={1: "mu"})


_STARTING_ANGULAR_FREQUENCY = 1.0


def _periodic_orbit_func(state, parameters):
    x, y = state[0], state[1]
    omega = parameters[0]
    return [
        x - omega * y - x * (x ** 2 + y ** 2),
        omega * x + y - y * (x ** 2 + y ** 2),
    ]


def _periodic_orbit_stpnt(state, parameters, normalized_time):
    parameters[0] = _STARTING_ANGULAR_FREQUENCY
    parameters[auto.PERIOD_INDEX - 1] = 2 * math.pi / _STARTING_ANGULAR_FREQUENCY
    state[0] = math.cos(2 * math.pi * normalized_time)
    state[1] = math.sin(2 * math.pi * normalized_time)


def _periodic_orbit_settings():
    return dict(
        ips=auto.IPS_PERIODIC_ORBIT,
        ndim=2, npar=1, nmx=30,
        ntst=20, ncol=4, iad=3,
        ilp=1, isp=2, mxbf=10, iads=1, itmx=9, itnw=5, nwtn=3, jac=0,
        ds=0.1, dsmin=0.001, dsmax=0.5,
        rl0=0.1, rl1=5.0, a0=-1e300, a1=1e300,
        epsl=1e-7, epsu=1e-7, epss=1e-5,
        npr=5,  # several labeled points, not just the first/last - see examples/manual's own van_der_pol_periodic_orbit.py for the same need
    )


def _periodic_orbit_result():
    icu = [1, auto.PERIOD_INDEX]
    return auto.run(
        _periodic_orbit_func, _periodic_orbit_stpnt, _periodic_orbit_settings(),
        icu=icu, unames={1: "x", 2: "y"}, parnames={auto.PERIOD_INDEX: "period"},
    )


def _algebraic_func(state, parameters):
    return [state[0] ** 2 - parameters[0]]


def _algebraic_stpnt(state, parameters, normalized_time):
    state[0] = 1.0
    parameters[0] = 1.0


def _algebraic_settings():
    return dict(
        ips=auto.IPS_ALGEBRAIC_SYSTEM,
        ndim=1, npar=1, nmx=20,
        ntst=20, ncol=4, iad=3,
        ilp=1, isp=2, iads=1, itmx=9, itnw=5, nwtn=3, jac=0,
        ds=0.1, dsmin=0.001, dsmax=0.5,
        rl0=0.0, rl1=10.0, a0=-1e300, a1=1e300,
        epsl=1e-7, epsu=1e-7, epss=1e-5,
    )


def _algebraic_result():
    return auto.run(_algebraic_func, _algebraic_stpnt, _algebraic_settings(), icu=[1])


# --- Viewer.bifurcation_view -------------------------------------------

def test_bifurcation_view_default_columns_and_labels():
    result = _cusp_result()
    viewer = views.Viewer()
    returned = viewer.bifurcation_view(result, x="mu", y="point_number", z="branch_number")
    assert returned is viewer  # methods return self, for chaining
    assert len(viewer.plotter.actors) > 0


def test_bifurcation_view_marks_the_fold_and_builds_a_legend():
    result = _cusp_result()
    assert any(p.point_type == results.PointType.FOLD for p in result.branches[0].points)

    viewer = views.Viewer()
    viewer.bifurcation_view(result, x="mu", y="point_number", z="branch_number", coloring="type")
    assert "bifpy_views_legend" in viewer.plotter.actors
    # at least one actor's own mesh should be the fold's own glyph shape
    # (a small pv.Cone, per _style.DEFAULT_POINT_TYPE_GLYPHS) rather
    # than the line/tube geometry - distinguished here by point count,
    # since a cone glyph and a ~100-point branch line have very
    # different sizes.
    glyph_candidates = [
        actor for actor in viewer.plotter.actors.values()
        if getattr(actor, "mapper", None) is not None and actor.mapper.dataset.n_points < 50
    ]
    assert len(glyph_candidates) >= 1


def test_bifurcation_view_rejects_an_unrecognized_coloring():
    with pytest.raises(ValueError, match="coloring must be one of"):
        views.Viewer().bifurcation_view(_cusp_result(), x=0, y=0, z=0, coloring="bogus")


def test_bifurcation_view_branch_coloring_reuses_a_color_for_a_repeated_branch_number():
    branch = _cusp_result().branches[0]

    viewer_branch = views.Viewer()
    viewer_branch.bifurcation_view([branch, branch], x=0, y=0, z=0, coloring="branch")
    line_colors = {
        tuple(actor.prop.color.float_rgb) for actor in viewer_branch.plotter.actors.values()
        if getattr(actor, "mapper", None) is not None and actor.mapper.dataset.n_points >= 50
    }

    viewer_curve = views.Viewer()
    viewer_curve.bifurcation_view([branch, branch], x=0, y=0, z=0, coloring="curve")
    curve_colors = {
        tuple(actor.prop.color.float_rgb) for actor in viewer_curve.plotter.actors.values()
        if getattr(actor, "mapper", None) is not None and actor.mapper.dataset.n_points >= 50
    }

    # "branch" groups by branch_number (both entries share one, so one
    # color); "curve" is sequential by encounter order regardless (two
    # colors, even though it is the same branch object twice) - the
    # same distinction tests/test_diagrams.py's own equivalent test
    # checks for bifpy.diagrams.bifurcation_diagram.
    assert len(line_colors) == 1
    assert len(curve_colors) == 2


# --- Overlay/clear behavior ----------------------------------------------

def test_same_method_called_twice_overlays_by_default():
    result = _cusp_result()
    viewer = views.Viewer()
    viewer.bifurcation_view(result, x=0, y=0, z=0)
    first_count = len(viewer.plotter.actors)
    viewer.bifurcation_view(result, x=0, y=0, z=0)
    # Not an exact doubling: the axes-bounds widget and the legend
    # (default coloring="type" draws one) are each a single actor that
    # gets removed and re-added on every call, not duplicated - only
    # the branch's own line/tube/glyph actors actually accumulate.
    # Strictly more content is still the right thing to check for.
    assert len(viewer.plotter.actors) > first_count


def test_switching_method_clears_by_default():
    result = _cusp_result()
    orbit = _periodic_orbit_result().branches[0].labeled_points[0]

    viewer = views.Viewer()
    viewer.bifurcation_view(result, x=0, y=0, z=0)
    viewer.solution_view(orbit, x=0, y=1, z="t")
    solution_only_count = len(viewer.plotter.actors)

    fresh = views.Viewer()
    fresh.solution_view(orbit, x=0, y=1, z="t")
    assert solution_only_count == len(fresh.plotter.actors)


def test_clear_argument_overrides_the_default_in_both_directions():
    result = _cusp_result()
    orbit = _periodic_orbit_result().branches[0].labeled_points[0]

    # clear=False forces an overlay across a type switch, even though
    # the default would have cleared.
    viewer = views.Viewer()
    viewer.bifurcation_view(result, x=0, y=0, z=0)
    after_bifurcation = len(viewer.plotter.actors)
    viewer.solution_view(orbit, x=0, y=1, z="t", clear=False)
    assert len(viewer.plotter.actors) > after_bifurcation

    # clear=True forces a reset even for a repeated same-type call,
    # even though the default would have overlaid.
    viewer2 = views.Viewer()
    viewer2.bifurcation_view(result, x=0, y=0, z=0)
    first_count = len(viewer2.plotter.actors)
    viewer2.bifurcation_view(result, x=0, y=0, z=0, clear=True)
    assert len(viewer2.plotter.actors) == first_count


# --- Viewer.solution_view -------------------------------------------------

def test_solution_view_single_labeled_point_uses_its_own_periodic_orbit_shape():
    branch = _periodic_orbit_result().branches[0]
    point = branch.labeled_points[-1]
    viewer = views.Viewer()
    viewer.solution_view(point, x="x", y="y", z="t")
    line_actors = [
        actor for actor in viewer.plotter.actors.values()
        if getattr(actor, "mapper", None) is not None and actor.mapper.dataset.n_points >= len(point.periodic_orbit.state)
    ]
    assert len(line_actors) >= 1


def test_solution_view_defaults_to_overlaying_every_labeled_solution():
    branch = _periodic_orbit_result().branches[0]
    assert len(branch.labeled_points) >= 2

    default_count = len(views.Viewer().solution_view(branch, x="x", y="y", z="t").plotter.actors)
    explicit_count = len(
        views.Viewer().solution_view(branch, x="x", y="y", z="t", labels=True).plotter.actors
    )
    assert default_count == explicit_count


def test_solution_view_labels_selects_a_subset():
    branch = _periodic_orbit_result().branches[0]
    one_label = branch.labeled_points[0].label
    all_count = len(views.Viewer().solution_view(branch, x="x", y="y", z="t", labels=True).plotter.actors)
    one_count = len(
        views.Viewer().solution_view(branch, x="x", y="y", z="t", labels=[one_label]).plotter.actors
    )
    assert one_count < all_count


def test_solution_view_rejects_labels_for_a_single_solution():
    point = _periodic_orbit_result().branches[0].labeled_points[-1]
    with pytest.raises(ValueError, match="labels is only meaningful"):
        views.Viewer().solution_view(point, x=0, y=1, z="t", labels=True)


def test_solution_view_t_column_needs_a_real_mesh():
    point = _algebraic_result().branches[0].points[-1]
    views.Viewer().solution_view(point, x=0, y=0, z=0)  # no mesh, but no "t" requested: fine
    with pytest.raises(ValueError, match="needs a real mesh"):
        views.Viewer().solution_view(point, x="t", y=0, z=0)


def test_solution_view_rejects_an_unrecognized_orbit_type():
    with pytest.raises(TypeError, match="orbit must be"):
        views.Viewer().solution_view(42, 0, 1, 2)


def test_solution_view_coloring_by_label_assigns_distinct_colors():
    branch = _periodic_orbit_result().branches[0]
    viewer = views.Viewer()
    viewer.solution_view(branch, x="x", y="y", z="t", labels=True, coloring="label")
    curve_colors = {
        tuple(actor.prop.color.float_rgb) for actor in viewer.plotter.actors.values()
        if getattr(actor, "mapper", None) is not None and actor.mapper.dataset.n_points > 10
    }
    assert len(curve_colors) == len(branch.labeled_points)


# --- Draw styles -----------------------------------------------------------

@pytest.mark.parametrize("style", ["line", "tube", "point"])
def test_every_line_tube_point_style_renders_on_both_methods(style):
    result = _cusp_result()
    point = _periodic_orbit_result().branches[0].labeled_points[0]

    bifurcation_viewer = views.Viewer()
    bifurcation_viewer.bifurcation_view(result, x=0, y=0, z=0, style=style)
    assert len(bifurcation_viewer.plotter.actors) > 0

    solution_viewer = views.Viewer()
    solution_viewer.solution_view(point, x=0, y=1, z="t", style=style)
    assert len(solution_viewer.plotter.actors) > 0


# --- Surface style: the shared resampling primitives themselves -----------

def test_normalized_arclength_is_monotonic_through_a_fold():
    from bifpy.views import _curves

    # A path that folds back on itself in x (the coordinate a naive,
    # non-arclength parametrization would get stuck on) - arclength
    # must still increase strictly at every step.
    coordinates = [(0, 0, 0), (1, 0, 0), (2, 0, 0), (1.5, 1, 0), (1, 2, 0)]
    parameter = _curves.normalized_arclength(coordinates)
    assert parameter[0] == 0.0
    assert parameter[-1] == 1.0
    assert all(later > earlier for earlier, later in zip(parameter, parameter[1:]))


def test_resample_curve_reproduces_exact_values_at_original_parameter_points():
    from bifpy.views import _curves

    parameter = [0.0, 0.25, 0.6, 1.0]
    coordinates = [(0.0, 1.0, 2.0), (1.0, 2.0, 3.0), (2.0, 1.0, 0.0), (3.0, 0.0, -1.0)]
    resampled = _curves.resample_curve(parameter, coordinates, parameter)
    for original, row in zip(coordinates, resampled):
        assert all(math.isclose(a, b) for a, b in zip(original, row))


# --- Surface style: solution_view -----------------------------------------

def test_solution_view_surface_style_stitches_every_labeled_orbit_into_one_sheet():
    branch = _periodic_orbit_result().branches[0]
    mesh_size = len(branch.labeled_points[0].periodic_orbit.state)
    assert all(len(point.periodic_orbit.state) == mesh_size for point in branch.labeled_points)

    viewer = views.Viewer()
    viewer.solution_view(branch, x="x", y="y", z="t", labels=True, style="surface")
    surface_actors = [
        actor for actor in viewer.plotter.actors.values()
        if getattr(actor, "mapper", None) is not None
        and actor.mapper.dataset.n_points == mesh_size * len(branch.labeled_points)
    ]
    assert len(surface_actors) == 1


def test_solution_view_surface_style_resample_argument_controls_resolution():
    branch = _periodic_orbit_result().branches[0]
    viewer = views.Viewer()
    viewer.solution_view(branch, x="x", y="y", z="t", labels=True, style="surface", resample=30)
    surface_actors = [
        actor for actor in viewer.plotter.actors.values()
        if getattr(actor, "mapper", None) is not None
        and actor.mapper.dataset.n_points == 30 * len(branch.labeled_points)
    ]
    assert len(surface_actors) == 1


def test_solution_view_surface_style_rejects_coloring():
    point = _periodic_orbit_result().branches[0].labeled_points[0]
    with pytest.raises(ValueError, match="coloring, which distinguishes"):
        views.Viewer().solution_view(
            point, x=0, y=1, z="t", labels=None, style="surface", coloring="type",
        )


def test_solution_view_surface_style_needs_at_least_two_solutions():
    point = _periodic_orbit_result().branches[0].labeled_points[0]
    with pytest.raises(ValueError, match="needs at least two solutions"):
        views.Viewer().solution_view(point, x=0, y=1, z="t", style="surface")


def test_draw_surface_rejects_mismatched_row_lengths():
    from bifpy.views import _curves

    with pytest.raises(ValueError, match="resampled onto the same shared"):
        _curves.draw_surface(
            views.Viewer().plotter,
            [[(0, 0, 0), (1, 1, 1)], [(0, 0, 1), (1, 1, 2), (2, 2, 2)]],
            color="red",
        )


# --- Surface style: bifurcation_view (a genuine bifpy extension, not a ----
# --- PLAUT04 port - see Viewer.bifurcation_view's own style docstring) ----

def _cusp_slice_result(lam):
    """One equilibrium continuation of the cusp normal form
    (mu + lambda*x - x**3 = 0) in mu, at a fixed value of lambda - used
    to build several "slices" of the classic cusp catastrophe surface,
    the same real use case examples/manual/cusp_catastrophe_continuation.py
    already builds (there, by hand, from several independent line
    plots rather than one genuinely stitched surface)."""
    def equation(state, parameters):
        x = state[0]
        mu, lambda_ = parameters[0], parameters[1]
        return [mu + lambda_ * x - x ** 3]

    def starting_point(state, parameters, normalized_time):
        state[0] = 0.0
        parameters[0] = 0.0
        parameters[1] = lam

    settings = dict(
        ips=auto.IPS_EQUILIBRIUM,
        ndim=1, npar=2, nmx=60,
        ntst=5, ncol=4, iad=3,
        ilp=1, isp=2, mxbf=10, iads=1, itmx=8, itnw=5, nwtn=3, jac=0,
        ds=0.02, dsmin=0.005, dsmax=0.1,
        rl0=-2.0, rl1=2.0, a0=-1e300, a1=1e300,
        epsl=1e-6, epsu=1e-6, epss=1e-4,
    )
    return auto.run(
        equation, starting_point, settings, icu=[1],
        parnames={1: "mu", 2: "lambda"}, unames={1: "x"},
    )


def test_bifurcation_view_surface_style_stitches_several_branches_via_arclength():
    branches = [_cusp_slice_result(lam).branches[0] for lam in (-0.5, 0.5, 1.5)]
    point_counts = [len(branch.points) for branch in branches]
    assert len(set(point_counts)) > 1  # genuinely different raw counts - resampling is doing real work

    viewer = views.Viewer()
    viewer.bifurcation_view(branches, x="mu", y="lambda", z="x", style="surface", coloring=None)
    expected_points = min(point_counts) * len(branches)
    surface_actors = [
        actor for actor in viewer.plotter.actors.values()
        if getattr(actor, "mapper", None) is not None
        and actor.mapper.dataset.n_points == expected_points
    ]
    assert len(surface_actors) == 1


def test_bifurcation_view_surface_style_resolves_a_fixed_parameter_as_an_axis():
    # "lambda" is held fixed for each individual run (not one of icu's
    # own continued parameters) - this is exactly the gap found and
    # fixed (_data._fixed_parameter_column) while building this
    # feature: without it, this call would raise KeyError instead.
    branches = [_cusp_slice_result(lam).branches[0] for lam in (-0.5, 0.5)]
    viewer = views.Viewer()
    viewer.bifurcation_view(branches, x="mu", y="lambda", z="x", style="surface", coloring=None)
    surface_actor = next(
        actor for actor in viewer.plotter.actors.values()
        if getattr(actor, "mapper", None) is not None and actor.mapper.dataset.n_points > 10
    )
    lambda_values = sorted(set(round(v, 6) for v in surface_actor.mapper.dataset.points[:, 1]))
    assert lambda_values == [-0.5, 0.5]


def test_bifurcation_view_surface_style_rejects_coloring():
    branches = [_cusp_slice_result(lam).branches[0] for lam in (-0.5, 0.5)]
    with pytest.raises(ValueError, match="coloring, which distinguishes"):
        views.Viewer().bifurcation_view(branches, x="mu", y="lambda", z="x", style="surface")


def test_bifurcation_view_surface_style_needs_at_least_two_branches():
    branch = _cusp_result().branches[0]
    with pytest.raises(ValueError, match="needs at least two branches"):
        views.Viewer().bifurcation_view(branch, x=0, y=0, z=0, style="surface", coloring=None)


# --- Free functions (Design B: always fresh) ------------------------------

def test_free_functions_return_a_fresh_viewer_each_time():
    result = _cusp_result()
    first = views.bifurcation_view(result, 0, 0, 0)
    second = views.bifurcation_view(result, 0, 0, 0)
    assert isinstance(first, views.Viewer)
    assert first is not second
    # each is independently fresh - not accumulating onto a shared,
    # remembered "current" viewer the way a future Design A extension
    # might (see docs/TODO.md's own Task #103 "Phase 2" entry, point 18).
    assert len(first.plotter.actors) == len(second.plotter.actors)


def test_free_function_kwargs_reach_the_view_method_not_the_plotter_constructor():
    # A regression test for a real bug found while smoke-testing this
    # module: free-function kwargs must reach Viewer.bifurcation_view
    # itself, not be blindly forwarded to both it and pyvista.Plotter's
    # own constructor (which would raise a TypeError for a mismatched
    # argument like "coloring").
    result = _cusp_result()
    viewer = views.bifurcation_view(result, 0, 0, 0, coloring="branch")
    assert len(viewer.plotter.actors) > 0
