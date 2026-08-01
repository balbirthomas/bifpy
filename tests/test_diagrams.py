"""End-to-end test of bifpy.diagrams (Task #103 in docs/TODO.md):
bifurcation_diagram and solution_diagram, Auto-07p's own two
diagram types (PyPLAUT/PLAUT04's "Bifurcation"/"Solution" diagrams),
drawn with matplotlib.

matplotlib.use("Agg") is set before importing pyplot anywhere (via
bifpy.diagrams's own import of matplotlib.pyplot) so this suite never
needs a display, whether run locally or in a headless environment.

The models below are deliberately real, closed-form-understood systems
run through the actual bifpy.auto.run/restart path, not hand-built
results.* dataclasses - bifpy.diagrams only ever consumes what those
calls actually produce, so testing against synthetic objects could
silently drift from the real shapes without either the module or these
tests noticing.
"""

import math

import matplotlib
matplotlib.use("Agg")

import matplotlib.colors
import matplotlib.pyplot as plt
import pytest

from bifpy import auto, diagrams, results
from bifpy.diagrams import _curves, _style


@pytest.fixture(autouse=True)
def _close_figures_between_tests():
    """Every test below either omits ax entirely (letting
    bifpy.diagrams._style.resolve_axes fall back to
    matplotlib.pyplot.gca(), matplotlib's own "current axes"
    convention) or creates its own explicitly - closing every figure
    after each test keeps one test's own current axes from leaking
    into the next as a stale "current" one, which would otherwise make
    a later test's own default-axes behavior depend on test order."""
    yield
    plt.close("all")


# --- pure helpers - no Auto-07p run needed ---------------------------------

def test_iter_runs_groups_consecutive_equal_values():
    runs = list(_curves.iter_runs(["a", "a", "b", "b", "b", "a"]))
    assert runs == [("a", 0, 2), ("b", 2, 5), ("a", 5, 6)]


def test_iter_runs_handles_an_empty_sequence():
    assert list(_curves.iter_runs([])) == []


def test_assign_category_colors_reuses_a_color_for_a_repeated_category():
    assigned = _style.assign_category_colors([1, 2, 1, 3], ["red", "green"])
    assert assigned == {1: "red", 2: "green", 3: "red"}


# --- fixtures: a fold, a Hopf bifurcation, a periodic orbit, an algebraic point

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
    # see test_stop.py's own test_stop_stops_the_run_at_the_first_occurrence_of_a_type,
    # which relies on the exact same model for the exact same reason.
    return auto.run(
        _cusp_func, _cusp_stpnt, _cusp_settings(), icu=[1], parnames={1: "mu"},
    )


def _hopf_func(state, parameters):
    x, y = state[0], state[1]
    p = parameters[0]
    return [
        p * x - y - x * (x ** 2 + y ** 2),
        x + p * y - y * (x ** 2 + y ** 2),
    ]


def _hopf_stpnt(state, parameters, normalized_time):
    state[0] = 0.0
    state[1] = 0.0
    parameters[0] = -1.0


def _hopf_settings():
    return dict(
        ips=auto.IPS_EQUILIBRIUM,
        ndim=2, npar=1, nmx=50,
        ntst=20, ncol=4, iad=3,
        ilp=1, isp=2, mxbf=10, iads=1, itmx=9, itnw=5, nwtn=3, jac=0,
        ds=0.1, dsmin=0.001, dsmax=0.3,
        rl0=-1.0, rl1=1.0, a0=-1e300, a1=1e300,
        epsl=1e-7, epsu=1e-7, epss=1e-5,
    )


def _hopf_result():
    # Stability changes exactly at the Hopf bifurcation - the defining
    # feature of this model - giving a real stable/unstable split to
    # test the dashed-run logic against, not a branch that happens to
    # be uniformly stable throughout.
    return auto.run(_hopf_func, _hopf_stpnt, _hopf_settings(), icu=[1])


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
    )


def _periodic_orbit_result():
    # Two labeled points are guaranteed (start and end point at least)
    # - see test_periodic_orbit_continuation.py, which relies on the
    # same model for the same reason.
    icu = [1, auto.PERIOD_INDEX]
    return auto.run(
        _periodic_orbit_func, _periodic_orbit_stpnt, _periodic_orbit_settings(),
        icu=icu, unames={1: "x", 2: "y"},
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


# --- bifurcation_diagram ----------------------------------------------------

def test_bifurcation_diagram_default_columns_and_labels():
    result = _cusp_result()
    ax = diagrams.bifurcation_diagram(result)
    assert ax.get_xlabel() == "mu"  # a registered parname, not the PAR(1) placeholder
    assert ax.get_ylabel() == "solution_measure"
    assert len(ax.lines) > 0


def test_bifurcation_diagram_str_column_resolves_a_reserved_name():
    result = _cusp_result()
    ax = diagrams.bifurcation_diagram(result, x="mu", y="point_number")
    branch = result.branches[0]
    plotted_x = [value for line in ax.lines for value in line.get_xdata()]
    assert math.isclose(min(plotted_x), min(p.parameters[0] for p in branch.points), abs_tol=1e-9)


def test_bifurcation_diagram_str_column_falls_back_to_a_fixed_parameter():
    # "lambda" (PAR(2)) is held fixed throughout this run - not one of
    # icu's own continued parameters, so never resolvable through
    # SolutionBranch.__getitem__ itself - but its own constant value
    # is still recoverable from a labeled point's own all_parameters.
    result = auto.run(
        _cusp_func, _cusp_stpnt, _cusp_settings(), icu=[1],
        parnames={1: "mu", 2: "lambda"},
    )
    ax = diagrams.bifurcation_diagram(result, x="mu", y="lambda")
    plotted_y = [value for line in ax.lines for value in line.get_ydata()]
    assert all(math.isclose(value, 1.0, abs_tol=1e-9) for value in plotted_y)


def test_bifurcation_diagram_marks_the_fold():
    result = _cusp_result()
    ax = diagrams.bifurcation_diagram(result, coloring="type")
    assert any(p.point_type == results.PointType.FOLD for p in result.branches[0].points)
    # one scatter call per special point (see _curves.draw_curve) - at
    # least one must exist for the guaranteed fold.
    assert len(ax.collections) >= 1
    legend_labels = [text.get_text() for text in ax.get_legend().get_texts()]
    assert "Fold" in legend_labels


def test_bifurcation_diagram_type_coloring_is_a_fixed_mapping_not_draw_order():
    # A FOLD point's own marker color must be the same regardless of
    # what other point types happen to be drawn alongside it - unlike
    # assign_category_colors's own "first seen" scheme (still used by
    # coloring="branch"/"curve"), which would assign FOLD a different
    # color here than in a plot with no HOPF_BIFURCATION drawn first.
    cusp_result = _cusp_result()
    hopf_result = _hopf_result()
    assert any(p.point_type == results.PointType.FOLD for p in cusp_result.branches[0].points)
    assert any(p.point_type == results.PointType.HOPF_BIFURCATION for p in hopf_result.branches[0].points)

    ax_alone = diagrams.bifurcation_diagram(cusp_result, coloring="type")
    fold_color_alone = _style.DEFAULT_POINT_TYPE_COLORS[results.PointType.FOLD]
    assert any(
        c.get_facecolor()[0].tolist() == list(matplotlib.colors.to_rgba(fold_color_alone))
        for c in ax_alone.collections
    )

    plt.figure()  # a fresh current figure/axes - not the one just drawn on above
    ax_alongside_hopf = diagrams.bifurcation_diagram(
        [hopf_result.branches[0], cusp_result.branches[0]], coloring="type",
    )
    assert any(
        c.get_facecolor()[0].tolist() == list(matplotlib.colors.to_rgba(fold_color_alone))
        for c in ax_alongside_hopf.collections
    )


def test_bifurcation_diagram_type_coloring_curve_is_neutral():
    ax = diagrams.bifurcation_diagram(_cusp_result(), coloring="type")
    assert {line.get_color() for line in ax.lines} == {_style.NEUTRAL_CURVE_COLOR}


def test_bifurcation_diagram_point_colors_overrides_the_default():
    ax = diagrams.bifurcation_diagram(
        _cusp_result(), coloring="type", point_colors={results.PointType.FOLD: "#123456"},
    )
    assert any(
        c.get_facecolor()[0].tolist() == list(matplotlib.colors.to_rgba("#123456"))
        for c in ax.collections
    )


def test_bifurcation_diagram_stability_splits_into_solid_and_dashed_runs():
    result = _hopf_result()
    branch = result.branches[0]
    assert {p.stability for p in branch.points} == {
        results.Stability.STABLE, results.Stability.UNSTABLE,
    }

    ax = diagrams.bifurcation_diagram(result, stability=True)
    linestyles = {line.get_linestyle() for line in ax.lines}
    assert "-" in linestyles
    assert "--" in linestyles

    plt.figure()  # a fresh current figure/axes - not the one just drawn on above
    ax_uniform = diagrams.bifurcation_diagram(result, stability=False)
    assert {line.get_linestyle() for line in ax_uniform.lines} == {"-"}


def test_bifurcation_diagram_branch_coloring_reuses_a_color_for_a_repeated_branch_number():
    branch = _cusp_result().branches[0]
    ax_branch = diagrams.bifurcation_diagram([branch, branch], coloring="branch")
    plt.figure()  # a fresh current figure/axes - not the one just drawn on above
    ax_curve = diagrams.bifurcation_diagram([branch, branch], coloring="curve")

    branch_colors = {line.get_color() for line in ax_branch.lines}
    curve_colors = {line.get_color() for line in ax_curve.lines}
    # "branch" groups by branch_number (both entries share one, so one
    # color); "curve" is sequential by encounter order regardless (two
    # colors, even though it is the same branch object twice).
    assert len(branch_colors) == 1
    assert len(curve_colors) == 2


def test_bifurcation_diagram_curve_coloring_legend_reflects_draw_order_not_branch_number():
    # Two branches sharing one branch_number still get two distinct
    # legend entries under coloring="curve" (not both labeled with the
    # same shared branch_number, which would look like a duplicate).
    branch = _cusp_result().branches[0]
    ax = diagrams.bifurcation_diagram([branch, branch], coloring="curve")
    legend_labels = [text.get_text() for text in ax.get_legend().get_texts()]
    assert legend_labels == ["Curve 1", "Curve 2"]


def test_bifurcation_diagram_stability_coloring_uses_color_list_positionally():
    result = _cusp_result()
    assert any(p.stability.name == "UNSTABLE" for p in result.branches[0].points)
    assert any(p.stability.name == "STABLE" for p in result.branches[0].points)

    ax = diagrams.bifurcation_diagram(
        result, coloring="stability", color_list=["#012169", "#c8102e"],
    )
    colors = {line.get_color() for line in ax.lines}
    assert "#012169" in colors  # stable runs
    assert "#c8102e" in colors  # unstable runs


def test_bifurcation_diagram_stability_coloring_rejects_stability_false():
    with pytest.raises(ValueError, match="needs stability=True"):
        diagrams.bifurcation_diagram(_cusp_result(), coloring="stability", stability=False)


def test_bifurcation_diagram_stability_coloring_rejects_too_few_colors():
    with pytest.raises(ValueError, match="needs at least two colors"):
        diagrams.bifurcation_diagram(_cusp_result(), coloring="stability", color_list=["#012169"])


def test_bifurcation_diagram_rejects_an_unrecognized_coloring():
    with pytest.raises(ValueError, match="coloring must be one of"):
        diagrams.bifurcation_diagram(_cusp_result(), coloring="bogus")


def test_bifurcation_diagram_rejects_a_3d_request_onto_a_2d_axes():
    result = _cusp_result()
    ax = diagrams.bifurcation_diagram(result)
    with pytest.raises(ValueError, match="needs a 3D Axes"):
        diagrams.bifurcation_diagram(result, z="point_number", ax=ax)


def test_bifurcation_diagram_rejects_a_2d_request_onto_a_3d_axes():
    result = _cusp_result()
    ax_3d = diagrams.bifurcation_diagram(result, z="point_number")
    with pytest.raises(ValueError, match="ax is a 3D Axes"):
        diagrams.bifurcation_diagram(result, ax=ax_3d)


# --- solution_diagram --------------------------------------------------------

def test_solution_diagram_single_labeled_point_uses_its_own_periodic_orbit_shape():
    branch = _periodic_orbit_result().branches[0]
    point = branch.labeled_points[-1]
    ax = diagrams.solution_diagram(point, x="x", y="y")
    assert ax.get_xlabel() == "x"
    assert ax.get_ylabel() == "y"
    assert len(ax.lines[0].get_xdata()) == len(point.periodic_orbit.state)


def test_solution_diagram_defaults_to_overlaying_every_labeled_solution():
    branch = _periodic_orbit_result().branches[0]
    assert len(branch.labeled_points) >= 2

    ax_default = diagrams.solution_diagram(branch)
    plt.figure()  # a fresh current figure/axes - not the one just drawn on above
    ax_explicit_all = diagrams.solution_diagram(branch, labels=True)
    assert len(ax_default.lines) == len(ax_explicit_all.lines) == len(branch.labeled_points)


def test_solution_diagram_labels_selects_a_subset():
    branch = _periodic_orbit_result().branches[0]
    one_label = branch.labeled_points[0].label
    ax = diagrams.solution_diagram(branch, labels=[one_label])
    assert len(ax.lines) == 1


def test_solution_diagram_rejects_labels_for_a_single_solution():
    point = _periodic_orbit_result().branches[0].labeled_points[-1]
    with pytest.raises(ValueError, match="labels is only meaningful"):
        diagrams.solution_diagram(point, labels=True)


def test_solution_diagram_t_column_needs_a_real_mesh():
    point = _algebraic_result().branches[0].points[-1]
    diagrams.solution_diagram(point, x=0, y=0)  # no mesh, but no "t" requested: fine
    with pytest.raises(ValueError, match="needs a real mesh"):
        diagrams.solution_diagram(point, x="t", y=0)


def test_solution_diagram_bare_orbit_shape_carries_no_label():
    point = _periodic_orbit_result().branches[0].labeled_points[-1]
    assert point.label != 0

    ax_point = diagrams.solution_diagram(point, label_points=True)
    plt.figure()  # a fresh current figure/axes - not the one just drawn on above
    ax_bare_orbit = diagrams.solution_diagram(point.periodic_orbit, label_points=True)
    assert len(ax_point.texts) == 1
    assert len(ax_bare_orbit.texts) == 0


def test_solution_diagram_coloring_by_label_assigns_distinct_colors():
    branch = _periodic_orbit_result().branches[0]
    ax = diagrams.solution_diagram(branch, labels=True, coloring="label")
    colors = {line.get_color() for line in ax.lines}
    assert len(colors) == len(branch.labeled_points)


def test_solution_diagram_rejects_an_unrecognized_orbit_type():
    with pytest.raises(TypeError, match="orbit must be"):
        diagrams.solution_diagram(42)


def test_solution_diagram_type_coloring_is_a_fixed_mapping_not_draw_order():
    # Mirrors test_bifurcation_diagram_type_coloring_is_a_fixed_mapping_not_draw_order
    # - the same "same color regardless of what else is drawn alongside
    # it" guarantee, but exercised the way the demos actually call this
    # function: two separate calls sharing one Axes, not one combined
    # orbit argument.
    periodic_branch = _periodic_orbit_result().branches[0]
    hopf_branch = _hopf_result().branches[0]
    assert any(p.point_type == results.PointType.END_POINT for p in periodic_branch.points)
    assert any(p.point_type == results.PointType.HOPF_BIFURCATION for p in hopf_branch.points)
    end_point_color = _style.DEFAULT_POINT_TYPE_COLORS[results.PointType.END_POINT]

    ax_alone = diagrams.solution_diagram(periodic_branch, labels=True, coloring="type")
    assert any(
        c.get_facecolor()[0].tolist() == list(matplotlib.colors.to_rgba(end_point_color))
        for c in ax_alone.collections
    )

    ax_alongside_hopf = diagrams.solution_diagram(hopf_branch, labels=True, coloring="type")
    diagrams.solution_diagram(periodic_branch, labels=True, coloring="type", ax=ax_alongside_hopf)
    assert any(
        c.get_facecolor()[0].tolist() == list(matplotlib.colors.to_rgba(end_point_color))
        for c in ax_alongside_hopf.collections
    )


def test_solution_diagram_type_coloring_curve_is_neutral():
    ax = diagrams.solution_diagram(_periodic_orbit_result().branches[0], labels=True, coloring="type")
    assert {line.get_color() for line in ax.lines} == {_style.NEUTRAL_CURVE_COLOR}


def test_solution_diagram_point_colors_overrides_the_default():
    ax = diagrams.solution_diagram(
        _periodic_orbit_result().branches[0], labels=True, coloring="type",
        point_colors={results.PointType.END_POINT: "#123456"},
    )
    assert any(
        c.get_facecolor()[0].tolist() == list(matplotlib.colors.to_rgba("#123456"))
        for c in ax.collections
    )
