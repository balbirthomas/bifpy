"""Shared low-level rendering: drawing one curve - a solution branch,
or one overlaid orbit's own shape - as PyVista mesh(es), with
stability-dependent opacity and special-point glyphs, the actual
PyVista calls both Viewer.bifurcation_view and Viewer.solution_view
build on top of.

A bifurcation diagram's branches and a solution diagram's overlaid
orbits are drawn the same way once reduced to a sequence of (x, y, z)
coordinates plus parallel sequences of Stability/PointType/label
values - one curve at a time - which is exactly what draw_curve below
takes, so neither Viewer method needs its own copy of this rendering
logic.

Nothing in this module is part of bifpy's public API.
"""

import itertools

import numpy as np
import pyvista as pv

from bifpy import results
from bifpy.views import _style


def iter_runs(values):
    """Groups a sequence into maximal runs of consecutive equal
    values, yielding (value, start, stop) for each - stop - start is
    the run's own length, and values[start:stop] are all equal to
    value.

    Used to split a curve into separately-drawn segments wherever its
    own stability changes, since a single PyVista mesh/actor can only
    have one appearance for its whole length.

    :param values: Any sequence.
    :type values: collections.abc.Sequence
    :return: An iterator of (value, start, stop) triples covering the
        whole sequence, in order, with no gaps or overlaps.
    :rtype: collections.abc.Iterator[tuple]
    """
    start = 0
    for value, group in itertools.groupby(values):
        stop = start + sum(1 for _ in group)
        yield value, start, stop
        start = stop


_UNSTABLE_OPACITY = 0.4
_STABLE_OPACITY = 1.0


def _opacity_for(stability):
    """The opacity a run of points sharing one Stability is drawn
    with: full opacity for a known-stable run, or one whose stability
    was never evaluated at all (see results.Stability.NOT_EVALUATED -
    an algebraic system, which has no associated dynamics); reduced
    opacity for a known-unstable run.

    This is bifpy.views's own equivalent of bifpy.diagrams's solid/
    dashed line convention (see that package's own _curves.py) - a
    solid 3D tube or a dense point cloud has no natural way to be
    "dashed" the way a flat 2D line does, so reduced opacity is used
    instead, deliberately: unlike a dash pattern, opacity applies
    uniformly to every one of Viewer's own draw styles (line, tube, or
    point), not just to lines.
    """
    return _UNSTABLE_OPACITY if stability == results.Stability.UNSTABLE else _STABLE_OPACITY


def draw_curve(
    plotter,
    coordinates,
    stabilities,
    point_types,
    point_labels,
    *,
    color,
    style,
    point_markers,
    marker_colors,
    stability,
    label_points,
    **kwargs,
):
    """Draws one curve - a solution branch, or one overlaid orbit's
    own shape - as one or more PyVista meshes (split wherever
    stability changes, if stability is true), with any special point
    marked by its own 3D glyph, and any requested label added as 3D
    text next to its own point.

    :param plotter: The Plotter to draw onto.
    :type plotter: pyvista.Plotter
    :param coordinates: One (x, y, z) tuple per sample point along the
        curve, in drawing order.
    :type coordinates: collections.abc.Sequence[tuple[float, float, float]]
    :param stabilities: This curve's own Stability at each sample
        point, the same length and order as coordinates.
    :type stabilities: collections.abc.Sequence[results.Stability]
    :param point_types: This curve's own PointType at each sample
        point, the same length and order as coordinates - used to
        decide which points get a special-point glyph at all (a type
        mapped to None in point_markers gets none).
    :type point_types: collections.abc.Sequence[results.PointType]
    :param point_labels: This curve's own label at each sample point
        (0 for a point that was not saved as a labeled point - see
        results.SolutionPoint.label), the same length and order as
        coordinates - used only when label_points requests it.
    :type point_labels: collections.abc.Sequence[int]
    :param color: This curve's own color (from whichever category
        coloring assigned it - see _style.assign_category_colors - or
        a single fixed color if coloring is turned off).
    :type color: str
    :param style: How to draw the bulk of the curve: "line" (a thin
        polyline), "tube" (a solid 3D tube swept along the curve,
        radius chosen automatically from the curve's own scale - see
        _style.default_tube_radius), or "point" (a dense point cloud
        at every sample, with no connecting line at all).
    :type style: str
    :param point_markers: Overrides _style.DEFAULT_POINT_TYPE_GLYPHS
        for one or more PointType values.
    :type point_markers: collections.abc.Mapping | None
    :param marker_colors: Overrides color for a special point's own
        glyph, by PointType - used when coloring="type"; None to use
        this curve's own color for every glyph instead.
    :type marker_colors: collections.abc.Mapping[results.PointType, str] | None
    :param stability: Whether to split this curve into full/reduced
        opacity runs by its own stability, or draw it at one uniform
        opacity regardless.
    :type stability: bool
    :param label_points: Which of this curve's own labeled points to
        annotate with their own label number - True for all, a
        container of specific ints for only those, False for none.
    :type label_points: bool | collections.abc.Container[int]
    :param kwargs: Forwarded to every underlying plotter.add_mesh call
        for the curve's own bulk geometry (not its special-point
        glyphs or point labels).
    """
    if not coordinates:
        return

    points = np.asarray(coordinates, dtype=float)
    glyph_size = _style.default_glyph_size(coordinates)

    if style not in ("line", "tube", "point"):
        raise ValueError(f"style must be one of 'line', 'tube', or 'point', not {style!r}.")

    def add_bulk(start, stop):
        segment = points[start:stop]
        if style == "point" or len(segment) < 2:
            plotter.add_mesh(
                pv.PolyData(segment), style="points", render_points_as_spheres=True,
                point_size=10, color=color, **kwargs,
            )
            return
        line = pv.lines_from_points(segment)
        if style == "tube":
            line = line.tube(radius=_style.default_tube_radius(coordinates))
        plotter.add_mesh(line, color=color, **kwargs)

    if stability:
        for value, start, stop in iter_runs(stabilities):
            # A run drawn on its own would leave a visible gap where it
            # meets its predecessor - extending the slice back by one
            # sample (whenever this is not the curve's very first run)
            # makes adjacent runs meet exactly at the point where the
            # stability changed, matching bifpy.diagrams's own
            # equivalent rule.
            draw_start = start - 1 if start > 0 else start
            opacity_kwargs = dict(kwargs)
            opacity_kwargs["opacity"] = _opacity_for(value)
            segment = points[draw_start:stop]
            if style == "point" or len(segment) < 2:
                plotter.add_mesh(
                    pv.PolyData(segment), style="points", render_points_as_spheres=True,
                    point_size=10, color=color, **opacity_kwargs,
                )
            else:
                line = pv.lines_from_points(segment)
                if style == "tube":
                    line = line.tube(radius=_style.default_tube_radius(coordinates))
                plotter.add_mesh(line, color=color, **opacity_kwargs)
    else:
        add_bulk(0, len(points))

    draw_markers_and_labels(
        plotter, coordinates, point_types, point_labels,
        color=color, point_markers=point_markers, marker_colors=marker_colors,
        label_points=label_points, glyph_size=glyph_size,
    )


def draw_markers_and_labels(
    plotter, coordinates, point_types, point_labels, *,
    color, point_markers, marker_colors, label_points, glyph_size,
):
    """Marks each special point in coordinates with its own 3D glyph,
    and annotates any requested one with its own label number - the
    part of draw_curve's own job that is the same regardless of how
    the bulk curve itself was drawn (line, tube, point, or - see
    draw_surface - surface), factored out so draw_surface can reuse it
    without duplicating this logic.

    :param plotter: The Plotter to draw onto.
    :type plotter: pyvista.Plotter
    :param coordinates: One (x, y, z) tuple per sample point.
    :type coordinates: collections.abc.Sequence[tuple[float, float, float]]
    :param point_types: One results.PointType per sample point, same
        order as coordinates.
    :type point_types: collections.abc.Sequence[results.PointType]
    :param point_labels: One label (0 for unlabeled) per sample point,
        same order as coordinates.
    :type point_labels: collections.abc.Sequence[int]
    :param color: The glyph color to use wherever marker_colors does
        not override it for a given point's own type.
    :type color: str
    :param point_markers: Overrides _style.DEFAULT_POINT_TYPE_GLYPHS
        for one or more PointType values.
    :type point_markers: collections.abc.Mapping | None
    :param marker_colors: Overrides color for a special point's own
        glyph, by PointType; None to use color for every glyph.
    :type marker_colors: collections.abc.Mapping[results.PointType, str] | None
    :param label_points: Which points to annotate with their own label
        number - True for all, a container of specific ints for only
        those, False for none.
    :type label_points: bool | collections.abc.Container[int]
    :param glyph_size: The overall size to draw each glyph at - see
        _style.default_glyph_size.
    :type glyph_size: float
    """
    markers = dict(_style.DEFAULT_POINT_TYPE_GLYPHS)
    if point_markers:
        markers.update(point_markers)

    for index, point_type in enumerate(point_types):
        shape = markers.get(point_type)
        if shape is None:
            continue
        marker_color = color if marker_colors is None else marker_colors.get(point_type, color)
        glyph = shape(tuple(coordinates[index]), glyph_size)
        plotter.add_mesh(glyph, color=marker_color)

    if label_points:
        for index, label in enumerate(point_labels):
            if label == 0:
                continue
            if label_points is not True and label not in label_points:
                continue
            plotter.add_point_labels(
                [tuple(coordinates[index])], [str(label)], show_points=False, shape=None,
            )


def draw_surface(plotter, rows_of_coordinates, *, color, **kwargs):
    """Draws several solutions' own shapes stitched into one
    continuous swept sheet - bifpy.views's own equivalent of Auto-07p's
    PLAUT04's own "surface" style (confirmed directly in its own
    source, plaut04/src/solution.c++'s own drawABranchUsingSurface: it
    connects each pair of *consecutive* orbits' own corresponding mesh
    points into a strip, one pair at a time, the same idea this
    function implements using pyvista.StructuredGrid instead of a
    hand-built triangle strip).

    Unlike draw_curve, this only ever draws in a single color (real
    PLAUT04's own surface rendering does the same - one fixed
    material for the whole sheet) and does not vary opacity by
    stability - a single connected sheet spanning several solutions,
    each potentially with a different stability of its own, has no
    single well-defined "this run is stable" the way one solution
    (draw_curve's own case) or one bifurcation-diagram run does.

    :param plotter: The Plotter to draw onto.
    :type plotter: pyvista.Plotter
    :param rows_of_coordinates: One row per solution, each row a
        sequence of (x, y, z) tuples in mesh order - every row must be
        the same length (the same number of mesh points), since a
        structured grid needs a rectangular array; see
        Viewer.solution_view's own style argument for the ValueError
        this raises when that does not hold.
    :type rows_of_coordinates: collections.abc.Sequence[collections.abc.Sequence[tuple[float, float, float]]]
    :param color: The sheet's own single color.
    :type color: str
    :param kwargs: Forwarded to the underlying plotter.add_mesh call.
    :raises ValueError: if fewer than two rows are given (nothing to
        stitch together), or if the rows are not all the same length.
    """
    if len(rows_of_coordinates) < 2:
        raise ValueError(
            f"style=\"surface\" needs at least two solutions to stitch together into a "
            f"sheet, not {len(rows_of_coordinates)} - use style=\"line\"/\"tube\"/\"point\" "
            f"for a single solution instead."
        )
    mesh_sizes = {len(row) for row in rows_of_coordinates}
    if len(mesh_sizes) > 1:
        raise ValueError(
            f"style=\"surface\" needs every solution to have the same number of mesh "
            f"points to stitch them into a rectangular sheet - got sizes {sorted(mesh_sizes)}."
        )

    grid = np.asarray(rows_of_coordinates, dtype=float)
    surface = pv.StructuredGrid(grid[..., 0], grid[..., 1], grid[..., 2])
    plotter.add_mesh(surface, color=color, **kwargs)
