"""Shared, private styling helpers for bifpy.views - the 3D
equivalent of bifpy.diagrams's own _style.py: which glyph shape marks
which kind of special point, how to pick colors that respect the
caller's own active matplotlib style (even though bifpy.views itself
renders with PyVista, not matplotlib), and how to size a tube or
glyph sensibly regardless of a model's own coordinate scale.

Nothing in this module is part of bifpy's public API - see
bifpy.views's own __init__.py for what is.
"""

import itertools

import matplotlib.pyplot as plt
import pyvista as pv

from bifpy import results

# --- Point-type glyph shapes --------------------------------------------

def _sphere(center, size):
    return pv.Sphere(center=center, radius=size / 2)


def _cube(center, size):
    return pv.Cube(center=center, x_length=size, y_length=size, z_length=size)


def _cone(center, size):
    return pv.Cone(center=center, height=size, radius=size / 2)


def _cylinder(center, size):
    return pv.Cylinder(center=center, radius=size / 2, height=size)


def _tetrahedron(center, size):
    return pv.Tetrahedron(center=center, radius=size / 2)


def _octahedron(center, size):
    return pv.Octahedron(center=center, radius=size / 2)


def _icosahedron(center, size):
    return pv.Icosahedron(center=center, radius=size / 2)


def _dodecahedron(center, size):
    return pv.Dodecahedron(center=center, radius=size / 2)


_PRIMARY_SHAPES = {
    results.PointType.BRANCH_POINT: _cube,
    results.PointType.FOLD: _cone,
    results.PointType.HOPF_BIFURCATION: _sphere,
    results.PointType.PERIOD_DOUBLING: _octahedron,
    results.PointType.TORUS: _icosahedron,
    results.PointType.END_POINT: _cylinder,
    results.PointType.ABNORMAL_TERMINATION: _tetrahedron,
    results.PointType.USER_SPECIFIED_VALUE: _dodecahedron,
}
"""The eight PointType values a user is most likely to actually
encounter, each given its own distinct 3D shape - see
DEFAULT_POINT_TYPE_GLYPHS for the full table, including the rarer
codimension-2/3 types this dict does not cover."""

_REMAINING_TYPES = [
    point_type for point_type in results.PointType
    if point_type not in _PRIMARY_SHAPES and point_type != results.PointType.REGULAR
]
_SHAPE_CYCLE = itertools.cycle(_PRIMARY_SHAPES.values())

DEFAULT_POINT_TYPE_GLYPHS = {
    results.PointType.REGULAR: None,
    **_PRIMARY_SHAPES,
    **{point_type: next(_SHAPE_CYCLE) for point_type in _REMAINING_TYPES},
}
"""bifpy.views's own default 3D glyph shape for each kind of special
point (see results.PointType), used by Viewer whenever a caller does
not override one via their own point_markers argument. Each value is a
callable(center, size) -> pyvista.PolyData - see this module's own
_sphere/_cube/... functions - or None (REGULAR), meaning no glyph is
drawn for an ordinary point (the same reasoning as
bifpy.diagrams.DEFAULT_POINT_TYPE_MARKERS: marking every one of the
possibly thousands of ordinary points a continuation computes would
overwhelm the very special points these markers exist to highlight).

Unlike bifpy.diagrams's own marker characters (flat 2D symbols, always
facing the viewer - fine in a 2D plot, but visually wrong once a scene
is actually rotated in 3D), these are genuine 3D solid shapes, which
look correct and consistently shaded from every viewing angle.

Only the eight most commonly encountered special-point types (see
_PRIMARY_SHAPES) get their own distinct shape - the remaining, rarer
codimension-2/3 types (the four strong resonances, the four fold/flip/
torus combinations, and so on) cycle through that same set of eight
shapes rather than each getting a unique one. This is a deliberate,
honest simplification, not an oversight: color already distinguishes
every PointType uniquely whenever coloring="type" is used (see
Viewer.bifurcation_view/solution_view), so shape only ever needs to be
a secondary, not-necessarily-unique visual cue for these rarer types.
"""


def glyph_at(point_type, point_markers, center, size):
    """Builds the 3D glyph mesh marking a point of point_type at
    center, or None if this point_type should not be marked at all.

    :param point_type: Which kind of point this is.
    :type point_type: results.PointType
    :param point_markers: Overrides DEFAULT_POINT_TYPE_GLYPHS for one
        or more point types - see Viewer.bifurcation_view/
        solution_view's own point_markers argument. A type mapped to
        None draws no glyph for that type at all.
    :type point_markers: collections.abc.Mapping | None
    :param center: The (x, y, z) coordinate to place the glyph at.
    :type center: tuple[float, float, float]
    :param size: The glyph's own overall diameter, in the same units
        as center - see default_glyph_size for a sensible scale-aware
        default.
    :type size: float
    :return: The glyph mesh, or None if point_type is not marked.
    :rtype: pyvista.PolyData | None
    """
    shapes = DEFAULT_POINT_TYPE_GLYPHS
    if point_markers:
        shapes = {**shapes, **point_markers}
    shape = shapes.get(point_type)
    if shape is None:
        return None
    return shape(center, size)


# --- Color resolution (mirrors bifpy.diagrams._style exactly) ----------

def resolve_color_list(color_list):
    """Returns color_list unchanged if the caller supplied one,
    otherwise the color sequence matplotlib's own currently active
    style is already using.

    Reading matplotlib's own active color cycle here - even though
    bifpy.views itself renders with PyVista, not matplotlib - is
    deliberate: matplotlib is already a required bifpy dependency
    regardless of whether PyVista is installed, and doing this means a
    caller who has set plt.style.use(...) gets *matching* default
    colors in both bifpy.diagrams's static plots and bifpy.views's
    interactive ones, rather than two independently-chosen palettes
    that happen to look different from each other by accident.

    :param color_list: A caller-supplied sequence of colors, or None
        to use the active matplotlib style's own cycle.
    :type color_list: collections.abc.Sequence[str] | None
    :return: color_list itself if not None, otherwise the active
        color cycle.
    :rtype: collections.abc.Sequence[str]
    """
    if color_list is not None:
        return color_list
    return plt.rcParams["axes.prop_cycle"].by_key()["color"]


def assign_category_colors(categories, color_list):
    """Assigns each distinct value appearing in categories its own
    color, drawn in turn from an endlessly repeated color_list, in the
    order each value is first seen - see
    bifpy.diagrams._style.assign_category_colors, whose own docstring
    this mirrors exactly (the algorithm itself has nothing
    PyVista-specific about it, so it is duplicated here rather than
    imported across the bifpy.diagrams/bifpy.views dependency
    boundary - see this module's own docstring for why that boundary
    is kept strict).

    :param categories: The category value for each point/curve to be
        colored, in drawing order.
    :type categories: collections.abc.Iterable
    :param color_list: Colors to cycle through - see
        resolve_color_list.
    :type color_list: collections.abc.Sequence[str]
    :return: A mapping from each distinct category value to its
        assigned color.
    :rtype: dict
    """
    palette = itertools.cycle(color_list)
    assigned = {}
    for category in categories:
        if category not in assigned:
            assigned[category] = next(palette)
    return assigned


# --- Scale-aware sizing --------------------------------------------------

def default_tube_radius(coordinates, scale=1.0):
    """A sensible default tube radius for a curve spanning
    coordinates, given as a fraction (2%) of that curve's own
    bounding-box diagonal - not a fixed absolute number, since a
    model's own coordinate scale varies wildly from one problem to the
    next (some in [0, 1], others in the hundreds), and a fixed radius
    would look far too thick for some models and invisibly thin for
    others.

    :param coordinates: One (x, y, z) tuple per sample point along the
        curve.
    :type coordinates: collections.abc.Sequence[tuple[float, float, float]]
    :param scale: A multiplier applied to this default (see
        Viewer.bifurcation_view/solution_view/animate_solution's own
        tube_scale) - 1.0 (the default) leaves the 2%-of-diagonal rule
        above unchanged; 0.5 halves it, 2.0 doubles it, and so on -
        scale-aware sizing stays scale-aware regardless of this value,
        since it is applied on top of, not instead of, the bounding-box
        fraction above.
    :type scale: float
    :return: A radius, in the same units as coordinates. 1.0 * scale if
        coordinates has fewer than two points, or if every point
        coincides (a zero-length curve, where no fraction of its own
        span means anything) - an arbitrary but harmless fallback,
        since there is no meaningful curve to size a tube against.
    :rtype: float
    """
    if len(coordinates) < 2:
        return 1.0 * scale
    xs, ys, zs = zip(*coordinates)
    diagonal = (
        (max(xs) - min(xs)) ** 2 + (max(ys) - min(ys)) ** 2 + (max(zs) - min(zs)) ** 2
    ) ** 0.5
    return (diagonal * 0.02 if diagonal > 0 else 1.0) * scale


def default_glyph_size(coordinates, scale=1.0):
    """A sensible default point-marker glyph size for a curve spanning
    coordinates - larger than default_tube_radius's own fraction (5%
    of the bounding-box diagonal rather than 2%), since a marker needs
    to stand out clearly against the curve/tube it sits on, not blend
    into it.

    :param scale: As default_tube_radius's own scale - a multiplier
        applied on top of the 5%-of-diagonal rule above (see
        Viewer.bifurcation_view/solution_view/animate_solution's own
        glyph_scale).
    :type scale: float
    """
    if len(coordinates) < 2:
        return 1.0 * scale
    xs, ys, zs = zip(*coordinates)
    diagonal = (
        (max(xs) - min(xs)) ** 2 + (max(ys) - min(ys)) ** 2 + (max(zs) - min(zs)) ** 2
    ) ** 0.5
    return (diagonal * 0.05 if diagonal > 0 else 1.0) * scale
