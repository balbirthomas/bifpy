"""Viewer.enable_picking's own support logic: resolving a picked 3D
position back to the results.SolutionPoint it came from, deciding
which stability-boundary convention its own eigenvalue/multiplier data
uses, and drawing both onto a pyvista.Chart2D.

Confirmed directly against Auto-07p's own PLAUT04 source
(plaut04/src/gmain.c++'s own lookForThePoint/writePickedPath, and
gmainqt.c++'s own popupFloquetMultiplierDialog): a click ray-picks a 3D
position, finds the *nearest already-drawn data point* to it by plain
Euclidean distance, then displays that data point's own eigenvalue/
Floquet/map multiplier data - with a unit circle drawn only for
Floquet/map multipliers (stability boundary abs(value) == 1), never for
eigenvalues (stability boundary Re(value) == 0 instead - the imaginary
axis, a different line entirely) - PLAUT04 itself never conflates the
two, since they are genuinely different tests (a continuous flow's own
linearization vs. a discrete iteration's).

nearest_source deliberately searches by plain position, the same way
PLAUT04's own lookForThePoint does, rather than through any VTK mesh/
point-id lookup: a "tube" or "surface" style's own mesh has many more
vertices than real data points (through extrusion or resampling - see
bifpy.views._curves), so raw mesh point identity does not correspond to
a real data point the way the original, undecorated coordinates always
do.

Nothing in this module is part of bifpy's public API.
"""

import numpy as np


def stability_data(point):
    """The one of point's own eigenvalues/floquet_multipliers/
    map_multipliers that is actually populated (results.SolutionPoint
    guarantees at most one of the three ever is, by problem type - see
    each field's own docstring), together with which stability-
    boundary convention it uses.

    :param point: The point to read stability data from.
    :type point: results.SolutionPoint
    :return: ("eigenvalues", point.eigenvalues) if populated (boundary:
        the imaginary axis, Re(value) == 0), ("floquet_multipliers",
        point.floquet_multipliers) or ("map_multipliers",
        point.map_multipliers) if populated instead (boundary: the
        unit circle, abs(value) == 1 - both share this same
        convention, see either field's own docstring), or (None, None)
        if point has none of the three (settings["iid"] was set down
        to 0 explicitly when it was computed - see
        results.SolutionPoint.eigenvalues for why that is not this
        setting's own default - or point's own problem type never
        reports any of them).
    :rtype: tuple[str | None, tuple[complex, ...] | None]
    """
    if point.eigenvalues is not None:
        return "eigenvalues", point.eigenvalues
    if point.floquet_multipliers is not None:
        return "floquet_multipliers", point.floquet_multipliers
    if point.map_multipliers is not None:
        return "map_multipliers", point.map_multipliers
    return None, None


def nearest_source(pickable, position):
    """The source object recorded closest to position, by plain
    Euclidean distance - see this module's own docstring for why a
    plain position search, not a mesh/point-id lookup.

    :param pickable: A sequence of (coordinate, source) pairs
        accumulated by Viewer.bifurcation_view/solution_view - see
        Viewer's own _pickable.
    :type pickable: collections.abc.Sequence[tuple[tuple[float, float, float], object]]
    :param position: The picked 3D position.
    :type position: collections.abc.Sequence[float]
    :return: The source paired with whichever coordinate is closest to
        position, or None if pickable is empty.
    """
    if not pickable:
        return None
    positions = np.array([coordinate for coordinate, _ in pickable], dtype=float)
    index = int(np.argmin(np.sum((positions - np.asarray(position, dtype=float)) ** 2, axis=1)))
    return pickable[index][1]


def point_label(point):
    """A short, human-readable identifier for point, used as the pick
    popup's own title: its branch/point number, plus its own label
    number and PointType if it was saved as a labeled point (see
    results.SolutionPoint.is_labeled)."""
    label = f"Branch {point.branch_number}, point {point.point_number}"
    if point.is_labeled:
        label += f" (label {point.label}, {point.point_type.name.replace('_', ' ').title()})"
    return label


_AXIS_LABELS = {
    "eigenvalues": ("Re(λ)", "Im(λ)"),
    "floquet_multipliers": ("Re(multiplier)", "Im(multiplier)"),
    "map_multipliers": ("Re(multiplier)", "Im(multiplier)"),
}

_BOUNDARY_NAMES = {
    "eigenvalues": "imaginary axis",
    "floquet_multipliers": "unit circle",
    "map_multipliers": "unit circle",
}


def redraw_pick_chart(chart, point):
    """Clears chart and redraws it for the just-picked point: its own
    eigenvalues/floquet_multipliers/map_multipliers (see stability_data)
    as marks in the complex plane, plus the matching stability
    boundary - the imaginary axis for eigenvalues, or the unit circle
    for Floquet/map multipliers (never both - see this module's own
    docstring for why these are kept genuinely distinct, following
    PLAUT04's own behavior) - or, if point has none of the three (or
    point itself is None - a bare orbit-shape was picked, with no
    owning SolutionPoint at all - see bifpy.views._data.Solution.source),
    a short explanatory message instead of an empty chart, so it is
    clear this is because the data was never computed, not because
    picking itself failed.

    :param chart: The chart to redraw - cleared first, regardless of
        what it held before.
    :type chart: pyvista.plotting.charts.Chart2D
    :param point: The picked point (see nearest_source), or None.
    :type point: results.SolutionPoint | None
    """
    chart.clear()
    kind, multipliers = stability_data(point) if point is not None else (None, None)

    if kind is None:
        chart.title = (
            f"{point_label(point)} - no eigenvalue/multiplier data (set "
            f"settings[\"iid\"] >= 1 on the run/restart call that produced it)"
            if point is not None else
            "No eigenvalue/multiplier data for this point."
        )
        return

    real = [value.real for value in multipliers]
    imag = [value.imag for value in multipliers]
    chart.scatter(real, imag, color="black", size=10, style="x", label=kind)

    if kind == "eigenvalues":
        span = max([abs(value) for value in imag] + [1.0]) * 1.2
        chart.line([0.0, 0.0], [-span, span], color="green", label=_BOUNDARY_NAMES[kind])
    else:
        angle = np.linspace(0.0, 2.0 * np.pi, 200)
        chart.line(np.cos(angle), np.sin(angle), color="green", label=_BOUNDARY_NAMES[kind])

    chart.x_label, chart.y_label = _AXIS_LABELS[kind]
    chart.title = f"{point_label(point)} - {kind.replace('_', ' ')}"
