"""Shared low-level rendering: drawing one curve - a solution branch,
or one overlaid orbit's own shape - with stability-dependent line
style and special-point markers, the actual matplotlib calls both
bifpy.diagrams._bifurcation and bifpy.diagrams._solution build on top
of.

A bifurcation diagram's branches and a solution diagram's overlaid
orbits are drawn the same way once each is reduced to a sequence of
coordinates plus a parallel sequence of Stability/PointType/label
values - one curve at a time - which is exactly what draw_curve below
takes, so neither module needs its own copy of this drawing logic.

Nothing in this module is part of bifpy's public API.
"""

import itertools

from bifpy import results


def iter_runs(values):
    """Groups a sequence into maximal runs of consecutive equal
    values, yielding (value, start, stop) for each - stop - start is
    the run's own length, and values[start:stop] are all equal to
    value.

    Used to split a curve into separately-drawn segments wherever its
    own stability changes, since a single matplotlib line can only
    have one linestyle for its whole length.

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


def _linestyle_for(stability):
    """The line style a run of points sharing one Stability is drawn
    in: solid for a known-stable run, dashed for a known-unstable one,
    matching Auto-07p's own PLAUT/PLAUT04 convention. A run whose
    stability was never evaluated at all (an algebraic system, which
    has no associated dynamics - see Stability.NOT_EVALUATED) is drawn
    solid rather than dashed, since dashing is reserved for a run
    Auto-07p positively determined to be unstable, not one it never
    checked."""
    if stability == results.Stability.UNSTABLE:
        return "--"
    return "-"


def draw_curve(
    ax,
    coordinates,
    stabilities,
    point_types,
    point_labels,
    *,
    color,
    point_markers,
    marker_colors,
    stability,
    label_points,
    three_dimensional,
    stability_colors=None,
    **kwargs,
):
    """Draws one curve - a solution branch, or one overlaid orbit's
    own shape - as a sequence of same-colored line segments (split
    wherever stability changes, if stability is true), with any
    special point marked according to point_markers/marker_colors, and
    any requested label annotated next to its own point.

    :param ax: The Axes to draw onto (already resolved - see
        bifpy.diagrams._style.resolve_axes).
    :type ax: matplotlib.axes.Axes
    :param coordinates: One (x, y) or (x, y, z) tuple per sample point
        along the curve, in drawing order.
    :type coordinates: collections.abc.Sequence[tuple[float, ...]]
    :param stabilities: This curve's own Stability at each sample
        point, the same length and order as coordinates.
    :type stabilities: collections.abc.Sequence[results.Stability]
    :param point_types: This curve's own PointType at each sample
        point, the same length and order as coordinates - used to
        decide which points get a special-point marker at all (a type
        mapped to None in point_markers gets none).
    :type point_types: collections.abc.Sequence[results.PointType]
    :param point_labels: This curve's own label at each sample point
        (0 for a point that was not saved as a labeled point - see
        results.SolutionPoint.label), the same length and order as
        coordinates - used only when label_points requests an
        annotation.
    :type point_labels: collections.abc.Sequence[int]
    :param color: This curve's own line color (from whichever
        category coloring assigned it - see
        bifpy.diagrams._style.assign_category_colors - or a single
        fixed color if coloring is turned off).
    :type color: str
    :param point_markers: Which marker glyph marks each PointType (see
        bifpy.diagrams._style.DEFAULT_POINT_TYPE_MARKERS); a type
        mapped to None, or missing entirely, gets no marker of its
        own.
    :type point_markers: collections.abc.Mapping[results.PointType, str | None]
    :param marker_colors: Overrides color for a special point's own
        marker, by PointType - used when coloring="type"; None to use
        this curve's own color for every marker instead (every other
        coloring option, or coloring=None).
    :type marker_colors: collections.abc.Mapping[results.PointType, str] | None
    :param stability: Whether to split this curve into solid/dashed
        runs by its own stability, or draw it as one uniform style
        regardless.
    :type stability: bool
    :param label_points: Which of this curve's own labeled points to
        annotate with their own label number - True for all, a
        container of specific ints for only those, False for none.
    :type label_points: bool | collections.abc.Container[int]
    :param three_dimensional: Whether coordinates are (x, y, z)
        triples (True) or (x, y) pairs (False) - which matplotlib call
        signature to use.
    :type three_dimensional: bool
    :param stability_colors: Overrides color per run by its own
        Stability instead (see bifpy.diagrams._bifurcation.bifurcation_diagram's
        own coloring="stability") - a mapping with an entry for every
        results.Stability member; color, and marker_colors, are both
        ignored when this is given (every marker takes its own point's
        stability color instead - see stabilities above). None (every
        other coloring option) leaves color/marker_colors in charge, as
        before. Only meaningful together with stability=True - a
        single, undivided run has no per-stability color to pick.
    :type stability_colors: collections.abc.Mapping[results.Stability, str] | None
    :param kwargs: Forwarded to every underlying ax.plot call for the
        curve's own line segments (not its special-point markers or
        point labels, which always use point_markers's own marker and
        this function's own marker/annotation styling).
    """
    if not coordinates:
        return

    xs = [point[0] for point in coordinates]
    ys = [point[1] for point in coordinates]
    zs = [point[2] for point in coordinates] if three_dimensional else None

    def plot_args(start, stop):
        if three_dimensional:
            return (xs[start:stop], ys[start:stop], zs[start:stop])
        return (xs[start:stop], ys[start:stop])

    if stability:
        for value, start, stop in iter_runs(stabilities):
            # A run drawn on its own would leave a visible gap where it
            # meets its predecessor - extending the slice back by one
            # sample (whenever this is not the curve's very first run)
            # makes adjacent runs of differing stability meet exactly
            # at the point where the stability changed, rather than
            # stopping just short of it.
            draw_start = start - 1 if start > 0 else start
            run_color = stability_colors[value] if stability_colors is not None else color
            ax.plot(*plot_args(draw_start, stop), linestyle=_linestyle_for(value), color=run_color, **kwargs)
    else:
        ax.plot(*plot_args(0, len(xs)), color=color, **kwargs)

    for index, point_type in enumerate(point_types):
        marker = point_markers.get(point_type)
        if marker is None:
            continue
        if stability_colors is not None:
            marker_color = stability_colors[stabilities[index]]
        else:
            marker_color = color if marker_colors is None else marker_colors.get(point_type, color)
        if three_dimensional:
            ax.scatter([xs[index]], [ys[index]], [zs[index]], marker=marker, color=marker_color)
        else:
            ax.scatter([xs[index]], [ys[index]], marker=marker, color=marker_color)

    if label_points:
        for index, label in enumerate(point_labels):
            if label == 0:
                continue
            if label_points is not True and label not in label_points:
                continue
            if three_dimensional:
                ax.text(xs[index], ys[index], zs[index], str(label))
            else:
                ax.text(xs[index], ys[index], str(label))
