"""bifpy.diagrams.bifurcation_diagram: Auto-07p's own bifurcation
diagram - a computed quantity plotted against a continuation
parameter, across one or more solution branches - the direct
equivalent of Auto-07p's own PyPLAUT/PLAUT04 tools' "Bifurcation"
diagram type (see the manual's "Plotting Tool" chapter), built on
matplotlib instead of Tk/Qt.
"""

from matplotlib.lines import Line2D

from bifpy import results
from bifpy.diagrams import _curves, _style


def _branches(result):
    """Normalizes bifurcation_diagram's own result argument to a
    plain tuple of SolutionBranch, regardless of which of its three
    accepted shapes was given."""
    if isinstance(result, results.ContinuationResult):
        return result.branches
    if isinstance(result, results.SolutionBranch):
        return (result,)
    return tuple(result)


def _resolve_column(branch, key):
    """Resolves one of bifurcation_diagram's own x/y/z arguments to a
    plain tuple of numbers, one per point in branch, in branch order.

    An int indexes branch's own points' continued parameters
    (results.SolutionPoint.parameters) directly, positionally - not
    through SolutionBranch.__getitem__, whose own int key means "the
    point at this position", a different thing entirely. A str is
    resolved through SolutionBranch.__getitem__ itself first, which
    already knows how to look up a parameter or state name, or one of
    the reserved solution_measure/point_number/label/branch_number
    names - falling back, if that fails, to a parameter that was held
    *fixed* for this branch's own entire run (see _fixed_column below
    for why this fallback is mathematically sound, not a workaround -
    the same fallback bifpy.views's own equivalent resolver uses, kept
    consistent between the two).

    :param branch: The branch to read a column from.
    :type branch: results.SolutionBranch
    :param key: Which column - see bifurcation_diagram's own x/y/z.
    :type key: int | str
    :return: One value per point in branch, in branch order.
    :rtype: tuple[float, ...]
    """
    if isinstance(key, str):
        try:
            return branch[key]
        except KeyError:
            return _fixed_column(branch, key)
    return tuple(point.parameters[key] for point in branch.points)


def _fixed_column(branch, key):
    """Resolves key against a parameter that was held fixed for the
    whole run that produced branch (registered via parnames=, but not
    one of icu's own continued parameters - see
    results.SolutionPoint.all_parameters).

    all_parameters is only populated for labeled points, not every
    point - so this cannot simply read the value off every point the
    way a continued parameter or state value can. It does not need to:
    a parameter Auto-07p is holding fixed for this run is, by
    construction, exactly the same number at every point on the branch
    (that is what "fixed", as opposed to "continued", means) - so this
    looks the value up on whichever labeled point happens to have
    all_parameters populated (branch start/end points almost always
    do), and broadcasts that one value across every point.

    :param branch: The branch to read a fixed parameter's own value
        from.
    :type branch: results.SolutionBranch
    :param key: The fixed parameter's own registered name.
    :type key: str
    :raises KeyError: if key does not match any name available on
        branch at all.
    :return: key's own single fixed value, repeated once per point in
        branch.
    :rtype: tuple[float, ...]
    """
    for point in branch.points:
        if point.all_parameters is not None and key in point.all_parameters.names:
            value = point.all_parameters[key]
            return tuple(value for _ in branch.points)
    raise KeyError(
        f"{key!r} is not one of this branch's own parameter or state names, one of the "
        f"reserved names (solution_measure/point_number/label/branch_number), or a fixed "
        f"parameter's own name found on any of its own labeled points (see "
        f"SolutionPoint.all_parameters) - check the name was registered via parnames= on "
        f"the run/restart call that produced this branch."
    )


def _column_label(key, branches):
    """A human-readable axis label for one of bifurcation_diagram's
    own resolved x/y/z arguments, used whenever the caller does not
    override it with their own xlabel/ylabel/zlabel.

    A str key's own name is used directly. An int key's own real name
    is looked up from the data itself (results.NamedValues.names of
    the first point found in branches, if any have points) - a real
    parnames-registered name if one was given to the run/restart call
    that produced this data, or Auto-07p's own auto-generated
    placeholder otherwise (see results.NamedValues) - falling back to
    that same placeholder convention, using Auto-07p's own 1-based
    PAR(*) numbering, only when branches holds no points at all to
    look a name up in.
    """
    if isinstance(key, str):
        return key
    for branch in branches:
        if branch.points:
            return branch.points[0].parameters.names[key]
    return f"PAR({key + 1})"


def bifurcation_diagram(
    result,
    x=0,
    y="solution_measure",
    z=None,
    *,
    ax=None,
    stability=True,
    coloring="type",
    color_list=None,
    point_markers=None,
    point_colors=None,
    label_points=False,
    legend=True,
    xlabel=None,
    ylabel=None,
    zlabel=None,
    **kwargs,
):
    """Plots a bifurcation diagram: a computed quantity against a
    continuation parameter, across one or more solution branches -
    Auto-07p's own PyPLAUT/PLAUT04 "Bifurcation" diagram type (see the
    manual's "Plotting Tool" chapter), drawn with matplotlib.

    Every point on every branch is drawn as part of a continuous
    curve, split into solid (stable) and dashed (unstable) runs
    wherever its own results.SolutionPoint.stability changes (see
    stability below) - Auto-07p's own PLAUT/PLAUT04 convention - with
    special points (folds, Hopf bifurcations, branch points, and so
    on - see results.PointType) additionally marked with their own
    symbol (see point_markers).

    Example: plot the default bifurcation diagram for a completed run,
    then overlay a second run's own branches on the same axes and save
    the result::

        import bifpy.diagrams as diagrams

        ax = diagrams.bifurcation_diagram(result)
        diagrams.bifurcation_diagram(other_result, ax=ax, coloring="branch")
        ax.figure.savefig("bifurcation.pdf")

    :param result: The branch(es) to plot. A ContinuationResult
        contributes every one of its own branches.
    :type result: results.ContinuationResult | results.SolutionBranch | collections.abc.Sequence[results.SolutionBranch]
    :param x: The horizontal axis. An int selects a 0-indexed position
        in each point's own continued parameters
        (results.SolutionPoint.parameters); a str is resolved first
        against a parameter or state name, then against one of the
        reserved names "solution_measure"/"point_number"/"label"/
        "branch_number" (see results.SolutionBranch.__getitem__).
    :type x: int | str
    :param y: The vertical axis, same resolution rules as x. Defaults
        to Auto-07p's own solution measure (its L2-norm column),
        matching a bifurcation diagram's usual default.
    :type y: int | str
    :param z: The depth axis, same resolution rules as x. None (the
        default) draws a 2D diagram; giving z draws a 3D one, on a
        mpl_toolkits.mplot3d.Axes3D.
    :type z: int | str | None
    :param ax: Draw onto this existing Axes instead of resolving one
        automatically (see bifpy.diagrams._style.resolve_axes) - must
        already be a 3D Axes if z is given, a 2D one otherwise.
    :type ax: matplotlib.axes.Axes | None
    :param stability: Whether to draw unstable runs dashed (Auto-07p's
        own convention) rather than every point in one uniform style
        regardless of its own stability.
    :type stability: bool
    :param coloring: How to assign colors from color_list: "branch" by
        results.SolutionBranch.branch_number (branches sharing a
        number get the same color), "curve" sequentially in the order
        branches were drawn (always distinct, even if two branches
        happen to share a branch_number), "type", which colors each
        special point's own marker by its results.PointType instead
        (see point_colors for the fixed color each type gets, and why
        it is not drawn from color_list the way "branch"/"curve" are),
        leaving the curve itself a single neutral color (see
        bifpy.diagrams._style.NEUTRAL_CURVE_COLOR), or
        "stability", which colors each solid/dashed run directly by
        its own results.Stability (color_list[0] for stable runs,
        color_list[1] for unstable ones - Auto-07p's own PLAUT04
        convention, confirmed directly in its own manual: "blue is
        stable, and red is unstable" - not a claim about bifurcation
        diagrams generally, just this one tool's own choice) - needs
        stability=True (a single, undivided run has no per-stability
        color to pick) and at least two colors in color_list. None
        draws everything - curve and every marker - in a single color.
    :type coloring: str | None
    :param color_list: Colors to cycle through for coloring. None (the
        default) uses matplotlib's own currently active color cycle
        (see bifpy.diagrams._style.resolve_color_list), so a diagram's
        default coloring follows whatever style is already active
        rather than a fixed palette bifpy chooses. For
        coloring="stability" specifically, exactly the first two
        entries are used, positionally (stable, then unstable) - not
        cycled through per-category the way every other coloring
        option uses it.
    :type color_list: collections.abc.Sequence[str] | None
    :param point_markers: Overrides the default marker symbol used for
        one or more results.PointType values (see
        bifpy.diagrams._style.DEFAULT_POINT_TYPE_MARKERS for the
        defaults) - a type mapped to None draws no marker for that
        type at all. Unlisted types keep their own default.
    :type point_markers: collections.abc.Mapping[results.PointType, str | None] | None
    :param point_colors: Overrides the default color used for one or
        more results.PointType values under coloring="type" (see
        bifpy.diagrams._style.DEFAULT_POINT_TYPE_COLORS for the
        defaults - a fixed mapping, not color_list: the same point
        type always gets the same color, in any figure, regardless of
        what else is being plotted alongside it). Unlisted types keep
        their own default. Has no effect under any other coloring
        option. Ignored for a type not otherwise given a marker at all
        (results.PointType.REGULAR by default - see point_markers).
    :type point_colors: collections.abc.Mapping[results.PointType, str] | None
    :param label_points: Annotates a point with its own label number
        (results.SolutionPoint.label) next to its marker. True for
        every labeled point; a container of ints for only those
        specific labels (Auto-07p's own "SPEC"/explicit-list
        selection); False (the default) for none.
    :type label_points: bool | collections.abc.Container[int]
    :param legend: Whether to draw a legend for the active coloring -
        has no effect when coloring is None, since there is then only
        one color to show.
    :type legend: bool
    :param xlabel: Overrides the x axis label that would otherwise be
        derived from the resolved x column's own name. Applied via
        ax.set_xlabel itself, so a caller's own later
        ax.set_xlabel(...) call on the returned Axes overrides this
        exactly as it would for any other matplotlib plot - never
        drawn as a separate text artist, which a later ax.set_xlabel
        call would then leave behind rather than replace.
    :type xlabel: str | None
    :param ylabel: As xlabel, for the y axis.
    :type ylabel: str | None
    :param zlabel: As xlabel, for the z axis - only meaningful when z
        is given.
    :type zlabel: str | None
    :param kwargs: Forwarded to every underlying matplotlib call that
        draws a branch's own curve (not its special-point markers or
        point labels), so ordinary matplotlib styling (linewidth,
        alpha, zorder, ...) is available without bifpy needing its own
        named parameter for each one.
    :return: The Axes drawn on - this function never calls
        matplotlib.pyplot.show() itself, so a caller controls when (or
        whether) anything is actually displayed, matching Auto-07p's
        own plot(hide=True) convention.
    :rtype: matplotlib.axes.Axes
    :raises ValueError: if coloring is not one of "branch", "type",
        "curve", "stability", or None; if coloring="stability" is
        given together with stability=False, or with fewer than two
        colors in color_list; or if ax was given but does not match
        z's own 2D/3D requirement (see bifpy.diagrams._style.resolve_axes).
    """
    if coloring not in ("branch", "type", "curve", "stability", None):
        raise ValueError(
            f"coloring must be one of 'branch', 'type', 'curve', 'stability', or None, "
            f"not {coloring!r}."
        )
    if coloring == "stability" and not stability:
        raise ValueError(
            "coloring=\"stability\" needs stability=True (its own default) - a single, "
            "undivided run (stability=False) has no per-stability color to pick."
        )

    branches = _branches(result)
    three_dimensional = z is not None
    ax = _style.resolve_axes(ax, three_dimensional)
    color_list = _style.resolve_color_list(color_list)
    if coloring == "stability" and len(color_list) < 2:
        raise ValueError(
            f"coloring=\"stability\" needs at least two colors in color_list (stable, then "
            f"unstable) - got {len(color_list)}."
        )
    markers = dict(_style.DEFAULT_POINT_TYPE_MARKERS)
    if point_markers:
        markers.update(point_markers)
    point_type_colors = dict(_style.DEFAULT_POINT_TYPE_COLORS)
    if point_colors:
        point_type_colors.update(point_colors)

    if coloring == "branch":
        line_colors = _style.assign_category_colors(
            (branch.branch_number for branch in branches), color_list
        )
    elif coloring == "curve":
        line_colors = _style.assign_category_colors(range(len(branches)), color_list)

    if coloring == "type":
        special_types = dict.fromkeys(
            point.point_type
            for branch in branches
            for point in branch.points
            if markers.get(point.point_type) is not None
        )
        marker_colors = {point_type: point_type_colors[point_type] for point_type in special_types}
    else:
        marker_colors = None

    if coloring == "stability":
        stability_colors = {
            results.Stability.STABLE: color_list[0],
            results.Stability.NOT_EVALUATED: color_list[0],
            results.Stability.UNSTABLE: color_list[1],
        }
    else:
        stability_colors = None

    for index, branch in enumerate(branches):
        if coloring == "branch":
            line_color = line_colors[branch.branch_number]
        elif coloring == "curve":
            line_color = line_colors[index]
        elif coloring == "type":
            line_color = _style.NEUTRAL_CURVE_COLOR
        else:
            line_color = color_list[0]

        xs = _resolve_column(branch, x)
        ys = _resolve_column(branch, y)
        if three_dimensional:
            zs = _resolve_column(branch, z)
            coordinates = list(zip(xs, ys, zs))
        else:
            coordinates = list(zip(xs, ys))

        _curves.draw_curve(
            ax,
            coordinates,
            [point.stability for point in branch.points],
            [point.point_type for point in branch.points],
            [point.label for point in branch.points],
            color=line_color,
            point_markers=markers,
            marker_colors=marker_colors,
            stability=stability,
            label_points=label_points,
            three_dimensional=three_dimensional,
            stability_colors=stability_colors,
            **kwargs,
        )

    if legend and coloring is not None:
        handles = []
        if coloring == "type":
            for point_type, color in marker_colors.items():
                handles.append(Line2D(
                    [], [], linestyle="None", marker=markers[point_type], color=color,
                    label=point_type.name.replace("_", " ").title(),
                ))
        elif coloring == "branch":
            for branch_number, color in line_colors.items():
                handles.append(Line2D([], [], color=color, label=f"Branch {branch_number}"))
        elif coloring == "curve":
            for index, branch in enumerate(branches):
                handles.append(Line2D([], [], color=line_colors[index], label=f"Branch {branch.branch_number}"))
        elif coloring == "stability":
            handles.append(Line2D([], [], linestyle="-", color=color_list[0], label="Stable"))
            handles.append(Line2D([], [], linestyle="--", color=color_list[1], label="Unstable"))
        if handles:
            ax.legend(handles=handles)

    ax.set_xlabel(xlabel if xlabel is not None else _column_label(x, branches))
    ax.set_ylabel(ylabel if ylabel is not None else _column_label(y, branches))
    if three_dimensional:
        ax.set_zlabel(zlabel if zlabel is not None else _column_label(z, branches))

    return ax
