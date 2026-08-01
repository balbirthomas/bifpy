"""bifpy.diagrams.solution_diagram: Auto-07p's own solution diagram -
the shape of one or more computed solutions, in phase space or against
the independent variable - the direct equivalent of Auto-07p's own
PyPLAUT/PLAUT04 tools' "Solution" diagram type (see the manual's
"Plotting Tool" chapter), built on matplotlib instead of Tk/Qt.
"""

import dataclasses

from matplotlib.lines import Line2D

from bifpy import results
from bifpy.diagrams import _curves, _style

_ORBIT_ATTRIBUTES = (
    "periodic_orbit", "homoclinic_orbit", "optimality_orbit", "boundary_value_solution",
)


@dataclasses.dataclass(frozen=True)
class _Solution:
    """One solution's own full shape, plus the SolutionPoint-level
    identifying/styling information solution_diagram needs to color,
    mark, and annotate it. Not part of bifpy's public API - see
    results.SolutionPoint/PeriodicOrbit for the public data model this
    is built from.
    """

    label: int
    branch_number: int
    point_number: int
    point_type: results.PointType
    stability: results.Stability
    state: tuple
    """One results.NamedValues per mesh point (or a single one, for a
    bare algebraic/equilibrium point with no mesh at all)."""
    normalized_time: tuple
    """This solution's own PeriodicOrbit.normalized_time (or
    equivalent), or None for a bare algebraic/equilibrium point, which
    has no independent variable at all - see _orbit_shape."""


def _orbit_shape(point):
    """The full mesh (state, normalized_time) for one SolutionPoint's
    own solution: picks whichever of its own periodic_orbit/
    homoclinic_orbit/optimality_orbit/boundary_value_solution is
    populated - or, for a plain algebraic/equilibrium point with none
    of these (no mesh at all), a single-point "mesh" of just its own
    state, with no independent variable."""
    for attribute in _ORBIT_ATTRIBUTES:
        orbit = getattr(point, attribute)
        if orbit is not None:
            return orbit.state, orbit.normalized_time
    return (point.state,), None


def _solution_from_point(point):
    state, normalized_time = _orbit_shape(point)
    return _Solution(
        label=point.label,
        branch_number=point.branch_number,
        point_number=point.point_number,
        point_type=point.point_type,
        stability=point.stability,
        state=state,
        normalized_time=normalized_time,
    )


def _solution_from_orbit(orbit):
    """Wraps a bare orbit-shape object - a PeriodicOrbit/
    HomoclinicOrbit/OptimalityOrbit/BoundaryValueSolution the caller
    already picked off a SolutionPoint themselves - as a _Solution,
    with placeholder label/branch/point number (0) and point type/
    stability (REGULAR/NOT_EVALUATED), since none of these live on the
    orbit-shape object itself - only on the SolutionPoint it came from.
    Pass the SolutionPoint instead of its own orbit attribute to keep
    this information.
    """
    return _Solution(
        label=0,
        branch_number=0,
        point_number=0,
        point_type=results.PointType.REGULAR,
        stability=results.Stability.NOT_EVALUATED,
        state=orbit.state,
        normalized_time=orbit.normalized_time,
    )


def _solutions_from_branch(branch, labels):
    """The _Solution for each of branch's own labeled points selected
    by labels: True (or None, this function's own default meaning) for
    all of them - matching Auto-07p's own PLAUT04 default (its
    resource file's own "Labels = 0", meaning "ALL", per the manual's
    "Choosing labels" section) - a container of ints for only those
    specific labels (Auto-07p's own "SPEC"/explicit-list selection),
    or False for none at all."""
    if labels is None:
        labels = True
    selected = []
    for point in branch.labeled_points:
        if labels is True or point.label in labels:
            selected.append(_solution_from_point(point))
    return selected


def _collect_solutions(orbit, labels):
    """Normalizes solution_diagram's own orbit/labels arguments into a
    plain list of _Solution to actually draw."""
    if isinstance(orbit, results.SolutionPoint):
        if labels is not None:
            raise ValueError(
                "labels is only meaningful when orbit is a SolutionBranch or "
                "ContinuationResult holding possibly-multiple solutions - orbit "
                "is a single SolutionPoint here, which is already exactly one "
                "solution."
            )
        return [_solution_from_point(orbit)]
    if isinstance(orbit, (
        results.PeriodicOrbit, results.HomoclinicOrbit,
        results.OptimalityOrbit, results.BoundaryValueSolution,
    )):
        if labels is not None:
            raise ValueError(
                "labels is only meaningful when orbit is a SolutionBranch or "
                "ContinuationResult - orbit is a single orbit shape here, which "
                "is already exactly one solution."
            )
        return [_solution_from_orbit(orbit)]
    if isinstance(orbit, results.ContinuationResult):
        branches = orbit.branches
    elif isinstance(orbit, results.SolutionBranch):
        branches = (orbit,)
    else:
        raise TypeError(
            f"orbit must be a SolutionPoint, PeriodicOrbit, HomoclinicOrbit, "
            f"OptimalityOrbit, BoundaryValueSolution, SolutionBranch, or "
            f"ContinuationResult, not {type(orbit).__name__}."
        )
    solutions = []
    for branch in branches:
        solutions.extend(_solutions_from_branch(branch, labels))
    return solutions


def _resolve_column(solution, key):
    """Resolves one of solution_diagram's own x/y/z arguments to a
    plain tuple of numbers, one per mesh point of solution, in mesh
    (normalized_time) order.

    The str "t" selects solution's own normalized_time - Auto-07p's
    own normalized-to-[0, 1] independent variable convention, not
    elapsed time scaled by the orbit's own period (see
    results.PeriodicOrbit.normalized_time) - only meaningful for a
    solution with a real mesh, not a bare algebraic/equilibrium point,
    which has no independent variable at all. Any other str, or an
    int, selects that name or 0-indexed position in solution's own
    state at every mesh point.

    :param solution: The solution to read a column from.
    :type solution: _Solution
    :param key: Which column - see solution_diagram's own x/y/z.
    :type key: int | str
    :raises ValueError: if key is "t" but solution has no mesh (no
        independent variable) of its own.
    :return: One value per mesh point in solution, in mesh order.
    :rtype: tuple[float, ...]
    """
    if key == "t":
        if solution.normalized_time is None:
            raise ValueError(
                "x/y/z of \"t\" needs a real mesh (a periodic, homoclinic, "
                "optimality, or general boundary value solution) - this "
                "solution is a single algebraic/equilibrium point, with no "
                "independent variable of its own."
            )
        return solution.normalized_time
    return tuple(row[key] for row in solution.state)


def _column_label(key, solutions):
    """A human-readable axis label for one of solution_diagram's own
    resolved x/y/z arguments, used whenever the caller does not
    override it with their own xlabel/ylabel/zlabel: "t" unchanged, a
    str key's own name directly, or an int key's own real name looked
    up from the data itself (results.NamedValues.names of the first
    mesh point of the first solution in solutions, if any) - a real
    unames-registered name if one was given to the run/restart call
    that produced this data, or Auto-07p's own auto-generated
    placeholder otherwise - falling back to that same placeholder
    convention, using the model's own 1-based U(*) numbering, only
    when solutions is empty."""
    if key == "t":
        return "t"
    if isinstance(key, str):
        return key
    if solutions:
        return solutions[0].state[0].names[key]
    return f"U({key + 1})"


def solution_diagram(
    orbit,
    x=0,
    y=1,
    z=None,
    *,
    labels=None,
    ax=None,
    stability=True,
    coloring=None,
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
    """Plots a solution diagram: the shape of one or more computed
    solutions - a periodic orbit, homoclinic orbit, or general
    boundary value problem's full mesh profile, or a single algebraic
    point - in phase space or against the independent variable.
    Auto-07p's own PyPLAUT/PLAUT04 "Solution" diagram type (see the
    manual's "Plotting Tool" chapter), drawn with matplotlib.

    Unlike bifurcation_diagram, where stability and special-point type
    can both change from one point to the next along a single curve, a
    solution as a whole has one stability and (if it is itself a
    labeled special point, such as a Hopf-originated periodic orbit) at
    most one point type - so each overlaid solution here is drawn as a
    single uniformly-styled curve, with at most one marker of its own
    (at its own first mesh point), rather than per-point styling
    changing along its own mesh.

    Example: overlay every labeled periodic orbit on one branch, in
    phase space::

        import bifpy.diagrams as diagrams

        ax = diagrams.solution_diagram(
            result.branches[0], x=0, y=1, labels=True, coloring="label",
        )

    :param orbit: The solution(s) to plot. A results.SolutionPoint
        uses whichever of its own periodic_orbit/homoclinic_orbit/
        optimality_orbit/boundary_value_solution is populated, falling
        back to its own bare state - a single point, not a curve - for
        an algebraic or equilibrium continuation with no mesh at all.
        A results.PeriodicOrbit (or one of its three siblings) is used
        directly, but then carries no label/point type/stability of
        its own (pass the SolutionPoint instead to keep that
        information - see labels below). A results.SolutionBranch or
        results.ContinuationResult overlays multiple labeled solutions
        at once - see labels.
    :type orbit: results.SolutionPoint | results.PeriodicOrbit | results.HomoclinicOrbit | results.OptimalityOrbit | results.BoundaryValueSolution | results.SolutionBranch | results.ContinuationResult
    :param x: The horizontal axis. An int selects a 0-indexed state
        component (the same order as the model's own func); the str
        "t" selects the independent variable, Auto-07p's own
        normalized-to-[0, 1] convention (see
        results.PeriodicOrbit.normalized_time), not elapsed time
        scaled by the orbit's own period. Any other str resolves
        against a state name (see results.NamedValues).
    :type x: int | str
    :param y: The vertical axis, same resolution rules as x.
    :type y: int | str
    :param z: The depth axis, same resolution rules as x. None (the
        default) draws a 2D diagram; giving z draws a 3D one, on a
        mpl_toolkits.mplot3d.Axes3D.
    :type z: int | str | None
    :param labels: Which labeled solutions to overlay, when orbit is a
        branch or result: True (or None, the default) for all of them
        - matching Auto-07p's own PLAUT04 default - a container of
        ints for only those specific labels, or False for none at all.
        Must be left as None when orbit is already a single solution
        (a SolutionPoint or bare orbit shape), which is not a
        collection to select from.
    :type labels: bool | collections.abc.Container[int] | None
    :param ax: Draw onto this existing Axes instead of resolving one
        automatically (see bifpy.diagrams._style.resolve_axes) - must
        already be a 3D Axes if z is given, a 2D one otherwise.
    :type ax: matplotlib.axes.Axes | None
    :param stability: Whether to draw an unstable solution's own curve
        dashed (Auto-07p's own convention) rather than every solution
        in one uniform style regardless of its own stability.
    :type stability: bool
    :param coloring: How to assign colors from color_list across
        multiple overlaid solutions: by results.PointType (a fixed
        color per type - see point_colors, not color_list - the same
        reasoning bifurcation_diagram's own coloring="type" documents),
        point number, branch number, label, or "stability" -
        color_list[0] for a stable solution, color_list[1] for an
        unstable one (Auto-07p's own PLAUT04 convention - see
        bifpy.diagrams.bifurcation_diagram's own coloring for the
        same convention, confirmed directly against its own manual).
        Unlike bifurcation_diagram, a whole solution has only one
        stability of its own (see stability above) - no stability=True
        requirement here, since there is no per-run split to need it
        for. None draws everything in a single color.
    :type coloring: str | None
    :param color_list: Colors to cycle through for coloring. None (the
        default) uses matplotlib's own currently active color cycle
        (see bifpy.diagrams._style.resolve_color_list). For
        coloring="stability" specifically, exactly the first two
        entries are used, positionally (stable, then unstable) - not
        cycled through per-category the way every other coloring
        option uses it.
    :type color_list: collections.abc.Sequence[str] | None
    :param point_markers: As in bifurcation_diagram - overrides the
        default marker symbol used for one or more results.PointType
        values.
    :type point_markers: collections.abc.Mapping[results.PointType, str | None] | None
    :param point_colors: As in bifurcation_diagram - overrides the
        default, fixed color used for one or more results.PointType
        values under coloring="type" (see
        bifpy.diagrams._style.DEFAULT_POINT_TYPE_COLORS for the
        defaults). Has no effect under any other coloring option.
    :type point_colors: collections.abc.Mapping[results.PointType, str] | None
    :param label_points: Annotates each overlaid solution with its own
        label number. True for every labeled solution; a container of
        ints for only those specific labels; False (the default) for
        none.
    :type label_points: bool | collections.abc.Container[int]
    :param legend: Whether to draw a legend for the active coloring -
        has no effect when coloring is None.
    :type legend: bool
    :param xlabel: Overrides the x axis label that would otherwise be
        derived from the resolved x column's own name. Applied via
        ax.set_xlabel itself - see bifurcation_diagram's own docstring
        for why this never conflicts with a caller's later
        ax.set_xlabel(...) call.
    :type xlabel: str | None
    :param ylabel: As xlabel, for the y axis.
    :type ylabel: str | None
    :param zlabel: As xlabel, for the z axis - only meaningful when z
        is given.
    :type zlabel: str | None
    :param kwargs: Forwarded to every underlying matplotlib call that
        draws a solution's own curve (not its special-point marker or
        label), so ordinary matplotlib styling (linewidth, alpha,
        zorder, ...) is available without bifpy needing its own named
        parameter for each one.
    :return: The Axes drawn on - this function never calls
        matplotlib.pyplot.show() itself.
    :rtype: matplotlib.axes.Axes
    :raises ValueError: if coloring is not one of "type", "point",
        "branch", "label", "stability", or None; if
        coloring="stability" is given with fewer than two colors in
        color_list; if labels was given but orbit is already a single
        solution; if x/y/z is "t" for a solution with no mesh; or if
        ax was given but does not match z's own 2D/3D requirement.
    :raises TypeError: if orbit is not one of the accepted types.
    """
    if coloring not in ("type", "point", "branch", "label", "stability", None):
        raise ValueError(
            f"coloring must be one of 'type', 'point', 'branch', 'label', 'stability', or "
            f"None, not {coloring!r}."
        )

    solutions = _collect_solutions(orbit, labels)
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

    category_attribute = {"point": "point_number", "branch": "branch_number", "label": "label"}.get(coloring)
    if category_attribute is not None:
        line_colors = _style.assign_category_colors(
            (getattr(solution, category_attribute) for solution in solutions), color_list
        )

    if coloring == "type":
        special_types = dict.fromkeys(
            solution.point_type for solution in solutions
            if markers.get(solution.point_type) is not None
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

    for solution in solutions:
        if category_attribute is not None:
            line_color = line_colors[getattr(solution, category_attribute)]
        elif coloring == "stability":
            line_color = stability_colors[solution.stability]
        elif coloring == "type":
            line_color = _style.NEUTRAL_CURVE_COLOR
        else:
            line_color = color_list[0]

        mesh_size = len(solution.state)
        xs = _resolve_column(solution, x)
        ys = _resolve_column(solution, y)
        if three_dimensional:
            zs = _resolve_column(solution, z)
            coordinates = list(zip(xs, ys, zs))
        else:
            coordinates = list(zip(xs, ys))

        # A whole solution has one stability, and at most one point
        # type/label of its own - not one per mesh point - so only its
        # own first mesh point carries them; every other mesh point is
        # REGULAR/unlabeled, giving it no marker or annotation of its
        # own (see this function's own docstring).
        stabilities = [solution.stability] * mesh_size
        point_types = [solution.point_type] + [results.PointType.REGULAR] * (mesh_size - 1)
        point_labels = [solution.label] + [0] * (mesh_size - 1)

        _curves.draw_curve(
            ax,
            coordinates,
            stabilities,
            point_types,
            point_labels,
            color=line_color,
            point_markers=markers,
            marker_colors=marker_colors,
            stability=stability,
            label_points=label_points,
            three_dimensional=three_dimensional,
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
        elif coloring == "stability":
            handles.append(Line2D([], [], linestyle="-", color=color_list[0], label="Stable"))
            handles.append(Line2D([], [], linestyle="--", color=color_list[1], label="Unstable"))
        else:
            category_name = {"point": "Point", "branch": "Branch", "label": "Label"}[coloring]
            for value, color in line_colors.items():
                handles.append(Line2D([], [], color=color, label=f"{category_name} {value}"))
        if handles:
            ax.legend(handles=handles)

    ax.set_xlabel(xlabel if xlabel is not None else _column_label(x, solutions))
    ax.set_ylabel(ylabel if ylabel is not None else _column_label(y, solutions))
    if three_dimensional:
        ax.set_zlabel(zlabel if zlabel is not None else _column_label(z, solutions))

    return ax
