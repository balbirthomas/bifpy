"""bifpy.views.Viewer: an interactive 3D viewer for bifpy's own
results (see bifpy.results), built on PyVista - Auto-07p's own
PLAUT04 tool's direct equivalent (see the manual's own "Plotting Tool
PLAUT04" chapter) for the most part, covering PLAUT04's core
interactive-viewer capability (rotate/pan/zoom, several draw styles,
coloring, a legend) - not (yet - see docs/TODO.md's own Task #103
"Phase 2" entry for the full roadmap) orbit animation or click-to-pick
Floquet multipliers.

One piece is not a PLAUT04 port at all: Viewer.bifurcation_view's own
surface style (unlike Viewer.solution_view's own surface, which is)
is a genuine bifpy extension, for a real use case PLAUT04 itself never
covered - see that method's own style docstring.
"""

import numpy as np
import pyvista as pv

from bifpy import results
from bifpy.views import _curves, _data, _style


class Viewer:
    """An interactive 3D window to a bifpy solution/bifurcation
    diagram, built on a PyVista Plotter.

    Unlike bifpy.diagrams's own bifurcation_diagram/solution_diagram
    (each a single, static-until-redrawn function call - see that
    package's own module docstring), a Viewer is a persistent object:
    it remembers what it last drew, so that a second call can either
    overlay onto the first or replace it, depending on which of
    solution_view/bifurcation_view was called last (see those methods'
    own clear argument) - the same role Auto-07p's own PLAUT04
    application plays, remembering its own current diagram across
    interactions rather than starting fresh on every one.

    A Viewer is exclusively 3D (solution_view/bifurcation_view always
    need x, y, and z - there is no 2D mode) - for a 2D diagram, or one
    where a third axis is not meaningful, use
    bifpy.diagrams.bifurcation_diagram/solution_diagram instead;
    nothing about those two tools requires the other.

    Nothing is displayed until show() is called - solution_view/
    bifurcation_view only ever build up the scene, matching
    bifpy.diagrams's own "never call matplotlib.pyplot.show() itself"
    convention, and PyVista's own idiomatic usage
    (build a Plotter, then call its own show()).

    Example: overlay two branches from two separate runs, then display
    them::

        from bifpy import views

        viewer = views.Viewer()
        viewer.bifurcation_view(first_result, x=0, y="solution_measure")
        viewer.bifurcation_view(second_result, x=0, y="solution_measure")
        viewer.show()

    :param kwargs: Forwarded directly to pyvista.Plotter itself - in
        particular, Plotter already auto-detects whether it is running
        inside a Jupyter kernel (rendering inline) or not (opening a
        native window), and already accepts an explicit override
        (notebook=True/False) for the cases where its own guess is
        wrong - bifpy.views deliberately does not add its own,
        separate flag for this.
    """

    def __init__(self, **kwargs):
        self.plotter = pv.Plotter(**kwargs)
        """The underlying pyvista.Plotter this Viewer draws onto -
        exposed directly for anything solution_view/bifurcation_view's
        own arguments do not cover (camera control, screenshots,
        exporting, and so on)."""
        self._last_view = None

    def _resolve_clear(self, this_view, clear):
        """Resolves solution_view/bifurcation_view's own clear
        argument to a definite True/False: clear's own explicit value
        if given, otherwise True the first time either method is ever
        called (nothing to overlay onto yet) or whenever this_view
        differs from whichever of "solution"/"bifurcation" was drawn
        last, False (overlay) when this_view matches it - see both
        methods' own clear argument for the full rule."""
        if clear is not None:
            return clear
        if self._last_view is None:
            return True
        return this_view != self._last_view

    def show(self, *args, **kwargs):
        """Displays this Viewer's own window - a plain, direct
        passthrough to pyvista.Plotter.show() (see self.plotter), so
        that the caller decides when (or whether) anything is actually
        shown, exactly like bifpy.diagrams's own functions never
        calling matplotlib.pyplot.show() themselves. Forwards every
        argument and returns whatever Plotter.show() itself returns.
        """
        return self.plotter.show(*args, **kwargs)

    def bifurcation_view(
        self,
        result,
        x,
        y,
        z,
        *,
        style="line",
        stability=True,
        coloring="type",
        color_list=None,
        point_markers=None,
        label_points=False,
        legend=True,
        xlabel=None,
        ylabel=None,
        zlabel=None,
        clear=None,
        resample=None,
        **kwargs,
    ):
        """Draws a bifurcation diagram - a computed quantity against a
        continuation parameter, across one or more solution branches -
        into this Viewer's own 3D scene. The 3D, interactive
        counterpart of bifpy.diagrams.bifurcation_diagram - see that
        function's own docstring for the shared x/y/z resolution
        rules, coloring vocabulary, and every other argument this one
        mirrors; only the differences worth knowing about are repeated
        here.

        :param result: The branch(es) to plot. A ContinuationResult
            contributes every one of its own branches.
        :type result: results.ContinuationResult | results.SolutionBranch | collections.abc.Sequence[results.SolutionBranch]
        :param x: The horizontal axis - see bifurcation_diagram's own
            x for the resolution rules. Unlike that function, there is
            no default and no int-vs-None-meaning-2D distinction -
            Viewer is exclusively 3D, so x, y, and z are always all
            required.
        :type x: int | str
        :param y: The vertical axis, same resolution rules as x.
        :type y: int | str
        :param z: The depth axis, same resolution rules as x.
        :type z: int | str
        :param style: How to draw the bulk of each branch's own curve:
            "line" (a thin polyline), "tube" (a solid 3D tube, its own
            radius chosen automatically from the data's own scale),
            "point" (a dense point cloud at every computed point, no
            connecting line), or "surface" - stitches every branch in
            result (see result above) into one continuous swept sheet,
            connecting each pair of *consecutive* branches' own
            corresponding points.

            Unlike solution_view's own surface, this is not a port of
            anything Auto-07p's own PLAUT04 has - confirmed directly
            against its own source that it offers no surface style for
            a bifurcation diagram at all
            (plaut04/src/bifurcation.c++'s own render() dispatches on
            TUBE/NURBS/a plain default only, never SURFACE). This is a
            genuine bifpy extension, for a real use case PLAUT04 itself
            never covered: visualizing a two-parameter family of
            equilibria/solutions - for example, several ordinary
            one-parameter continuations run at different fixed values
            of a second parameter - as the single connected "equilibrium
            surface" classically associated with such a family (see,
            for example, Poston and Stewart, "Catastrophe Theory and
            Its Applications", 1978, for the cusp catastrophe's own
            surface - the same one examples/manual/
            cusp_catastrophe_continuation.py already builds, by hand,
            from several independent line plots rather than one
            genuinely connected, shaded mesh).

            Needs at least two branches, each with at least two points
            of its own, and coloring passed explicitly as None (this
            method's own default is "type", not None - the same
            reasoning as solution_view's own surface applies: one
            connected sheet has no well-defined way to color individual
            branches within it differently). Unlike solution_view,
            where every solution already has its own natural shared
            parameter (normalized_time), a bifurcation branch has no
            such thing on its own - each branch is instead resampled by
            its own normalized_arclength (see
            bifpy.views._curves.normalized_arclength), the cumulative
            Euclidean distance along its own resolved (x, y, z)
            coordinates, normalized to run from 0.0 to 1.0. This is not
            an arbitrary choice: arclength is exactly the quantity
            Auto-07p's own continuation algorithm itself already
            parametrizes by (pseudo-arclength continuation - see
            results.Tangent's own docstring, citing Keller, 1977, and
            Kuznetsov's textbook) *because* it stays single-valued and
            monotonic through a fold, where an individual coordinate
            (mu, say) does not - so resampling by arclength keeps the
            stitched surface meaningful even where a branch has crossed
            a fold and doubled back on itself, which is exactly the
            regime a cusp-like surface is interesting to look at in the
            first place. Branches are connected in the order given -
            order them yourself by whatever quantity you swept across
            them (for example, increasing values of a second
            parameter); nothing here re-sorts them by any parameter's
            own value.
        :type style: str
        :param stability: Whether to draw an unstable run at reduced
            opacity (bifpy.views's own equivalent of
            bifpy.diagrams's solid/dashed line convention - a solid 3D
            tube or a point cloud has no natural "dashed" rendering)
            rather than every point at one uniform opacity regardless
            of its own stability.
        :type stability: bool
        :param coloring: How to assign colors from color_list:
            "branch", "type", or "curve" - see bifurcation_diagram's
            own coloring for what each one means. None draws
            everything in a single color.
        :type coloring: str | None
        :param color_list: Colors to cycle through for coloring. None
            (the default) uses matplotlib's own currently active color
            cycle (see bifpy.views._style.resolve_color_list) - read
            from matplotlib even though this Viewer itself renders
            with PyVista, so that bifpy.diagrams's static plots and
            bifpy.views's interactive ones share the same default
            palette whenever a caller has set their own
            matplotlib.pyplot.style.
        :type color_list: collections.abc.Sequence[str] | None
        :param point_markers: Overrides the default 3D glyph shape
            used for one or more results.PointType values (see
            bifpy.views._style.DEFAULT_POINT_TYPE_GLYPHS for the
            defaults) - a type mapped to None draws no glyph for that
            type at all. Each value is a callable(center, size) ->
            pyvista.PolyData. Unlike bifpy.diagrams's own
            point_markers (matplotlib marker characters - flat 2D
            symbols), these are genuine 3D shapes, which look correct
            from every viewing angle once the scene is rotated.
        :type point_markers: collections.abc.Mapping[results.PointType, collections.abc.Callable | None] | None
        :param label_points: Annotates a point with its own label
            number (results.SolutionPoint.label) next to its glyph.
            True for every labeled point; a container of ints for only
            those specific labels; False (the default) for none.
        :type label_points: bool | collections.abc.Container[int]
        :param legend: Whether to draw a legend for the active
            coloring - has no effect when coloring is None.
        :type legend: bool
        :param xlabel: Overrides the x axis label that would otherwise
            be derived from the resolved x column's own name.
        :type xlabel: str | None
        :param ylabel: As xlabel, for the y axis.
        :type ylabel: str | None
        :param zlabel: As xlabel, for the z axis.
        :type zlabel: str | None
        :param clear: Whether to clear this Viewer's own scene before
            drawing. None (the default) resolves to False (overlay)
            if the last call to either solution_view or
            bifurcation_view on this same Viewer was also
            bifurcation_view, or True (clear first) if it was
            solution_view instead, or if this is the first call either
            method has ever received on this Viewer - always
            explicitly overridable in either direction.
        :type clear: bool | None
        :param resample: Only meaningful for style="surface" (silently
            ignored otherwise): how many shared, evenly-spaced
            arclength positions to resample every branch onto before
            stitching them together (see style above). None (the
            default) uses the smallest number of points any one branch
            already has, rather than inventing more resolution than
            the coarsest one actually computed.
        :type resample: int | None
        :param kwargs: Forwarded to every underlying
            pyvista.Plotter.add_mesh call for each branch's own bulk
            curve (not its special-point glyphs or point labels).
        :raises ValueError: if coloring is not one of "branch",
            "type", "curve", or None; or if style="surface" is given
            together with a coloring other than None; or if
            style="surface" is given fewer than two branches, or any
            branch with fewer than two points of its own (see style
            above).
        :raises KeyError: if x, y, or z does not resolve against any
            branch - not one of that branch's own parameter or state
            names, one of the reserved names
            (solution_measure/point_number/label/branch_number), or a
            fixed parameter's own name found on any of its own
            labeled points (see SolutionPoint.all_parameters and
            parnames= on the run/restart call that produced it).
        :return: This Viewer, so further calls can be chained (for
            example, viewer.bifurcation_view(...).show()).
        :rtype: Viewer
        """
        if coloring not in ("branch", "type", "curve", None):
            raise ValueError(
                f"coloring must be one of 'branch', 'type', 'curve', or None, "
                f"not {coloring!r}."
            )
        if style == "surface" and coloring is not None:
            raise ValueError(
                "style=\"surface\" draws every branch stitched into a single sheet, in "
                "one color throughout (the same reasoning as Viewer.solution_view's own "
                "surface style) - coloring, which distinguishes individual branches from "
                "each other, is not meaningful here; pass coloring=None explicitly (note "
                "this method's own coloring default is \"type\", not None), or use "
                "style=\"line\"/\"tube\"/\"point\" instead."
            )

        if self._resolve_clear("bifurcation", clear):
            self.plotter.clear_actors()

        branches = _data.branches_from_result(result)
        color_list = _style.resolve_color_list(color_list)
        markers = dict(_style.DEFAULT_POINT_TYPE_GLYPHS)
        if point_markers:
            markers.update(point_markers)

        if style == "surface":
            if len(branches) < 2:
                raise ValueError(
                    f"style=\"surface\" needs at least two branches to stitch together "
                    f"into a sheet, not {len(branches)} - use "
                    f"style=\"line\"/\"tube\"/\"point\" for a single branch instead."
                )
            if any(len(branch.points) < 2 for branch in branches):
                raise ValueError(
                    "style=\"surface\" needs every branch to have at least two points of "
                    "its own, to define a normalized_arclength parametrization along it "
                    "(see this method's own style docstring)."
                )

            all_coordinates = []
            for branch in branches:
                xs = _data.resolve_bifurcation_column(branch, x)
                ys = _data.resolve_bifurcation_column(branch, y)
                zs = _data.resolve_bifurcation_column(branch, z)
                all_coordinates.append(list(zip(xs, ys, zs)))

            target_count = resample or min(len(coordinates) for coordinates in all_coordinates)
            target = np.linspace(0.0, 1.0, target_count)
            rows = [
                _curves.resample_curve(_curves.normalized_arclength(coordinates), coordinates, target)
                for coordinates in all_coordinates
            ]
            _curves.draw_surface(self.plotter, rows, color=color_list[0], **kwargs)

            # Special-point glyphs/labels are still placed at every
            # branch's own *original* (non-resampled) points, exactly
            # as line/tube/point style does - a fold or branch point is
            # a specific real point Auto-07p found, not something to
            # reinterpolate.
            for branch in branches:
                xs = _data.resolve_bifurcation_column(branch, x)
                ys = _data.resolve_bifurcation_column(branch, y)
                zs = _data.resolve_bifurcation_column(branch, z)
                coordinates = list(zip(xs, ys, zs))
                _curves.draw_markers_and_labels(
                    self.plotter, coordinates,
                    [point.point_type for point in branch.points],
                    [point.label for point in branch.points],
                    color=color_list[0], point_markers=point_markers, marker_colors=None,
                    label_points=label_points, glyph_size=_style.default_glyph_size(coordinates),
                )
            line_colors = None
            marker_colors = None
        else:
            line_colors = None
            if coloring == "branch":
                line_colors = _style.assign_category_colors(
                    (branch.branch_number for branch in branches), color_list
                )
            elif coloring == "curve":
                line_colors = _style.assign_category_colors(range(len(branches)), color_list)

            marker_colors = None
            if coloring == "type":
                special_types = (
                    point.point_type
                    for branch in branches
                    for point in branch.points
                    if markers.get(point.point_type) is not None
                )
                marker_colors = _style.assign_category_colors(special_types, color_list)

            for index, branch in enumerate(branches):
                if coloring == "branch":
                    line_color = line_colors[branch.branch_number]
                elif coloring == "curve":
                    line_color = line_colors[index]
                else:
                    line_color = color_list[0]

                xs = _data.resolve_bifurcation_column(branch, x)
                ys = _data.resolve_bifurcation_column(branch, y)
                zs = _data.resolve_bifurcation_column(branch, z)
                coordinates = list(zip(xs, ys, zs))

                _curves.draw_curve(
                    self.plotter,
                    coordinates,
                    [point.stability for point in branch.points],
                    [point.point_type for point in branch.points],
                    [point.label for point in branch.points],
                    color=line_color,
                    style=style,
                    point_markers=point_markers,
                    marker_colors=marker_colors,
                    stability=stability,
                    label_points=label_points,
                    **kwargs,
                )

        if legend and coloring is not None:
            handles = []
            if coloring == "type":
                for point_type, color in marker_colors.items():
                    handles.append([
                        point_type.name.replace("_", " ").title(), color,
                        markers[point_type]((0.0, 0.0, 0.0), 1.0),
                    ])
            elif coloring == "branch":
                for branch_number, color in line_colors.items():
                    handles.append([f"Branch {branch_number}", color, "-"])
            elif coloring == "curve":
                for index, branch in enumerate(branches):
                    handles.append([f"Branch {branch.branch_number}", line_colors[index], "-"])
            if handles:
                self.plotter.add_legend(handles, name="bifpy_views_legend")

        self.plotter.remove_bounds_axes()
        self.plotter.show_bounds(
            xtitle=xlabel if xlabel is not None else _data.bifurcation_column_label(x, branches),
            ytitle=ylabel if ylabel is not None else _data.bifurcation_column_label(y, branches),
            ztitle=zlabel if zlabel is not None else _data.bifurcation_column_label(z, branches),
        )

        self._last_view = "bifurcation"
        return self

    def solution_view(
        self,
        orbit,
        x,
        y,
        z,
        *,
        labels=None,
        style="line",
        stability=True,
        coloring=None,
        color_list=None,
        point_markers=None,
        label_points=False,
        legend=True,
        xlabel=None,
        ylabel=None,
        zlabel=None,
        clear=None,
        resample=None,
        **kwargs,
    ):
        """Draws a solution diagram - the shape of one or more computed
        solutions - into this Viewer's own 3D scene. The 3D,
        interactive counterpart of bifpy.diagrams.solution_diagram -
        see that function's own docstring for the shared orbit/labels
        argument, x/y/z resolution rules, and coloring vocabulary;
        only the differences worth knowing about are repeated here.

        :param orbit: The solution(s) to plot - see
            bifpy.diagrams.solution_diagram's own orbit argument for
            the full set of accepted types and how labels selects
            among them when orbit is a branch or result.
        :type orbit: results.SolutionPoint | results.PeriodicOrbit | results.HomoclinicOrbit | results.OptimalityOrbit | results.BoundaryValueSolution | results.SolutionBranch | results.ContinuationResult
        :param x: The horizontal axis - see solution_diagram's own x
            for the resolution rules (an int state-component position,
            or the str "t" for the independent variable). Unlike that
            function there is no default - Viewer is exclusively 3D,
            so x, y, and z are always all required.
        :type x: int | str
        :param y: The vertical axis, same resolution rules as x.
        :type y: int | str
        :param z: The depth axis, same resolution rules as x.
        :type z: int | str
        :param labels: Which labeled solutions to overlay, when orbit
            is a branch or result - see solution_diagram's own labels.
        :type labels: bool | collections.abc.Container[int] | None
        :param style: As bifurcation_view's own style ("line"/"tube"/
            "point"), plus one more available on both methods:
            "surface" - stitches several overlaid curves (here, every
            overlaid solution - see labels/orbit above) into one
            continuous swept sheet, connecting each pair of
            *consecutive* curves' own corresponding points - confirmed
            directly against Auto-07p's own PLAUT04 source
            (plaut04/src/solution.c++'s own drawABranchUsingSurface)
            that this is exactly its own "surface" style's own
            behavior for a solution diagram. Needs at least two
            solutions, each with a real mesh of its own (not a bare
            algebraic/equilibrium point - see the "t" case of x/y/z
            above), and coloring left at its own default of None (a
            single sheet has no well-defined way to color individual
            solutions within it differently - see the ValueError this
            raises otherwise). Unlike bifurcation_view's own surface
            (see that method's own style), which has no natural shared
            parameter of its own, every solution here already has one -
            its own normalized_time (see results.PeriodicOrbit) - so
            corresponding points across solutions are resampled by
            *phase* (the same fraction of the way through each one's
            own cycle), not by raw position in each one's own mesh
            (which need not line up one-to-one even when two meshes
            happen to have the same number of points - Auto-07p's own
            adaptive meshing, settings["iad"], can place a
            differently-shaped mesh on different orbits along the same
            branch) - see resample below for the shared resolution this
            resampling uses.
        :type style: str
        :param stability: As bifurcation_view's own stability -
            applies to a whole overlaid solution at once here (a
            solution has one stability throughout, not one that
            changes point to point the way a bifurcation diagram's
            own branch can).
        :type stability: bool
        :param coloring: How to assign colors from color_list across
            multiple overlaid solutions: by results.PointType, point
            number, branch number, or label - see solution_diagram's
            own coloring. None draws everything in a single color.
        :type coloring: str | None
        :param color_list: As bifurcation_view's own color_list.
        :type color_list: collections.abc.Sequence[str] | None
        :param point_markers: As bifurcation_view's own point_markers.
        :type point_markers: collections.abc.Mapping[results.PointType, collections.abc.Callable | None] | None
        :param label_points: Annotates each overlaid solution with its
            own label number.
        :type label_points: bool | collections.abc.Container[int]
        :param legend: As bifurcation_view's own legend.
        :type legend: bool
        :param xlabel: As bifurcation_view's own xlabel.
        :type xlabel: str | None
        :param ylabel: As bifurcation_view's own ylabel.
        :type ylabel: str | None
        :param zlabel: As bifurcation_view's own zlabel.
        :type zlabel: str | None
        :param clear: As bifurcation_view's own clear - resolves to
            False (overlay) if the last call on this Viewer was also
            solution_view, True (clear first) if it was
            bifurcation_view instead, or if this is the first call
            either method has ever received.
        :type clear: bool | None
        :param resample: Only meaningful for style="surface" (silently
            ignored otherwise): how many shared, evenly-spaced phase
            values to resample every overlaid solution onto before
            stitching them together (see style above). None (the
            default) uses the smallest number of mesh points any one
            overlaid solution already has, rather than inventing more
            resolution than the coarsest one actually computed.
        :type resample: int | None
        :param kwargs: As bifurcation_view's own kwargs.
        :raises ValueError: if coloring is not one of "type", "point",
            "branch", "label", or None; or if style="surface" is given
            together with a coloring other than None; or if
            style="surface" is given fewer than two solutions, or any
            solution with no mesh of its own (see style above); or if
            x, y, or z is "t" for a solution with no mesh of its own.
        :raises TypeError: if orbit is not one of the accepted types.
        :raises KeyError: if x, y, or z is a str that does not match
            any state name on a solution's own mesh points.
        :return: This Viewer, so further calls can be chained.
        :rtype: Viewer
        """
        if coloring not in ("type", "point", "branch", "label", None):
            raise ValueError(
                f"coloring must be one of 'type', 'point', 'branch', 'label', or "
                f"None, not {coloring!r}."
            )
        if style == "surface" and coloring is not None:
            raise ValueError(
                "style=\"surface\" draws every overlaid solution stitched into a single "
                "sheet, in one color throughout (matching Auto-07p's own PLAUT04 - see "
                "plaut04/src/solution.c++'s own drawABranchUsingSurface) - coloring, which "
                "distinguishes individual solutions from each other, is not meaningful "
                "here; pass coloring=None (the default for solution_view), or use "
                "style=\"line\"/\"tube\"/\"point\" instead."
            )

        if self._resolve_clear("solution", clear):
            self.plotter.clear_actors()

        solutions = _data.collect_solutions(orbit, labels)
        color_list = _style.resolve_color_list(color_list)
        markers = dict(_style.DEFAULT_POINT_TYPE_GLYPHS)
        if point_markers:
            markers.update(point_markers)

        if style == "surface":
            if len(solutions) < 2:
                raise ValueError(
                    f"style=\"surface\" needs at least two solutions to stitch together "
                    f"into a sheet, not {len(solutions)} - use "
                    f"style=\"line\"/\"tube\"/\"point\" for a single solution instead."
                )
            if any(solution.normalized_time is None for solution in solutions):
                raise ValueError(
                    "style=\"surface\" needs every solution to have a real mesh (a "
                    "periodic, homoclinic, optimality, or general boundary value "
                    "solution) of its own, to resample by its own normalized_time - a "
                    "bare algebraic/equilibrium point (no independent variable at all) "
                    "cannot be stitched into a sheet this way."
                )

            target_count = resample or min(len(solution.normalized_time) for solution in solutions)
            target = np.linspace(0.0, 1.0, target_count)
            rows = []
            for solution in solutions:
                xs = _data.resolve_solution_column(solution, x)
                ys = _data.resolve_solution_column(solution, y)
                zs = _data.resolve_solution_column(solution, z)
                coordinates = list(zip(xs, ys, zs))
                # Resampled by phase (normalized_time), not by raw mesh
                # index - see this method's own style docstring for
                # why: two orbits with the same *number* of mesh points
                # need not have them at the same *relative* positions,
                # if Auto-07p's own adaptive meshing shaped the two
                # meshes differently.
                rows.append(_curves.resample_curve(solution.normalized_time, coordinates, target))
            _curves.draw_surface(self.plotter, rows, color=color_list[0], **kwargs)
            for solution, row in zip(solutions, rows):
                # row[0] is exactly this solution's own first, real
                # mesh point (normalized_time 0.0 resamples losslessly
                # onto target[0] = 0.0) - the point its own point_type/
                # label genuinely belongs to, not an interpolated one.
                point_types = [solution.point_type] + [results.PointType.REGULAR] * (target_count - 1)
                point_labels = [solution.label] + [0] * (target_count - 1)
                _curves.draw_markers_and_labels(
                    self.plotter, row, point_types, point_labels,
                    color=color_list[0], point_markers=point_markers, marker_colors=None,
                    label_points=label_points, glyph_size=_style.default_glyph_size(row),
                )
            line_colors = None
            marker_colors = None
        else:
            category_attribute = {
                "point": "point_number", "branch": "branch_number", "label": "label",
            }.get(coloring)
            line_colors = None
            if category_attribute is not None:
                line_colors = _style.assign_category_colors(
                    (getattr(solution, category_attribute) for solution in solutions), color_list
                )

            marker_colors = None
            if coloring == "type":
                special_types = (
                    solution.point_type for solution in solutions
                    if markers.get(solution.point_type) is not None
                )
                marker_colors = _style.assign_category_colors(special_types, color_list)

            for solution in solutions:
                if category_attribute is not None:
                    line_color = line_colors[getattr(solution, category_attribute)]
                else:
                    line_color = color_list[0]

                mesh_size = len(solution.state)
                xs = _data.resolve_solution_column(solution, x)
                ys = _data.resolve_solution_column(solution, y)
                zs = _data.resolve_solution_column(solution, z)
                coordinates = list(zip(xs, ys, zs))

                # A whole solution has one stability, and at most one
                # point type/label of its own - not one per mesh point
                # - so only its own first mesh point carries them;
                # every other mesh point is REGULAR/unlabeled (see
                # bifpy.diagrams's own solution_diagram for the same
                # rule).
                stabilities = [solution.stability] * mesh_size
                point_types = [solution.point_type] + [results.PointType.REGULAR] * (mesh_size - 1)
                point_labels = [solution.label] + [0] * (mesh_size - 1)

                _curves.draw_curve(
                    self.plotter,
                    coordinates,
                    stabilities,
                    point_types,
                    point_labels,
                    color=line_color,
                    style=style,
                    point_markers=point_markers,
                    marker_colors=marker_colors,
                    stability=stability,
                    label_points=label_points,
                    **kwargs,
                )

        if legend and coloring is not None:
            handles = []
            if coloring == "type":
                for point_type, color in marker_colors.items():
                    handles.append([
                        point_type.name.replace("_", " ").title(), color,
                        markers[point_type]((0.0, 0.0, 0.0), 1.0),
                    ])
            else:
                category_name = {"point": "Point", "branch": "Branch", "label": "Label"}[coloring]
                for value, color in line_colors.items():
                    handles.append([f"{category_name} {value}", color, "-"])
            if handles:
                self.plotter.add_legend(handles, name="bifpy_views_legend")

        self.plotter.remove_bounds_axes()
        self.plotter.show_bounds(
            xtitle=xlabel if xlabel is not None else _data.solution_column_label(x, solutions),
            ytitle=ylabel if ylabel is not None else _data.solution_column_label(y, solutions),
            ztitle=zlabel if zlabel is not None else _data.solution_column_label(z, solutions),
        )

        self._last_view = "solution"
        return self


def solution_view(orbit, x, y, z, **kwargs):
    """A one-shot convenience wrapper around Viewer.solution_view:
    creates a brand-new, plain Viewer() (no arguments - see below),
    draws orbit onto it, displays it immediately (calling Viewer.show()
    for you), and returns the Viewer in case you want to keep using it
    - the same "always fresh" pattern pyvista.plot() itself uses
    (confirmed directly in its own source: a brand-new pyvista.Plotter
    is created on every call, with no memory of any previous one), not
    a "reuse the last-created viewer" convenience - see docs/TODO.md's
    own Task #103 "Phase 2" entry for why that second, statefully-
    reusing kind of convenience function is a deliberately separate,
    not-yet-built feature, and for why building this one first does
    not block building that one later.

    kwargs are forwarded entirely to Viewer.solution_view itself, not
    split between it and the Viewer() constructor - there is no way to
    pass pyvista.Plotter-level arguments (off_screen, notebook,
    window_size, and so on) through this function. Use the Viewer
    class directly instead (Viewer(off_screen=True).solution_view(...))
    when that level of control is needed - keeping this function
    genuinely a thin, one-shot convenience rather than a second,
    parallel way to configure a Viewer.

    :param orbit: As Viewer.solution_view's own orbit.
    :param x: As Viewer.solution_view's own x.
    :param y: As Viewer.solution_view's own y.
    :param z: As Viewer.solution_view's own z.
    :param kwargs: Every other Viewer.solution_view argument.
    :return: The newly created, already-displayed Viewer.
    :rtype: Viewer
    """
    viewer = Viewer()
    viewer.solution_view(orbit, x, y, z, **kwargs)
    viewer.show()
    return viewer


def bifurcation_view(result, x, y, z, **kwargs):
    """A one-shot convenience wrapper around
    Viewer.bifurcation_view - see solution_view's own docstring
    (this function's direct counterpart) for the full explanation of
    what "one-shot" means here, why, and why kwargs only ever reaches
    Viewer.bifurcation_view itself, never the Viewer() constructor.

    :param result: As Viewer.bifurcation_view's own result.
    :param x: As Viewer.bifurcation_view's own x.
    :param y: As Viewer.bifurcation_view's own y.
    :param z: As Viewer.bifurcation_view's own z.
    :param kwargs: Every other Viewer.bifurcation_view argument.
    :return: The newly created, already-displayed Viewer.
    :rtype: Viewer
    """
    viewer = Viewer()
    viewer.bifurcation_view(result, x, y, z, **kwargs)
    viewer.show()
    return viewer
