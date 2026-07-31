"""bifpy.views.Viewer: an interactive 3D viewer for bifpy's own
results (see bifpy.results), built on PyVista - Auto-07p's own
PLAUT04 tool's direct equivalent (see the manual's own "Plotting Tool
PLAUT04" chapter), covering PLAUT04's core interactive-viewer
capability (rotate/pan/zoom, several draw styles, coloring, a legend),
click-to-pick eigenvalues/Floquet/map multipliers (Viewer.enable_picking),
and orbit/satellite animation (Viewer.animate_solution) - see
docs/TODO.md's own Task #103 "Phase 2" entry for the full history.

Two pieces are not PLAUT04 ports at all: Viewer.bifurcation_view's own
surface style (unlike Viewer.solution_view's own surface, which is) is
a genuine bifpy extension, for a real use case PLAUT04 itself never
covered - see that method's own style docstring. And Viewer.animate_solution's
own to_inertial_frame (see bifpy.views._animation) is a single, generic
callback rather than PLAUT04's own hardcoded CR3BP-specific "Satellite
Animation" - see that method's own docstring.
"""

import numpy as np
import pyvista as pv

from bifpy import results
from bifpy.views import _animation, _curves, _data, _picking, _style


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
        self._pickable = []
        """One (coordinate, source) pair per point drawn by
        solution_view/bifurcation_view since the last time either
        cleared the scene - source is a results.SolutionPoint (or None,
        for solution_view's own bare-orbit-shape case - see
        bifpy.views._data.Solution.source) - see enable_picking, and
        bifpy.views._picking's own module docstring for why picking
        searches this by plain position rather than by any PyVista
        mesh/point-id lookup."""
        self._pick_plotter = None
        """A second, small pyvista.Plotter dedicated to enable_picking's
        own Chart2D popup - None until enable_picking is first called
        (see that method)."""
        self._pick_chart = None
        """The pyvista.Chart2D enable_picking redraws on every pick -
        None until enable_picking is first called."""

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

        Also displays enable_picking's own second window, if
        enable_picking has been called - picking a point physically
        needs this Viewer's own window to already be live to click in,
        so there is nothing to gain by showing that second window any
        earlier than this one, and doing both together here keeps this
        method the one single place anything is ever first displayed.
        """
        if self._pick_plotter is not None:
            self._pick_plotter.show(
                title="Eigenvalues / Floquet multipliers", auto_close=False, interactive_update=True,
            )
        return self.plotter.show(*args, **kwargs)

    def enable_picking(self, **kwargs):
        """Turns on click-to-pick: right-clicking any point drawn by a
        previous solution_view/bifurcation_view call (on this same
        Viewer) redraws a second, small window (created here, but only
        actually displayed once show() is called - see that method)
        with that point's own eigenvalues/floquet_multipliers/
        map_multipliers - whichever one Auto-07p actually computed for
        it, if any (see results.SolutionPoint) - plotted in the complex
        plane against the matching stability boundary: the imaginary
        axis for eigenvalues, or the unit circle for Floquet/map
        multipliers (never both - see bifpy.views._picking's own module
        docstring for why these are kept distinct). This is
        bifpy.views's own equivalent of Auto-07p's own PLAUT04 "click a
        point, see its Floquet multipliers" feature (confirmed directly
        against its own source - see bifpy.views._picking's own module
        docstring).

        The picked point is found by plain nearest-position search
        among every point solution_view/bifurcation_view has drawn
        since the scene was last cleared (see bifpy.views._picking's
        own module docstring for why, not any PyVista mesh/point-id
        lookup) - so enable_picking only ever needs calling once,
        after at least one of those methods has already drawn
        something; calling it before either has drawn anything is not
        an error, it simply has nothing to find yet.

        A point with none of eigenvalues/floquet_multipliers/
        map_multipliers populated (settings["iid"] was set down to 0 on
        the run/restart call that produced it - see
        results.SolutionPoint.eigenvalues for why that is not this
        setting's own default) still redraws the second window, with a
        short explanatory message in place of an empty plot, rather
        than doing nothing at all - so picking a point that genuinely
        has no data is distinguishable from picking not working.

        :param kwargs: Forwarded to the underlying
            pyvista.Plotter.enable_point_picking call (see PyVista's
            own documentation) - for example, left_clicking=True to
            pick with the left mouse button instead of PyVista's own
            default (right-click).
        :return: This Viewer, so further calls can be chained.
        :rtype: Viewer
        """
        if self._pick_plotter is None:
            self._pick_plotter = pv.Plotter()
            self._pick_chart = pv.Chart2D()
            self._pick_plotter.add_chart(self._pick_chart)
            _picking.redraw_pick_chart(self._pick_chart, None)

        self.plotter.enable_point_picking(
            callback=self._on_pick, picker="point", use_picker=True, **kwargs,
        )
        return self

    def _on_pick(self, picked_point, picker):
        """enable_picking's own pyvista.Plotter.enable_point_picking
        callback: resolves picked_point back to the results.SolutionPoint
        it is nearest to (see bifpy.views._picking.nearest_source), and
        redraws self._pick_chart for it - a plain method, not a closure
        inside enable_picking, specifically so it can be called directly
        (with a fake picker exposing just GetDataSet()) without needing
        a real mouse click - see tests/test_views.py.

        :param picked_point: The picked 3D position - see PyVista's own
            Plotter.enable_point_picking.
        :param picker: The underlying VTK picker - only picker.GetDataSet()
            is used here, to detect "nothing was actually picked" (see
            PyVista's own Plotter.enable_point_picking, use_picker=True).
        """
        if picker.GetDataSet() is None:
            return
        source = _picking.nearest_source(self._pickable, picked_point)
        _picking.redraw_pick_chart(self._pick_chart, source)
        self._pick_plotter.update()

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
        tube_scale=1.0,
        glyph_scale=1.0,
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
        :param tube_scale: A multiplier on top of style="tube"'s own
            default radius (2% of the scene's own bounding-box diagonal
            - see bifpy.views._style.default_tube_radius) - 1.0 (the
            default) leaves it unchanged; 0.5 halves it, 2.0 doubles
            it, and so on. Silently ignored for style other than
            "tube".
        :type tube_scale: float
        :param glyph_scale: A multiplier on top of every special
            point's own default glyph size (5% of the same diagonal -
            see bifpy.views._style.default_glyph_size) - 1.0 (the
            default) leaves it unchanged.
        :type glyph_scale: float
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
            self._pickable = []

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
                    label_points=label_points,
                    glyph_size=_style.default_glyph_size(coordinates, scale=glyph_scale),
                )
                # Recorded at every branch's own *original* points
                # (never the resampled surface rows) - enable_picking
                # needs a real SolutionPoint of its own to read
                # eigenvalues/floquet_multipliers/map_multipliers from,
                # which an interpolated point does not have.
                self._pickable.extend(zip(coordinates, branch.points))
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
                    tube_scale=tube_scale,
                    glyph_scale=glyph_scale,
                    **kwargs,
                )
                self._pickable.extend(zip(coordinates, branch.points))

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
        # location="origin" (not PyVista's own default, "closest"):
        # confirmed directly (rendering the same scene across a sweep of
        # camera angles) that "closest" - which axis edges the bounds
        # box actually draws - is re-decided fresh on every frame, based
        # on which triad is nearest the current camera position, so
        # rotating the scene at all makes them visibly jump from one
        # edge to another. "origin" picks its own triad once, based on
        # the data alone (whichever corner is closest to the origin),
        # never the camera - the same edges stay put throughout, exactly
        # what makes lining an axis up with the window's own border by
        # eye actually possible.
        self.plotter.show_bounds(
            xtitle=xlabel if xlabel is not None else _data.bifurcation_column_label(x, branches),
            ytitle=ylabel if ylabel is not None else _data.bifurcation_column_label(y, branches),
            ztitle=zlabel if zlabel is not None else _data.bifurcation_column_label(z, branches),
            location="origin",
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
        tube_scale=1.0,
        glyph_scale=1.0,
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
        :param tube_scale: As bifurcation_view's own tube_scale.
        :type tube_scale: float
        :param glyph_scale: As bifurcation_view's own glyph_scale.
        :type glyph_scale: float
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
            self._pickable = []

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
                    label_points=label_points,
                    glyph_size=_style.default_glyph_size(row, scale=glyph_scale),
                )
                # Every resampled mesh point along one orbit's own row
                # maps to the same solution.source - Floquet/map
                # multiplier data belongs to the whole periodic orbit,
                # not to an individual point along its own mesh (unlike
                # bifurcation_view's own per-branch-point case).
                self._pickable.extend((tuple(coordinate), solution.source) for coordinate in row)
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
                    tube_scale=tube_scale,
                    glyph_scale=glyph_scale,
                    **kwargs,
                )
                self._pickable.extend((coordinate, solution.source) for coordinate in coordinates)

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
        # location="origin" - see bifurcation_view's own comment on its
        # identical call for why (not PyVista's own default, "closest").
        self.plotter.show_bounds(
            xtitle=xlabel if xlabel is not None else _data.solution_column_label(x, solutions),
            ytitle=ylabel if ylabel is not None else _data.solution_column_label(y, solutions),
            ztitle=zlabel if zlabel is not None else _data.solution_column_label(z, solutions),
            location="origin",
        )

        self._last_view = "solution"
        return self

    def animate_solution(
        self,
        orbit,
        x,
        y,
        z,
        *,
        labels=None,
        style="line",
        stability=True,
        color_list=None,
        xlabel=None,
        ylabel=None,
        zlabel=None,
        clear=None,
        periods=1.0,
        n_frames=100,
        fps=10,
        tail=True,
        to_inertial_frame=None,
        primaries=None,
        primary_color="black",
        filename=None,
        tube_scale=1.0,
        glyph_scale=1.0,
        **kwargs,
    ):
        """Animates one or more solutions: a point moving along each
        one's own shape over real elapsed time, optionally trailed by a
        growing "tail" showing the path already traversed - bifpy.views's
        own equivalent of Auto-07p's own PLAUT04 "Orbit Animation"/
        "Satellite Animation" (confirmed directly against its own source
        - plaut04/src/solution.c++'s own animateOrbitWithTail/
        animateOrbitInertialSysUsingLine - see bifpy.views._animation's
        own module docstring).

        Every selected solution (see labels below) gets its own moving
        glyph and its own color (from color_list, cycling); all glyphs
        share one real-time frame timeline (see periods below), each
        cycling through its own shape at its own natural rate within it
        (see bifpy.views._animation.frame_times/solution_positions). This
        is a genuinely different job from solution_view's own (a single,
        static-until-redrawn diagram, with per-point-type/label styling)
        - so this method keeps its own, deliberately simpler coloring
        (one color per solution, not per point type/label - a moving
        glyph's own useful distinction is "which orbit is this," not
        which individual mesh point it currently sits on) rather than
        reusing solution_view's own fuller vocabulary; call solution_view
        first (clear=False here) for that fuller static picture alongside
        this one's own moving glyphs - unless to_inertial_frame is given
        (see below), which needs its own, matching transformed static
        curve, not solution_view's own raw-rotating-frame one.

        :param orbit: As solution_view's own orbit.
        :type orbit: results.SolutionPoint | results.PeriodicOrbit | results.HomoclinicOrbit | results.OptimalityOrbit | results.BoundaryValueSolution | results.SolutionBranch | results.ContinuationResult
        :param x: As solution_view's own x.
        :type x: int | str
        :param y: As solution_view's own y.
        :type y: int | str
        :param z: As solution_view's own z.
        :type z: int | str
        :param labels: As solution_view's own labels.
        :type labels: bool | collections.abc.Container[int] | None
        :param style: As solution_view's own style, restricted to
            "line"/"tube"/"point" (not "surface" - a moving glyph
            animates *one* orbit's own shape at a time; stitching
            several into a surface, the way solution_view's own surface
            style does, is a different operation entirely, orthogonal to
            this one).
        :type style: str
        :param stability: As solution_view's own stability.
        :type stability: bool
        :param color_list: As solution_view's own color_list - each
            selected solution gets the next color in it, cycling.
        :type color_list: collections.abc.Sequence[str] | None
        :param xlabel: As solution_view's own xlabel.
        :type xlabel: str | None
        :param ylabel: As solution_view's own ylabel.
        :type ylabel: str | None
        :param zlabel: As solution_view's own zlabel.
        :type zlabel: str | None
        :param clear: As solution_view's own clear.
        :type clear: bool | None
        :param periods: How many real periods to animate for, using the
            *first* selected solution's own duration (its period, for a
            periodic orbit; its truncation_length, for a homoclinic
            orbit - see bifpy.views._data.Solution.duration) as the
            reference - every other selected solution cycles at its own
            natural rate within this same shared real-time window,
            rather than being forced to the first one's own rate (see
            bifpy.views._animation.frame_times).
        :type periods: float
        :param n_frames: How many evenly-spaced frames to sample within
            that window.
        :type n_frames: int
        :param fps: Frames per second - for filename (an exported
            movie/gif's own real playback rate), or for a live
            interactive window (how often the moving glyph(s) actually
            advance).
        :type fps: float
        :param tail: Whether to draw each glyph's own growing trail (the
            portion of its own path already traversed, redrawn every
            frame) alongside it.
        :type tail: bool
        :param to_inertial_frame: A callable(coordinate, time) ->
            coordinate, converting one (x, y, z) point (and, if
            primaries is given, each of those too) from whatever frame
            Auto-07p itself reports it in into whatever frame this
            animation should actually display - None (the default)
            displays every solution exactly as Auto-07p reported it,
            with no transform at all. See
            bifpy.views._animation.cr3bp_to_inertial_frame for a
            ready-made implementation covering the CR3BP's own
            rotating-to-inertial-frame conversion - not the only
            transform this accepts (Auto-07p supports other
            rotating-frame problems too).
        :type to_inertial_frame: collections.abc.Callable | None
        :param primaries: Extra fixed points in whatever frame
            to_inertial_frame expects its own input in (each an
            (x, y, z) tuple) - drawn and, if to_inertial_frame is given,
            animated alongside the solution(s) themselves, exactly the
            same way; meaningless without to_inertial_frame (a fixed
            point does not move on its own). See
            bifpy.views._animation.cr3bp_primaries for the CR3BP's own
            two primaries, ready to pass here.
        :type primaries: collections.abc.Sequence[tuple[float, float, float]] | None
        :param primary_color: The color every one of primaries is drawn
            in.
        :type primary_color: str
        :param filename: None (the default) animates live, in this
            Viewer's own window, once show() is called (a real-time,
            repeating VTK timer, matching PLAUT04's own always-running
            behavior - deliberately not pyvista.Plotter.add_timer_event,
            whose own callback loops internally rather than yielding
            back to the interactor between steps, confirmed directly in
            its own source to block every other event, including the
            one that would close the window, for as long as it runs)
            - or a path ending in ".gif" or
            ".mp4" (or another pyvista.Plotter.open_movie-supported
            extension) to instead pre-render every frame and write it
            there (pyvista.Plotter.open_gif/open_movie), producing a
            real, shareable file instead of a live window; ".mp4" needs
            the imageio-ffmpeg package installed (not a hard bifpy
            dependency, since bifpy.views's own "views" extra already
            keeps PyVista/VTK optional for the same reason - see
            pyproject.toml).
        :type filename: str | None
        :param tube_scale: As Viewer.solution_view's own tube_scale -
            only meaningful for style="tube".
        :type tube_scale: float
        :param glyph_scale: As Viewer.solution_view's own glyph_scale,
            except here it scales each moving glyph's own sphere (see
            style above) rather than a special point's own marker - this
            method draws no special-point markers of its own.
        :type glyph_scale: float
        :param kwargs: Forwarded to every underlying plotter.add_mesh
            call for each solution's own bulk curve (not its moving
            glyph or tail).
        :raises ValueError: if style is not one of "line", "tube", or
            "point"; or if the first selected solution has no real
            duration of its own (see periods above, and
            bifpy.views._animation.frame_times).
        :return: This Viewer, so further calls can be chained - unless
            filename was given, in which case the file has already been
            fully written out by the time this returns.
        :rtype: Viewer
        """
        if style not in ("line", "tube", "point"):
            raise ValueError(f"style must be one of 'line', 'tube', or 'point', not {style!r}.")

        if self._resolve_clear("solution", clear):
            self.plotter.clear_actors()
            self._pickable = []

        solutions = _data.collect_solutions(orbit, labels)
        color_list = _style.resolve_color_list(color_list)
        transform = to_inertial_frame if to_inertial_frame is not None else (lambda coordinate, time: coordinate)

        times = _animation.frame_times(solutions, periods, n_frames)

        series = []  # (color, positions) - one per solution, then one per primary
        for index, solution in enumerate(solutions):
            color = color_list[index % len(color_list)]
            rotating_positions = _animation.solution_positions(solution, x, y, z, times)
            positions = [transform(tuple(row), t) for row, t in zip(rotating_positions, times)]
            series.append((color, positions))

            _curves.draw_curve(
                self.plotter, positions,
                [solution.stability] * len(positions),
                [results.PointType.REGULAR] * len(positions),
                [0] * len(positions),
                color=color, style=style, point_markers=None, marker_colors=None,
                stability=stability, label_points=False,
                tube_scale=tube_scale, glyph_scale=glyph_scale, **kwargs,
            )
            self._pickable.extend((position, solution.source) for position in positions)

        for primary in primaries or ():
            positions = [transform(tuple(primary), t) for t in times]
            series.append((primary_color, positions))

        self.plotter.remove_bounds_axes()
        # location="origin" - see bifurcation_view's own comment on its
        # identical call for why (not PyVista's own default, "closest").
        self.plotter.show_bounds(
            xtitle=xlabel if xlabel is not None else _data.solution_column_label(x, solutions),
            ytitle=ylabel if ylabel is not None else _data.solution_column_label(y, solutions),
            ztitle=zlabel if zlabel is not None else _data.solution_column_label(z, solutions),
            location="origin",
        )

        all_positions = [position for _color, positions in series for position in positions]
        glyph_size = _style.default_glyph_size(all_positions, scale=glyph_scale)
        glyph_actors = [
            self.plotter.add_mesh(pv.Sphere(radius=glyph_size, center=positions[0]), color=color)
            for color, positions in series
        ]
        tail_actors = [None] * len(series)

        def _advance(frame):
            for (color, positions), actor in zip(series, glyph_actors):
                actor.position = positions[frame]
            if tail:
                for index, (color, positions) in enumerate(series):
                    if tail_actors[index] is not None:
                        self.plotter.remove_actor(tail_actors[index])
                        tail_actors[index] = None
                    if frame > 0:
                        tail_actors[index] = self.plotter.add_mesh(
                            pv.lines_from_points(positions[:frame + 1]), color=color,
                        )

        self._last_view = "solution"

        if filename is not None:
            if filename.endswith(".gif"):
                self.plotter.open_gif(filename, fps=fps)
            else:
                self.plotter.open_movie(filename, framerate=fps)
            for frame in range(len(times)):
                _advance(frame)
                self.plotter.write_frame()
            self.plotter.close()
        else:
            # Deliberately not pyvista.Plotter.add_timer_event: confirmed
            # directly in the installed PyVista's own source
            # (pyvista.plotting.render_window_interactor.Timer.execute)
            # that its own callback loops internally, from step 0 up to
            # max_steps, in one single, synchronous burst on the first
            # real VTK TimerEvent - never returning to VTK's own event
            # loop in between steps, so no mouse/keyboard/close event
            # (including the one that would quit the window) can be
            # processed until every step has run. Harmless for a small,
            # finite max_steps (the whole burst finishes quickly, then
            # the timer self-destroys - see that method's own last
            # line), but exactly wrong for a deliberately-unbounded live
            # animation. Already reported and fixed upstream
            # (pyvista/pyvista#7956, fixed by pyvista/pyvista#7958,
            # released in PyVista 0.47.0 - this environment's own
            # installed 0.44.1 predates it), but this workaround stays
            # correct either way: it uses the same lower-level VTK timer
            # primitives PyVista's own (now-fixed) implementation relies
            # on internally, not a copy of its own buggy logic.
            # Registering a plain repeating VTK timer ourselves instead
            # - a real TimerEvent fires this callback once per tick,
            # returning control to the interactor in between, exactly
            # like every other event it processes - is what actually
            # keeps the window responsive while animating forever.
            frame_state = {"frame": 0}

            def _on_timer(*_args):
                _advance(frame_state["frame"])
                frame_state["frame"] = (frame_state["frame"] + 1) % len(times)
                self.plotter.render()

            self.plotter.iren.add_observer("TimerEvent", _on_timer)
            self.plotter.iren.create_timer(int(1000 / fps), repeating=True)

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
