Visualization
==============

bifpy provides two independent plotting packages, matching Auto-07p's
own two plotting tools - a static one (Auto-07p's PyPLAUT, here
:mod:`bifpy.diagrams`) and an interactive 3D one (Auto-07p's PLAUT04,
here :mod:`bifpy.views`) - see the manual's own "Plotting Tool"/"The
Plotting Program PLAUT04" chapters [DoedelOldeman2021]_.
:doc:`../tutorial/visualization` introduces both; this chapter is the
complete reference.

bifpy.diagrams
------------------

:func:`bifpy.diagrams.bifurcation_diagram` and
:func:`bifpy.diagrams.solution_diagram` both accept ``x``/``y``/``z``
(an int index or a resolved name - :doc:`../tutorial/visualization`),
draw onto a given or automatically resolved ``ax``, and share a
common set of further keyword arguments:

``stability``
   Draw unstable runs dashed rather than uniformly (``True`` by
   default) - Auto-07p's own PLAUT/PLAUT04 convention, read from
   :attr:`SolutionPoint.stability <bifpy.results.SolutionPoint.stability>`.

``coloring``
   How curves and points are colored, drawing from ``color_list``:

   - ``"branch"``: by :attr:`SolutionBranch.branch_number
     <bifpy.results.SolutionBranch.branch_number>` - branches sharing
     a number share a color.
   - ``"curve"``: sequentially, in draw order - always distinct, even
     for two branches that happen to share a branch number.
   - ``"type"`` (:func:`~bifpy.diagrams.bifurcation_diagram`'s own
     default): colors each special point's own marker by its
     :class:`~bifpy.results.PointType` (see ``point_colors``), leaving
     the curve itself one neutral color.
   - ``"stability"``: colors each solid/dashed run directly by its own
     :class:`~bifpy.results.Stability` (``color_list[0]`` stable,
     ``color_list[1]`` unstable) - Auto-07p's own PLAUT04 default
     ("blue is stable, and red is unstable"); needs ``stability=True``.

``color_list``, ``point_markers``, ``point_colors``
   Override the palette/marker used by ``coloring``/special-point
   markers respectively.

``label_points``
   Annotate every labeled point with its Auto-07p label number.

``legend``
   Whether to draw a legend (``True`` by default).

``xlabel``/``ylabel``/``zlabel``
   Override the automatically derived axis labels.

Neither function calls :func:`matplotlib.pyplot.show`; both return
the :class:`~matplotlib.axes.Axes` drawn on. Giving ``z`` switches
either to a 3D plot on a
:class:`~mpl_toolkits.mplot3d.axes3d.Axes3D` automatically.

bifpy.views
---------------

:class:`bifpy.views.Viewer` is the interactive, PyVista-based
counterpart, matching PLAUT04 directly - install with
``pip install bifpy[views]`` (a separate, optional dependency;
:mod:`bifpy.diagrams` needs none of it). Its
:meth:`~bifpy.views.Viewer.bifurcation_view`/
:meth:`~bifpy.views.Viewer.solution_view` methods accept the same
``x``/``y``/``z`` and coloring arguments as
:mod:`bifpy.diagrams`'s functions above (a ``Viewer`` is always 3D -
all three axes are required), plus:

``clear``
   Whether this call replaces the previous view or overlays onto it -
   defaults to clearing only when switching between a bifurcation
   view and a solution view, keeping consecutive calls of the *same*
   kind overlaid by default (see
   :doc:`../tutorial/visualization`'s overlay example).

:meth:`~bifpy.views.Viewer.show` displays the accumulated view (never
called automatically by ``bifurcation_view``/``solution_view``
themselves, mirroring :mod:`bifpy.diagrams`'s own laziness) - the two
top-level convenience functions,
:func:`bifpy.views.bifurcation_view`/:func:`bifpy.views.solution_view`,
instead create a fresh ``Viewer``, draw, display immediately, and
return the ``Viewer`` for further use.

Two further ``Viewer`` capabilities have no :mod:`bifpy.diagrams`
equivalent, since they depend on genuine interactivity:

:meth:`~bifpy.views.Viewer.enable_picking`
   Click a point in the rendered view to inspect its own
   :class:`~bifpy.results.SolutionPoint` directly - PLAUT04's own
   point-picking, useful for reading off a label to restart from
   without leaving the plot.

:meth:`~bifpy.views.Viewer.animate_solution`
   Animate a periodic or connecting orbit's own state advancing
   around its cycle - PLAUT04's own solution animation.

Continue to :doc:`notes_on_using_bifpy` for practical guidance on
getting a continuation to behave well in the first place, before
there is anything worth plotting.
