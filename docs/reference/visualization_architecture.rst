Visualization Architecture
==============================

bifpy has two visualization packages, :mod:`bifpy.diagrams` and
:mod:`bifpy.views`, giving feature parity with Auto-07p's own two
plotting tools (PyPLAUT and PLAUT04 - see the manual's own "Plotting
Tool"/"The Plotting Tool PLAUT04" chapters, and :doc:`../guide/visualization`
for how to *use* either package). This chapter is the contributor-level
counterpart to that guide chapter: why the two packages are split the
way they are, the conventions both follow (largely inherited by
:mod:`bifpy.views` from :mod:`bifpy.diagrams`, built first), and the
non-obvious engineering behind :mod:`bifpy.views`'s own surface
stitching, picking, and animation features. It assumes no prior
familiarity with matplotlib's 3D toolkit or PyVista/VTK.

Two packages, one naming convention
------------------------------------------

**"Diagram" means static/2D; "view" means interactive/3D.** This
holds throughout bifpy's own code and documentation, not just as a
mnemonic: :mod:`bifpy.diagrams` (:func:`~bifpy.diagrams.bifurcation_diagram`,
:func:`~bifpy.diagrams.solution_diagram`) draws once, onto a
matplotlib :class:`~matplotlib.axes.Axes`, and returns; :mod:`bifpy.views`
(:class:`~bifpy.views.Viewer`) builds an interactive PyVista scene a
user rotates/pans/zooms, optionally picks points in, or animates.

The split is not just naming - it is a genuine dependency boundary.
PyVista pulls in VTK, one of the heavier dependency additions in the
scientific Python stack; :mod:`bifpy.diagrams` has no need for it at
all. Installing plain ``bifpy`` never requires PyVista - only
importing :mod:`bifpy.views` does, and even then only if a caller
explicitly opts in via the ``views`` extra (``pip install
bifpy[views]``). Both packages otherwise mirror each other's own
layout: a thin ``__init__.py`` facade re-exporting the public
functions/class, with private implementation modules behind it
(``_bifurcation.py``/``_solution.py``/``_style.py``/``_curves.py`` for
:mod:`bifpy.diagrams`; ``_viewer.py``/``_data.py``/``_style.py``/
``_curves.py``/``_picking.py``/``_animation.py`` for :mod:`bifpy.views`)
- the same convention :mod:`bifpy.auto` itself uses (:doc:`package_layout`).
The two packages' own private modules are deliberately *not* shared
with each other, even where the underlying logic looks similar (column
resolution, in particular, is implemented twice) - keeping each
package's own dependency graph genuinely independent was judged more
valuable than removing a small amount of duplication, given the
concrete cost (a hard PyVista import) of the alternative.

:mod:`bifpy.views` is exclusively 3D, with no 2D mode - even though
PLAUT04 itself has one. :mod:`bifpy.diagrams`'s own 2D/3D toggle (a
plain ``z=None`` vs. ``z=<something>`` argument on the same function)
already covers 2D-natural data without perspective distortion, one
Python call away in the same session; PLAUT04 needs its own 2D mode
because it is otherwise a separate, standalone program a user would
have to launch specifically for that. That reason does not apply to
bifpy, so :class:`~bifpy.views.Viewer` was kept 3D-only rather than
duplicating :mod:`bifpy.diagrams`'s own 2D capability a second time.

The "build, don't show" convention
------------------------------------------

Neither package ever displays anything on its own initiative -
:func:`~bifpy.diagrams.bifurcation_diagram`/:func:`~bifpy.diagrams.solution_diagram`
never call :func:`matplotlib.pyplot.show`;
:meth:`~bifpy.views.Viewer.solution_view`/:meth:`~bifpy.views.Viewer.bifurcation_view`
only build up a PyVista scene, and nothing appears until the caller
explicitly calls :meth:`~bifpy.views.Viewer.show` themselves. Both
match Auto-07p's own ``plot(hide=True)`` build-don't-show convention,
and both exist specifically so a caller can keep composing before
deciding when, or whether, to display anything - draw several branches
onto the same :class:`~matplotlib.axes.Axes`, embed a diagram inside a
larger :func:`matplotlib.pyplot.subplots` grid, or build up a
:class:`~bifpy.views.Viewer` scene across several calls before a single
:meth:`~bifpy.views.Viewer.show`.

This convention shapes several smaller API choices that are each easy
to get subtly wrong by relaxing "build, don't show" even slightly:

- ``ax=None`` resolves to :func:`matplotlib.pyplot.gca` only when no
  ``z=`` is given; given a ``z=``, it resolves to
  ``plt.gcf().add_subplot(projection="3d")`` instead - never
  :func:`~matplotlib.pyplot.gca` unconditionally, which would silently
  hand back whatever 2D axes happens to be current rather than a
  genuinely 3D one. If a caller *does* pass an explicit ``ax`` that
  does not match what ``z`` implies (a 2D ``ax`` with ``z`` given, or
  the reverse), both functions raise a clear error immediately rather
  than letting a confusing failure happen deep inside matplotlib's own
  code.
- When ``ax`` is given (explicitly, or resolved from
  :func:`~matplotlib.pyplot.gca` above), neither function ever calls
  :func:`matplotlib.pyplot.figure`/:func:`~matplotlib.pyplot.subplots`
  itself. This is what lets these functions compose with a caller's own
  ``plt.subplots(2, 2)`` grid, a :class:`~matplotlib.gridspec.GridSpec`
  layout, or :meth:`~matplotlib.axes.Axes.twinx` - drawing only onto
  the given ``Axes``, never conjuring a new figure of its own.
- ``color_list=None`` pulls from matplotlib's *own active* color cycle
  (``ax._get_lines.get_next_color()``/``plt.rcParams['axes.prop_cycle']``),
  not a hardcoded bifpy palette - so a diagram respects whatever style
  sheet (``plt.style.use(...)``) is already active instead of always
  looking the same regardless of it. :class:`~bifpy.views.Viewer`
  reads this same active cycle for its own default coloring, for the
  same cross-tool-consistency reason, even though PyVista/VTK has no
  notion of a matplotlib style sheet itself.
- ``**kwargs`` on both :mod:`bifpy.diagrams` functions forwards
  straight through to the underlying ``ax.plot``/``ax.scatter`` calls,
  so a caller can reach ordinary matplotlib styling (``linewidth``,
  ``alpha``, ``zorder``, ...) without bifpy needing a named parameter
  for every one. :meth:`~bifpy.views.Viewer.solution_view`/
  :meth:`~bifpy.views.Viewer.bifurcation_view` forward their own
  ``**kwargs`` only to the draw call they make, deliberately *never*
  to :class:`~bifpy.views.Viewer`'s own constructor - the top-level
  convenience functions :func:`~bifpy.views.solution_view`/
  :func:`~bifpy.views.bifurcation_view` (below) once forwarded every
  keyword to both, so a ``pyvista.Plotter``-level argument like
  ``off_screen=`` crashed confusingly deep inside PyVista's own
  ``add_mesh``. Anyone needing that level of control is expected to
  use :class:`~bifpy.views.Viewer` directly
  (``Viewer(off_screen=True).solution_view(...)``), keeping the free
  functions genuinely a thin, one-shot convenience rather than a
  second, parallel way to configure a ``Viewer``.
- ``xlabel``/``ylabel``/``zlabel`` are always applied via
  :meth:`~matplotlib.axes.Axes.set_xlabel`/``set_ylabel``/``set_zlabel``
  themselves, never as a separately drawn text artist - so a caller's
  own later call to the same setter on the returned ``Axes`` cleanly
  overrides bifpy's own label, exactly like any other matplotlib plot,
  rather than leaving an orphaned duplicate label behind.

:class:`~bifpy.views.Viewer`'s own two view methods **return ``self``**,
enabling chaining
(``viewer.solution_view(a).solution_view(b).show()``) - the same
"return the thing further customization happens on" precedent
:mod:`bifpy.diagrams` already set by returning its own ``Axes``, at the
same coarse "draw a whole diagram's worth of content" grain both
packages operate at (not PyVista's own ``Plotter.add_mesh()``, which
returns a single mesh's own finer-grained actor - a different
precedent, for a different grain of operation). ``clear`` is a single
keyword argument on both view methods with a context-sensitive
default: ``False`` (overlay) when the same method is called again,
matching :mod:`bifpy.diagrams`'s own precedent of overlaying multiple
branches/orbits on one ``Axes``; ``True`` (clear first) when switching
from one view method to the other - always explicitly overridable
either way. Top-level convenience functions
(:func:`~bifpy.views.solution_view`/:func:`~bifpy.views.bifurcation_view`,
alongside the :class:`~bifpy.views.Viewer` class itself) always create
a fresh ``Viewer``, draw, call :meth:`~bifpy.views.Viewer.show`, and
return the ``Viewer`` - matching what PyVista's own analogous top-level
convenience function, ``pyvista.plot()``, does internally.

Surface stitching: a genuine bifpy extension
--------------------------------------------------------

The ``style="surface"`` draw style (both :meth:`~bifpy.views.Viewer.solution_view`
and :meth:`~bifpy.views.Viewer.bifurcation_view`) stitches several
related curves - several orbits along a branch, or several
one-parameter continuations at different fixed values of a second
parameter - into one continuous, shaded sheet. PLAUT04 itself only
ever does this for a solution view (``plaut04/src/solution.c++``); a
bifurcation view's own surface style is a genuine bifpy addition
beyond PLAUT04 parity, motivated by building up the classic "cusp
catastrophe" equilibrium surface (Poston and Stewart, "Catastrophe
Theory and Its Applications", 1978) from several independent
one-parameter continuations - see :doc:`../tutorial/two_parameter_continuation`
for the underlying continuation technique this visualizes.

The real engineering problem this style solves: the curves being
stitched together generally have **neither a matching point count nor
matching relative positions**. A periodic orbit's own mesh is fixed by
``ntst``/``ncol``, so two orbits along one branch always have the same
count - but even then, Auto-07p's own adaptive meshing
(``settings["iad"]``) can place those points at different *relative*
positions along two structurally similar orbits, so matching counts
alone does not guarantee the *k*-th point of one curve corresponds to
the *k*-th point of another. Separate one-parameter runs (the
cusp-surface case) do not even have matching counts to begin with -
six runs of the same model at six fixed parameter values produced six
different point counts in practice, no two alike.

The fix, in :mod:`bifpy.views._curves`, is to resample every curve
being stitched onto a shared, evenly-spaced parametrization by its own
*intrinsic* position, via piecewise-linear interpolation
(:func:`~bifpy.views._curves.resample_curve`), rather than by raw
index: :attr:`~bifpy.results.PeriodicOrbit.normalized_time` for
``solution_view`` (a real, physically meaningful phase Auto-07p
already provides), or normalized cumulative Euclidean arclength for
``bifurcation_view`` (:func:`~bifpy.views._curves.normalized_arclength`,
since a bifurcation branch has no field of its own playing this role).
Arclength is not an arbitrary choice of parametrization - it is
exactly the quantity Auto-07p's own pseudo-arclength continuation
algorithm already parametrizes a branch by (see
:class:`~bifpy.results.Tangent`'s own docstring, citing Keller and
Kuznetsov - also :doc:`../bibliography`), specifically because it stays
single-valued and monotonic through a fold, where an individual
coordinate does not. This also fixed a latent bug in an earlier,
matching-count-only version of the solution-view surface: two orbits
with the same point *count* are not guaranteed to have them at the
same *relative* positions, for the ``iad`` reason above - silently
mismatched despite passing a "same size" check that looks sufficient
at first glance.

Special-point glyphs and labels are placed at each curve's own
*original*, non-resampled points, not reinterpolated ones - a fold or
branch point is a specific real point Auto-07p found, never something
to approximate by interpolation - reusing a shared
:func:`~bifpy.views._curves.draw_markers_and_labels` helper factored
out of the ordinary line/tube drawing path specifically so the surface
path could reuse it unchanged. Both surface styles reject any
``coloring`` other than ``None`` and ignore ``stability`` - a single
connected sheet has no well-defined way to color or dim individual
curves differently within it, matching PLAUT04's own single-material
surface rendering.

A second, unrelated gap surfaced while building the cusp-surface
example and is worth knowing about when extending either package's own
column resolution: neither :mod:`bifpy.diagrams` nor :mod:`bifpy.views`
could originally plot a *fixed* (never continued) parameter as an axis
at all, since column resolution only ever checked continued
parameters/state. :attr:`~bifpy.results.SolutionPoint.all_parameters`
is only populated for *labeled* points, not every point, so this
cannot be read the way a continued parameter's per-point value can -
both packages instead look the value up on any one labeled point that
has it (branch start/end almost always do) and broadcast that single
value across the whole branch. This is exact, not an approximation: a
parameter Auto-07p holds fixed for a run is, by construction, the same
number at every point on it.

Picking: nearest recorded point, not a mesh vertex
------------------------------------------------------------

:meth:`~bifpy.views.Viewer.enable_picking` lets a user click a rendered
point and see its own eigenvalues/Floquet/map multipliers plotted
against the relevant stability boundary - the imaginary axis for
eigenvalues, the unit circle for Floquet/map multipliers, drawn
**only** when the picked point actually has that kind of data, since
the two boundaries answer genuinely different stability questions and
PLAUT04 itself never conflates them (a design traced directly from
PLAUT04's own source, ``plaut04/src/gmain.c++``'s ``lookForThePoint``/
``myMousePressCB``).

The nearest-point search (:func:`~bifpy.views._picking.nearest_source`)
deliberately works over **plain recorded (coordinate, source) pairs**
bifpy itself tracks - never PyVista's own mesh/vertex-id picking
(``enable_point_picking(picker="point", use_picker=True)``), even
though PyVista can hand one back directly. A "tube" or "surface" draw
style's own underlying mesh has many more vertices than real data
points, through extrusion or resampling - a raw mesh vertex id would
not correspond to an actual computed point the way the original,
undecorated coordinates always do. :class:`~bifpy.views.Viewer` keeps
its own flat list of every (coordinate, source) pair drawn by any
``solution_view``/``bifurcation_view`` call (reset whenever either
clears the scene), where ``source`` is the *original*
:class:`~bifpy.results.SolutionPoint` even in surface mode - never a
resampled/interpolated point, which has no eigenvalue/multiplier data
of its own to show. For a solution view specifically, multiplier data
belongs to the *whole* periodic orbit, not to an individual mesh point
along it - clicking anywhere along one orbit's own curve resolves to
the same single source, unlike a bifurcation view, where each branch
point generally carries its own, different data.

Animation: a general engine, one ready-made frame transform
------------------------------------------------------------------------

:meth:`~bifpy.views.Viewer.animate_solution` steps a glyph along one or
more solutions' own meshes over real time - either into a live,
continuously-updating window (PyVista's own
``Plotter.add_timer_event``-driven ``actor.position =`` pattern) or
pre-rendered to a ``.gif``/``.mp4`` file (``open_gif``/``open_movie``,
the latter needing the optional ``imageio-ffmpeg`` dependency, part of
the same ``views`` extra as PyVista itself). Both delivery modes share
one method, selected by whether ``filename`` is given, rather than two
separate methods - and, unlike PLAUT04's own C++ implementation (a
continuously-running Open Inventor scenegraph engine with no
discrete/steppable API of its own, reimplemented here on PyVista's own
idiomatic primitives instead, since PyVista has no equivalent engine),
covers both general step-through-time animation *and* the
CR3BP-specific rotating-to-inertial-frame conversion PLAUT04 calls
"Satellite Animation" together, from the start.

The CR3BP conversion itself (:func:`~bifpy.views._animation.cr3bp_to_inertial_frame`/
:func:`~bifpy.views._animation.cr3bp_primaries` - see
:doc:`../guide/overview`'s own coverage of the restricted three-body
problem for the underlying physics) is deliberately *not* hardcoded
into :meth:`~bifpy.views.Viewer.animate_solution` itself, unlike
PLAUT04's own C++. Instead, ``animate_solution`` accepts a single
generic ``to_inertial_frame(coordinate, time)`` callback, with the
CR3BP functions above as one ready-made implementation of it - chosen
because Auto-07p supports other rotating-frame problems too, and bifpy
has no rotating/inertial-frame notion anywhere else in its own code
(not even in the already-ported CR3BP demo itself, which stays in the
rotating frame throughout) - a single general hook generalizes
correctly where a hardcoded CR3BP special case would not.

Every solution being animated is resampled onto one shared real-time
timeline (:func:`~bifpy.views._animation.frame_times`/
:func:`~bifpy.views._animation.solution_positions`), scaled against the
*first* selected solution's own duration - a periodic orbit's own
``period``, or a homoclinic orbit's own ``truncation_length`` (the same
numeric role, "how long a real interval this represents", even though
a homoclinic orbit does not itself repeat). A solution with no such
duration at all (a bare algebraic/equilibrium point, or a general
boundary value solution) can still be selected *alongside* others that
do have one; it is handled by linearly rescaling its own single
``normalized_time`` sweep to span the shared window exactly once,
since it fundamentally cannot repeat the way a periodic quantity can.
``animate_solution`` raises immediately if the *first* selected
solution itself has no duration, since nothing would be left to scale
the shared timeline against.

Testing convention: inspect the scene, don't compare pixels
------------------------------------------------------------------------

Both packages' own test suites (``tests/test_diagrams.py``,
``tests/test_views.py``) inspect the underlying scene object model
directly, never rendered pixels: ``ax.lines``/``.get_color()``/
``ax.collections``/``ax.texts`` for :mod:`bifpy.diagrams`;
``plotter.actors``/``actor.prop.color``/
``actor.mapper.dataset.n_points``/``.bounds``/``.points`` for
:mod:`bifpy.views`. Screenshot/pixel comparison is avoided
deliberately, not just as a theoretical concern: even a genuine,
correctly rendered :class:`~bifpy.views.Viewer` scene under headless
rendering (``pyvista.Plotter(off_screen=True)``, which still produces
a real software-rendered image rather than a blank frame on a machine
with no GPU/DRI driver available) prints harmless driver-fallback
noise to stderr, and rendering in general is sensitive to
anti-aliasing/font/driver differences a pixel comparison would need to
tolerate anyway. ``tests/test_views.py`` sets
``pyvista.OFF_SCREEN = True`` once at import time, mirroring
``tests/test_diagrams.py``'s own ``matplotlib.use("Agg")`` - both
disable any attempt at a real display before either package's own code
runs, keeping the whole suite runnable in a headless CI-like
environment.

This concludes the visualization-specific material. Continue to
:doc:`testing_conventions` for this project's broader testing
conventions, or :doc:`index` for the Developer Reference's own top
level.
