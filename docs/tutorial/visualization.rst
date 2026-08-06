Visualization
==============

Every figure in this tutorial so far was assembled by hand from raw
:class:`~bifpy.results.SolutionPoint` data, to keep the focus on the
underlying mathematics. bifpy also ships two ready-made plotting
packages that do this directly from a
:class:`~bifpy.results.ContinuationResult`, matching the two diagram
types Auto-07p's own plotting tools have always provided: a
**bifurcation diagram** (a computed quantity against a continuation
parameter) and a **solution diagram** (the shape of one particular
computed solution).

bifpy.diagrams: static plots with matplotlib
--------------------------------------------------

:mod:`bifpy.diagrams` provides two functions,
:func:`~bifpy.diagrams.bifurcation_diagram` and
:func:`~bifpy.diagrams.solution_diagram`, both built on matplotlib.
Reusing the Hopf normal form from :doc:`periodic_orbits`:

.. code-block:: python

   import matplotlib.pyplot as plt
   from bifpy import diagrams

   fig, (ax_bif, ax_sol) = plt.subplots(1, 2)
   diagrams.bifurcation_diagram(equilibria, x=0, y="solution_measure", ax=ax_bif, label_points=True)
   diagrams.bifurcation_diagram(orbits, x=0, y="solution_measure", ax=ax_bif, label_points=True)
   diagrams.solution_diagram(orbits.branches[0].points[-1].periodic_orbit, x=0, y=1, ax=ax_sol)
   plt.show()

.. figure:: /_static/images/tutorial/diagrams_example.svg
   :alt: Left: bifurcation_diagram showing the equilibrium and periodic-orbit families with labeled special points. Right: solution_diagram showing one periodic orbit's own closed curve in phase space.
   :width: 100%
   :align: center

   Left: :func:`~bifpy.diagrams.bifurcation_diagram`, called twice on
   the same axes (once for the equilibrium family, once for the
   periodic-orbit family) - the same overlay pattern used to combine
   several runs into one figure throughout
   :doc:`../guide/demos`. Right: :func:`~bifpy.diagrams.solution_diagram`
   on a single orbit, drawing its closed curve in the
   :math:`(u_1, u_2)` phase plane.

A few conventions worth knowing:

- ``x``/``y``/``z`` accept either an integer (a 0-based index into
  ``parameters``/``state``, exactly the convention from
  :doc:`first_run`) or a string - a registered ``parnames``/``unames``
  name, or one of a few reserved names such as
  ``"solution_measure"`` (Auto-07p's own :math:`L_2`-like norm of the
  solution, used above) or ``"t"``/``"normalized_time"`` for
  :func:`~bifpy.diagrams.solution_diagram`.
- Both functions color solid where the solution is stable and dashed
  where it is unstable by default (``stability=True``) - reading
  directly from :attr:`SolutionPoint.stability
  <bifpy.results.SolutionPoint.stability>`, itself derived from the
  eigenvalues/Floquet multipliers discussed in :doc:`special_points`
  and :doc:`periodic_orbits`.
- Neither function calls :func:`matplotlib.pyplot.show` itself - both
  return the :class:`~matplotlib.axes.Axes` drawn on, so a caller
  decides when (or whether) to display or save the result, and can
  keep customizing it afterward, exactly like any other matplotlib
  plotting call.
- Giving a ``z`` argument switches either function to a 3D plot
  automatically (on a :class:`~mpl_toolkits.mplot3d.axes3d.Axes3D`) -
  useful for a diagram like the cusp locus in
  :doc:`two_parameter_continuation`, plotted against a third
  parameter.

bifpy.views: an interactive 3D viewer
------------------------------------------

For genuinely 3D, exploratory work - rotating a diagram freely,
overlaying many orbits, picking a point interactively to inspect it -
:mod:`bifpy.views` provides :class:`~bifpy.views.Viewer`, built on
`PyVista <https://pyvista.org/>`_ (which in turn wraps VTK), Auto-07p's
own PLAUT04 tool's direct equivalent. Unlike
:mod:`bifpy.diagrams`'s functions, a ``Viewer`` is a persistent object:
it remembers what it last drew, so successive calls can overlay onto
or replace the previous view.

.. code-block:: python

   from bifpy import views

   viewer = views.Viewer()
   viewer.bifurcation_view(equilibria, x=0, y="solution_measure", z="branch_number")
   viewer.bifurcation_view(orbits, x=0, y="solution_measure", z="branch_number", clear=False)
   viewer.show()

:mod:`bifpy.views` is a separate, optional package from
:mod:`bifpy.diagrams` (installed with ``pip install bifpy[views]``) -
:mod:`bifpy.diagrams` has no PyVista/VTK dependency at all, so an
installation that only ever needs static 2D figures does not need to
install it. See :doc:`../guide/visualization` for the complete
reference to both packages, including every coloring, marker, and
picking option.

Continue to :doc:`next_steps` for where to go once this tutorial is
finished.
