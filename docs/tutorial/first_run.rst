Your First Continuation Run
============================

This chapter writes the example from :doc:`introduction` from scratch,
explaining every piece. By the end you will be able to read (and
write) any call to :func:`bifpy.auto.run`.

The model: a function and a starting guess
--------------------------------------------

Auto-07p needs two things from you to continue a family of solutions
of

.. math::

   f(x, p) = 0:

1. **The equation itself**, :math:`f`, as a Python function.
2. **A starting guess** - one point that (at least approximately)
   satisfies :math:`f(x, p) = 0`, to seed the very first step.

In bifpy these are two plain Python functions, ``func`` and ``stpnt``,
with a fixed calling convention (documented in full in
:mod:`bifpy.auto._worker`; summarized here). For our cubic,

.. code-block:: python

   def equation(state, parameters):
       x = state[0]
       p = parameters[0]
       return [x**3 - x - p]

   def starting_point(state, parameters, normalized_time):
       state[0] = 0.0
       parameters[0] = 0.0

A few conventions to notice, all of which hold for *every* bifpy
model, not just this one:

- ``state`` and ``parameters`` are always plain Python lists (Auto-07p
  itself calls them :math:`U` and :math:`PAR`), indexed from 0 -
  ``state[0]`` is the first state component, ``parameters[0]`` the
  first parameter. This is an ordinary, 0-based Python convention;
  contrast it with ``icu`` below, which is not.
- ``equation`` *returns* a new list - one entry per state component,
  the right-hand side of :math:`f(x, p) = 0` evaluated at that state
  and those parameters. For a system with :math:`n` state components
  this list must always have exactly :math:`n` entries, in the same
  order as ``state``.
- ``starting_point`` instead *writes into* ``state`` and
  ``parameters`` in place, and returns nothing - it is called once,
  before continuation begins, to fill in the very first point. Its
  third argument, ``normalized_time``, matters only for boundary value
  problems (see :doc:`periodic_orbits`); for a plain algebraic system
  like this one it is always ``0.0`` and can be ignored, as it is
  here.
- The starting guess does not need to satisfy :math:`f = 0` exactly -
  ``(0, 0)`` here gives :math:`f(0, 0) = 0^3 - 0 - 0 = 0`, an exact
  root by luck, but in general Auto-07p refines whatever guess it is
  given by Newton's method before continuation ever begins. A guess
  that is merely close usually works fine; see
  :doc:`../guide/notes_on_using_bifpy` for when it does not.

Settings: telling Auto-07p about the problem's own shape
-----------------------------------------------------------

Auto-07p is a single, general-purpose engine that handles many
different *kinds* of problem (algebraic systems, ODEs, boundary value
problems, and more - see :doc:`../guide/overview` for the complete
list). A dict of **AUTO-constants** tells it which kind this run is,
how large the problem is, and how to control the numerics. bifpy calls
this dict ``settings``, and its keys match Auto-07p's own AUTO-constant
names, lowercased:

.. code-block:: python

   from bifpy import auto

   settings = dict(
       ips=auto.IPS_ALGEBRAIC_SYSTEM,
       ndim=1, npar=1,
       nmx=200, ntst=20, ncol=4, iad=3,
       ilp=1, isp=2, iads=1, itmx=9, itnw=5, nwtn=3, jac=0,
       ds=0.01, dsmin=0.001, dsmax=0.05,
       rl0=-2.0, rl1=2.0, a0=-1e300, a1=1e300,
       epsl=1e-7, epsu=1e-7, epss=1e-5,
   )

This looks like a lot for one cubic equation, and for a first read it
is fine to treat most of it as boilerplate you copy from
:mod:`bifpy.auto.__init__`'s own module-level example and adjust.
Still, it is worth knowing what each group means, since every one of
them will matter for a less trivial model:

``ips``
   The problem type. :data:`~bifpy.auto.IPS_ALGEBRAIC_SYSTEM` selects
   the plain algebraic system :math:`f(x, p) = 0` - no time
   derivative, no boundary conditions. :doc:`periodic_orbits` and
   :doc:`general_bvps_and_connecting_orbits` introduce the other
   values ``ips`` can take. See :doc:`../guide/auto_constants` for the
   complete list.

``ndim``, ``npar``
   The dimension of ``state`` (1 here, since there is one unknown
   :math:`x`) and of ``parameters`` (1, for :math:`p`) respectively.
   These must match ``equation``'s own lists exactly, or Auto-07p will
   read or write past the end of them.

``nmx``
   The maximum number of continuation steps to take before stopping,
   regardless of anything else - a safety limit, not a target.

``ntst``, ``ncol``, ``iad``
   Discretization settings that only matter for boundary value
   problems (an algebraic system has no mesh to discretize at all);
   included here only because they are required struct fields with no
   useful "off" value. :doc:`periodic_orbits` explains what they
   actually control.

``ilp``, ``isp``
   Turn fold detection (``ilp``) and bifurcation-point detection
   (``isp``) on. Setting either to ``0`` disables that kind of
   detection entirely - occasionally useful for speed once you already
   know where the bifurcations are (see
   :doc:`../guide/notes_on_using_bifpy`), but on by default here since
   finding that first fold is exactly the point of this example.

``iads``, ``itmx``, ``itnw``, ``nwtn``, ``jac``
   Control the adaptive step-size algorithm and Newton's method's own
   convergence behavior - see :doc:`following_a_branch`.
   ``jac=0`` means "use finite-difference derivatives," the simplest
   choice and a safe default for a first model (see
   :doc:`../guide/defining_a_model` for supplying analytic
   derivatives instead).

``ds``, ``dsmin``, ``dsmax``
   The pseudo-arclength step size and its allowed range - the heart of
   :doc:`following_a_branch`.

``rl0``, ``rl1``, ``a0``, ``a1``
   Bounds that stop continuation if the free parameter (``rl0``/
   ``rl1``) or a solution measure (``a0``/``a1``) leaves the given
   range. Here ``rl0=-2.0, rl1=2.0`` simply keeps :math:`p` from
   wandering too far from the interesting part of the curve;
   ``a0``/``a1`` are left essentially unbounded.

``epsl``, ``epsu``, ``epss``
   Newton-iteration and step-size convergence tolerances - reasonable
   defaults for most problems, revisited in
   :doc:`../guide/notes_on_using_bifpy`.

.. tip::

   Every key left out of ``settings`` falls back to Auto-07p's own
   real default - the same value a ``c.xxx`` constants file that omits
   that key would use (see
   :class:`bifpy.auto._capi.BifpySettings`'s own class docstring). The
   dict above is written out in full for a first example, but in
   practice you only ever need to give the keys whose default is
   *wrong* for your problem.

Running it
-----------

The free parameter to continue in is given separately, as ``icu``
(Auto-07p's own ``ICP``):

.. code-block:: python

   result = auto.run(equation, starting_point, settings, icu=[1])

.. important::

   ``icu`` is **1-based**, matching Auto-07p's own ``PAR``/``ICP``
   numbering directly - ``icu=[1]`` means "continue in
   ``parameters[0]``," *not* ``parameters[1]``. This is the one place
   in bifpy where indices are not plain 0-based Python indices; every
   other list (``state``, ``parameters`` themselves,
   :attr:`~bifpy.results.SolutionPoint.all_parameters`) is 0-based as
   usual. See :mod:`bifpy.auto`'s own module docstring for why this
   inconsistency is deliberate rather than an oversight: it lets an
   index taken directly from Auto-07p's own manual, or printed in its
   own diagnostic output, be used in ``icu`` completely unchanged.

Reading the result
--------------------

:func:`~bifpy.auto.run` returns a
:class:`~bifpy.results.ContinuationResult`: a tuple of
:class:`~bifpy.results.SolutionBranch` objects, each holding the
:class:`~bifpy.results.SolutionPoint`\ s Auto-07p computed along that
branch, in the order it computed them.

.. code-block:: python

   >>> len(result.branches)
   1
   >>> for point in result.branches[0].points:
   ...     print(point.point_type, point.parameters[0], point.state[0])
   PointType.END_POINT 0.0 0.0
   PointType.FOLD 0.3849... -0.5774...
   PointType.END_POINT 2.0 1.3122...

Every point carries a :attr:`~bifpy.results.SolutionPoint.point_type`
- an ordinary point along the branch is
:attr:`~bifpy.results.PointType.REGULAR_POINT` and is not printed
above only because none happened to be selected for output between
the two end points at this coarse a step size; increasing ``dsmax`` or
inspecting the branch more closely would reveal them. The
:attr:`~bifpy.results.PointType.FOLD` point in the middle is exactly
the bifurcation seen in :doc:`introduction`'s own figure. Its
existence, and its precise location, were never told to Auto-07p in
advance - only detected, during continuation, from the point where a
particular test function (see :doc:`special_points`) crosses zero.

To trace the *other* half of the S-curve - the part below and to the
left of the origin in the figure - continuation must run in the
opposite direction, by giving ``ds`` a negative sign:

.. code-block:: python

   backward = auto.run(equation, starting_point, dict(settings, ds=-0.01), icu=[1])

This is exactly how the two halves of :doc:`introduction`'s own figure
were produced: one call with ``ds=0.01`` and one with ``ds=-0.01``,
both starting from the same point.

.. note::

   Why does the same starting point produce two different curves?
   Continuation only ever moves in *one* direction along the solution
   family from wherever it starts - the sign of ``ds`` picks which.
   Starting from :math:`(x, p) = (0, 0)`, a point right in the middle
   of the S-curve, ``ds > 0`` heads toward increasing :math:`p`
   (through the upper-right fold) and ``ds < 0`` toward decreasing
   :math:`p` (through the lower-left fold) - see
   :doc:`following_a_branch` for exactly what "direction" means here.

Continue to :doc:`following_a_branch` to see how continuation actually
computes each step, and why the step-size settings above matter.
