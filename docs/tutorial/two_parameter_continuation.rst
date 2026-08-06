Two-Parameter Continuation
============================

:doc:`branch_switching` showed the mechanics of continuing a fold,
Hopf, or branch point's own locus in a second parameter. This chapter
looks more closely at *why* that locus is worth computing, and at the
further, still more degenerate points such a locus can itself pass
through.

Codimension: how many conditions pin down a point
-------------------------------------------------------

**Codimension** counts how many independent scalar conditions define
an object, within however many parameters are available. A fold is
defined by one condition (its test function vanishes): generically,
that carves out isolated points from a one-parameter family, but a
whole *curve* from a two-parameter family, and a *surface* from a
three-parameter family - one dimension lower than the parameter space
itself, whatever that space's own dimension is. A fold is therefore
**codimension one**. Two independent conditions holding
simultaneously - for instance, "this is a fold" *and* "this fold is
also degenerate in a particular further way" - is **codimension two**,
and generically only occurs at isolated points even within a
two-parameter family. This is exactly the pattern already seen:
:doc:`special_points` catalogued the codimension-one bifurcations
(fold, Hopf, branch point, period-doubling, torus), each an isolated
point in *one* parameter; :doc:`branch_switching` showed each becoming
a *curve* once a second parameter is freed; this chapter is about the
still-more-special points such a curve can pass through.

The cusp: two folds meeting tangentially
--------------------------------------------

The cleanest example is the **cusp normal form**,

.. math::

   \mu + \lambda x - x^3 = 0,

parametrized by :math:`\lambda` and :math:`\mu`. For fixed
:math:`\lambda > 0`, this is exactly the same S-shaped curve in
:math:`(\mu, x)` seen in :doc:`introduction` (with :math:`\mu` playing
the role :math:`p` played there), with two folds at
:math:`\mu = \pm \frac{2}{3\sqrt3}\lambda^{3/2}` - found by solving
:math:`\partial_x(\mu + \lambda x - x^3) = \lambda - 3x^2 = 0`
together with the equation itself. As :math:`\lambda \to 0^+`, the two
folds move toward each other, meeting exactly at the origin when
:math:`\lambda = 0`; for :math:`\lambda < 0` there is no fold at all
(the cubic is monotonic in :math:`x`, one real root for every
:math:`\mu`). The point :math:`(\lambda, \mu) = (0, 0)` where the two
fold curves meet tangentially is exactly a
:attr:`~bifpy.results.PointType.CUSP` point - codimension two, since
it takes two simultaneous conditions ("this is a fold" *and*
"the fold locus's own tangent is degenerate here too") to pin it down.

Restarting from a fold found while continuing in :math:`\mu` alone
(:math:`\lambda` fixed at 1, exactly as in :doc:`branch_switching`),
with :math:`\lambda` also freed, traces out the whole two-armed locus
- Auto-07p is never told the closed-form answer above, only the
equation itself:

.. figure:: /_static/images/tutorial/cusp_locus.svg
   :alt: The two-armed fold locus of the cusp normal form in the (lambda, mu) plane, meeting tangentially at the cusp point at the origin.
   :width: 65%
   :align: center

   The fold locus of the cusp normal form, computed by bifpy exactly
   as in :doc:`branch_switching` - both arms found by restarting from
   the same fold in opposite ``ds`` directions. They meet only at the
   cusp point, matching :math:`\mu = \pm\frac{2}{3\sqrt3}\lambda^{3/2}`
   exactly (verified directly against this closed form in
   :doc:`../guide/demos`'s "cusp" entry).

This exact model and code appear in full, with every value checked
against real Auto-07p, as ``cusp_fold_locus_continuation.py`` - see
:doc:`../guide/demos`.

Other codimension-two points
---------------------------------

The cusp is only one of several codimension-two points a
:class:`~bifpy.results.PointType` can report, each arising where a
*different* pair of codimension-one conditions coincide - see
:doc:`special_points` for what each coinciding pair means physically:

.. list-table::
   :header-rows: 1
   :widths: 30 70

   * - Point type
     - Coincidence
   * - :attr:`~bifpy.results.PointType.CUSP`
     - Two fold curves meet tangentially (above).
   * - :attr:`~bifpy.results.PointType.BOGDANOV_TAKENS`
     - A fold curve and a Hopf curve meet.
   * - :attr:`~bifpy.results.PointType.GENERALIZED_HOPF`
     - A Hopf curve changes from producing sub- to super-critical
       oscillations (also called a Bautin point).
   * - :attr:`~bifpy.results.PointType.ZERO_HOPF`
     - A Hopf curve's own frequency drops to zero, meeting a fold
       curve of equilibria (also called fold-Hopf).
   * - :attr:`~bifpy.results.PointType.FOLD_FLIP`,
       :attr:`~bifpy.results.PointType.FOLD_TORUS`,
       :attr:`~bifpy.results.PointType.FLIP_TORUS`,
       :attr:`~bifpy.results.PointType.TORUS_TORUS`
     - The map-iteration analogues of the above, for
       :data:`~bifpy.auto.IPS_MAP` continuations.
   * - :attr:`~bifpy.results.PointType.RESONANCE_1_1`,
       ``_1_2``, ``_1_3``, ``_1_4``
     - "Strong resonance" points on a torus-bifurcation curve, where
       the quasi-periodic dynamics born there are instead
       exactly periodic with a small rational winding number.

Each is detected the same way any bifurcation is (:doc:`special_points`):
by monitoring the *pair* of test functions that define it and watching
for both to vanish simultaneously, while continuing whichever
codimension-one locus is already being traced (a fold locus, a Hopf
locus, ...) - not something a bifpy user requests directly, only
something that shows up, correctly labeled, in
:attr:`SolutionPoint.point_type <bifpy.results.SolutionPoint.point_type>`
if and when continuation happens to reach one.

A codimension-two point is itself a valid restart point for a
*third*-parameter continuation, tracing out its own locus in three
parameters - the same :data:`~bifpy.auto.ISW_SPECIAL_POINT_LOCUS`
pattern from :doc:`branch_switching`, one dimension further up, though
genuinely three-parameter problems are less common in practice and are
not covered further in this tutorial - see
:doc:`../guide/auto_constants` and Auto-07p's own manual for the
complete generality.

Continue to :doc:`general_bvps_and_connecting_orbits` for Auto-07p's
most general kind of problem: boundary value problems that are
neither an equilibrium nor a periodic orbit, including connecting
(homoclinic and heteroclinic) orbits.
