Branch Switching and Bifurcation Loci
========================================

:doc:`special_points` catalogued the different bifurcations Auto-07p
can detect. This chapter shows what to do *at* one: continue onto a
different family of solutions that passes through it, or continue the
bifurcation point itself as a curve in a second parameter.

A model with an exact branch point
-------------------------------------

To see branch switching concretely, we need a model with a genuine
crossing of two solution families - unlike a fold, where the curve
smoothly turns back on itself. Consider

.. math::

   F(u_1) = (u_1 - p_1)(u_1 - p_2) + p_3 = 0.

Whenever :math:`p_3 = 0`, this factors, and two distinct solution
families coexist: :math:`u_1 = p_1` and :math:`u_1 = p_2`. They cross
exactly where :math:`p_1 = p_2 = u_1` - a branch point, in the sense
of :doc:`special_points`. (:math:`p_3` "unfolds" this crossing: away
from :math:`p_3 = 0` the two families either merge into one smooth
curve or split apart entirely, depending on its sign - the subject of
:doc:`two_parameter_continuation`.)

.. code-block:: python

   def normal_form(state, parameters):
       u1 = state[0]
       p1, p2, p3 = parameters[0], parameters[1], parameters[2]
       return [(u1 - p1) * (u1 - p2) + p3]

   def starting_point(state, parameters, normalized_time):
       parameters[0] = 1.0   # p1
       parameters[1] = 2.0   # p2
       parameters[2] = 0.0   # p3
       state[0] = 1.0        # sits on the u1 = p1 family

Automatic branch switching
------------------------------

Continuing this model in :math:`p_1` alone starts out on the
:math:`u_1 = p_1` family and runs straight into the branch point at
:math:`p_1 = p_2 = 2`. Auto-07p can switch onto the *other* family
automatically, right there in the same :func:`~bifpy.auto.run` call,
via the ``mxbf`` AUTO-constant - the maximum number of branch points
to switch at automatically (``mxbf=0`` disables this; a positive value
traces the new family in both directions from each branch point found,
up to that many times):

.. code-block:: python

   settings = dict(
       ips=auto.IPS_EQUILIBRIUM,
       ndim=1, npar=3,
       nmx=50, ntst=0, ncol=0, iad=0,
       ilp=1, isp=1, mxbf=2, iads=1,
       itmx=8, itnw=7, nwtn=5, jac=0,
       ds=0.05, dsmin=0.001, dsmax=0.1,
       rl0=-10.0, rl1=10.0, a0=-1e300, a1=1e300,
       epsl=1e-7, epsu=1e-7, epss=1e-5,
   )
   result = auto.run(normal_form, starting_point, settings, icu=[1])

.. figure:: /_static/images/tutorial/branch_switching.svg
   :alt: Two crossing solution families u1 = p1 and u1 = p2, meeting at a branch point, with the second automatically traced by mxbf.
   :width: 75%
   :align: center

   The two families of the AP BP normal form, crossing at a branch
   point. bifpy's own ``run`` call above found both: the primary
   family it started on (blue), and the second family (orange) that
   ``mxbf`` switched onto automatically at the branch point.

``result.branches`` now holds *two* branches: the family continuation
started on, and the new one ``mxbf`` switched onto, as its own,
separate :class:`~bifpy.results.SolutionBranch`. This is the general
pattern: whenever branch switching happens (automatically via
``mxbf``, or, for ODEs, via a restart with Auto-07p's ``ISW=-1`` - see
Auto-07p's own manual, "Description of AUTO-Constants" chapter, "ISW"
section, for exactly when each mechanism applies), the switched-onto
family is reported as an additional
:class:`~bifpy.results.SolutionBranch` in the same
:class:`~bifpy.results.ContinuationResult`, not merged into the one
continuation started on.

Continuing a bifurcation's own locus
----------------------------------------

A different, and in practice more common, question is not "what is
the *other* family through this bifurcation?" but "as I let a
*second* parameter vary too, how does the location of this
bifurcation itself move?" The answer is a curve - the bifurcation's
own **locus** - traced by :func:`~bifpy.auto.restart`\ ing from the
labeled point with one more free parameter than the original run
used, and ``isw`` set to
:data:`~bifpy.auto.ISW_SPECIAL_POINT_LOCUS`:

.. code-block:: python

   from bifpy.auto import restart

   bp = next(
       point for point in result.branches[0].points
       if point.point_type == auto.PointType.BRANCH_POINT
   )
   locus = restart(
       normal_form, settings, icu=[1, 2],
       restart_point=bp, isw=auto.ISW_SPECIAL_POINT_LOCUS,
   )

Here ``icu=[1, 2]`` frees both :math:`p_1` and :math:`p_2` (one more
entry than the original ``icu=[1]``), and Auto-07p now continues the
*branch point itself* as :math:`p_1` and :math:`p_2` both vary,
holding the branch point condition satisfied at every step - the same
augmented-system idea from :doc:`following_a_branch`, with one further
equation added (that a branch point occurs) rather than only the
perpendicularity condition. For this particular normal form the answer
is exactly the diagonal :math:`p_1 = p_2 = u_1`, confirmed directly by
running the code above.

This is exactly the same mechanism (:data:`~bifpy.auto.ISW_SPECIAL_POINT_LOCUS`)
used to continue a **fold** or **Hopf** locus, not only a branch
point's - restarting from any of these with one extra free parameter
in ``icu`` traces its locus in two parameters. Continuing such a
locus, and the codimension-two points it can itself pass through, is
the subject of :doc:`two_parameter_continuation`.

.. important::

   The number of *additional* free parameters needed depends on the
   kind of point and, for a branch point, on whether the underlying
   problem has a relevant symmetry - see Auto-07p's own manual,
   "Description of AUTO-Constants" chapter, "ISW" section, and
   :doc:`../guide/auto_constants` for the complete rule. Getting this
   wrong produces an immediate, clear Auto-07p error ("Insufficient
   number of parameters in ICP") rather than a silently wrong answer.

Branch-switching onto periodic orbits
------------------------------------------

One more restart pattern deserves a preview here, even though it is
covered in full in :doc:`periodic_orbits`: restarting from a
**Hopf bifurcation** point, found while continuing an *equilibrium*,
directly onto the family of *periodic orbits* that bifurcates from it.
Unlike everything above, this changes the problem type entirely
(``settings["ips"]`` becomes :data:`~bifpy.auto.IPS_PERIODIC_ORBIT`,
genuinely different from the equilibrium run that found the Hopf
point) and uses :data:`~bifpy.auto.ISW_HOPF_TO_PERIODIC_ORBIT` instead
of :data:`~bifpy.auto.ISW_SPECIAL_POINT_LOCUS` - not a locus
continuation at all, but a branch switch onto a family of a
fundamentally different kind of object (a periodic orbit is an entire
trajectory, not a single point). :doc:`periodic_orbits` explains why,
and works through the full example.

Continue to :doc:`periodic_orbits` to extend everything covered so far
- continuation, special points, and branch switching - from algebraic
equations to the periodic solutions of ODEs.
