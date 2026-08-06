Running Continuations
========================

Two functions, :func:`bifpy.auto.run` and :func:`bifpy.auto.restart`,
drive every continuation bifpy performs. This chapter is the complete
reference to both - the tutorial (:doc:`../tutorial/first_run`,
:doc:`../tutorial/branch_switching`, :doc:`../tutorial/periodic_orbits`)
introduces the same material progressively; this chapter instead
documents every argument in full.

``run``: a cold start
------------------------

.. code-block:: python

   run(func, stpnt, settings, icu=(1,), pvls=None, bcnd=None, icnd=None, fopt=None,
       uzr=None, ifixed=None, ipsi=None, irev=None, dat=None, keep_output=False,
       jac=None, bcnd_jac=None, icnd_jac=None, fopt_jac=None, thl=None, thu=None,
       uzstop=None, stop=None, sp=None, parnames=None, unames=None, transpile=False)

Continues a family of solutions starting from a user-supplied initial
guess, and returns a :class:`~bifpy.results.ContinuationResult`
(:doc:`results_and_output`). ``func``/``stpnt``/``pvls``/``bcnd``/
``icnd``/``fopt`` and their ``*_jac`` analytic-derivative counterparts
are the plain Python callbacks documented in full in
:doc:`defining_a_model`. ``settings`` is documented in
:doc:`auto_constants`; every field left out defaults to Auto-07p's own
real default value, the same way a real ``c.xxx`` file that omits an
AUTO-constant does.

``icu`` is Auto-07p's own ``ICP`` - the list of parameter indices to
continue in, **always 1-based**, matching Auto-07p's own ``PAR``/
``ICP`` numbering directly (subtract 1 to index
``parameters``/``state``/``all_parameters`` with the same value - see
:mod:`bifpy.auto`'s own module docstring for why this one convention
is 1-based when everything else in bifpy is 0-based). Defaults to
``(1,)``, Auto-07p's own real ``ICP`` default. For a mesh-based
problem type with its own period-like reserved slot (a periodic
orbit, a general BVP with Floquet multipliers, or a parabolic
wave-train/time-evolution sub-mode), including that slot's own
``*_INDEX`` constant (:data:`~bifpy.auto.PERIOD_INDEX` and similar) in
``icu`` is what makes it a free, varying unknown; leaving it out is
not an error - it simply stays fixed at whatever value the starting
point had (genuinely useful in its own right: Auto-07p's own "tfc"
demo traces an isola, a closed loop of periodic orbits at one *fixed*
period, in two other parameters instead).

``parnames``/``unames`` are Auto-07p's own ``parnames``/``unames``
AUTO-constants: ``{index: name}`` dicts, 1-based, matching
``PAR(*)``/``U(*)`` numbering directly. Once given, a name may be used
in place of the matching number anywhere an index is otherwise
accepted - ``icu``, ``uzr``, ``uzstop``, ``thl``, ``thu`` - exactly as
in a real Auto-07p ``c.xxx`` file (see the cusp example in
:doc:`../tutorial/two_parameter_continuation`, which addresses
everything by name throughout).

``uzr``/``uzstop`` are Auto-07p's own ``UZR``/``UZSTOP``
AUTO-constants: ``{parameter_index: value_or_values}`` dicts.
``uzr``-labeled points are recorded without stopping the run;
``uzstop``-labeled points always stop it. Both produce points with
``point_type`` :attr:`~bifpy.results.PointType.USER_SPECIFIED_VALUE`.
See :doc:`../tutorial/special_points`.

``stop`` is Auto-07p's own ``STOP`` AUTO-constant: a list of strings,
each a fixed type code immediately followed by a whole number, e.g.
``stop=["HB3", "UZ3"]`` - stop as soon as the 3rd Hopf bifurcation or
3rd user-defined point (whichever comes first) is reached, matching a
real ``c.xxx`` file's own ``STOP`` syntax verbatim (see
:doc:`auto_constants` for the complete list of valid type codes).
Unlike real Auto-07p itself, which silently ignores an entry it
cannot parse, bifpy validates every entry immediately and raises
``ValueError`` before any computation starts if one is malformed.

``sp`` is Auto-07p's own ``SP`` AUTO-constant: a list of strings, each
a fixed type code, *optionally* followed by a whole number - unlike
``stop`` above, the number may be left out entirely. A bare code
(``sp=["LP"]``) turns detection of that type on regardless of
``ilp``/``isp``; a trailing ``0`` (``"LP0"``) turns it off; a trailing
positive count (``"HB3"``) turns it on and stops at the ``n``\ th
occurrence, the same behavior ``stop`` provides. ``sp`` predates
``stop`` in Auto-07p's own history and exists mainly for the on/off
override ``stop`` alone cannot express (see :doc:`auto_constants`).
Validated the same way ``stop`` is.

``ifixed``/``ipsi``/``irev`` are only meaningful for HomCont
(``settings["ips"]`` equal to :data:`~bifpy.auto.IPS_HOMCONT`) - see
:doc:`homcont`.

``dat`` supplies the whole starting orbit's own shape directly,
instead of computing it point by point in ``stpnt`` (``stpnt`` is
still called in this case, for parameter values only - whatever state
it computes is discarded in favor of ``dat``'s own data). Only
meaningful for :data:`~bifpy.auto.IPS_GENERAL_BVP` or
:data:`~bifpy.auto.IPS_HOMCONT`. Accepts three shapes:

- A path to an existing file already in Auto-07p's own plain-text
  format (time, then that point's own state, one mesh point per
  line) - useful for reusing a real Auto-07p demo's own bundled
  ``.dat`` file verbatim.
- Any bifpy-returned orbit object with ``normalized_time``/``state``
  attributes (:class:`~bifpy.results.HomoclinicOrbit`,
  :class:`~bifpy.results.PeriodicOrbit`,
  :class:`~bifpy.results.BoundaryValueSolution`, ...) - a labeled
  point's own orbit from an earlier ``run``/``restart`` call, passed
  directly, with no reshaping.
- A plain ``(times, states)`` pair of array-likes - the shape to
  reshape external data into, for example the result of
  :func:`scipy.integrate.solve_ivp` (``times`` from its own ``t``
  array, rescaled to increase monotonically since Auto-07p rescales
  whatever range it finds to :math:`[0, 1]` itself regardless;
  ``states`` from its own ``y`` array transposed, ``y.T``, since
  ``solve_ivp``'s own ``y`` is ``ndim``-by-``len(t)``, the opposite
  orientation from bifpy's own row-per-point convention).

``thl``/``thu`` are Auto-07p's own ``THL``/``THU`` AUTO-constants -
per-parameter and per-state-component weights in the pseudo-arclength
step-size equation (:doc:`../tutorial/following_a_branch`); most
commonly, ``thl={PERIOD_INDEX: 0.0}`` to exclude the period from the
arclength measure entirely, useful whenever the period varies over a
much larger scale than everything else being continued.

``keep_output`` (default ``False``) leaves Auto-07p's own raw output
files in place afterwards instead of deleting them - see
:attr:`ContinuationResult.output_directory <bifpy.results.ContinuationResult.output_directory>`.
Useful for debugging, or for inspecting a file format bifpy does not
itself parse into the result object.

``transpile`` (default ``False``) runs this continuation through
bifpy's own native-execution fast path instead of the interpreted
``ctypes`` one - compiling ``func``/``stpnt``/... straight to a real,
standalone Auto-07p executable, typically far faster for a model whose
own residual evaluation dominates run time, with
:data:`~bifpy.auto.AUTO_JACOBIAN` (an exact, automatically-derived
analytic Jacobian - see the ``jac``/``bcnd_jac``/``icnd_jac``/
``fopt_jac`` parameters above) available only through it. See
:doc:`native_execution` for the complete picture: what it requires,
what a callback can and cannot do under it, and when it is (and is
not) worth using.

``run`` raises ``ValueError`` immediately, without starting a
subprocess, for a variety of programming errors caught ahead of time
(an unsupported ``settings["ips"]``, a missing required ``*_jac``
callback, a malformed ``stop`` entry, an unresolvable name in
``icu``/``uzr``/etc.) and :exc:`~bifpy.auto.AutoError` if Auto-07p
itself does not complete successfully - its own raw output and
captured stdout are always preserved for inspection in that case,
included in the exception's own message, regardless of
``keep_output``.

``restart``: resuming from a found point
---------------------------------------------

.. code-block:: python

   restart(func, settings, restart_point, icu=(1,), isw=ISW_SPECIAL_POINT_LOCUS,
           stpnt=None, pvls=None, bcnd=None, icnd=None, fopt=None, uzr=None,
           ifixed=None, ipsi=None, irev=None, source_ips=None, keep_output=False,
           jac=None, bcnd_jac=None, icnd_jac=None, fopt_jac=None, thl=None, thu=None,
           uzstop=None, stop=None, sp=None, parnames=None, unames=None, ty=None,
           transpile=False)

Resumes from a point a previous :func:`~bifpy.auto.run` or
:func:`~bifpy.auto.restart` call already found (Auto-07p's own
``IRS`` restart mechanism), rather than starting cold. Every argument
shared with ``run`` above follows the identical convention.
``restart_point`` must be a labeled :class:`~bifpy.results.SolutionPoint`
from a previous algebraic, equilibrium, or periodic-orbit
continuation, with its ``tangent`` field populated - true for every
labeled point bifpy produces for these problem types, so in practice
simply a point taken from an earlier result. ``stpnt`` is optional
here and, for most restarts, genuinely never called - Auto-07p reads
the starting point back from ``restart_point`` directly. The one
exception is a restart whose target problem type has a genuinely
larger state dimension than ``restart_point``'s own (for example,
switching from a parabolic-wave equilibrium onto the doubled
wave-ODE state a wave train needs) - passing the model's own ordinary
``stpnt`` here is always safe, even where it is never actually called.

``isw`` selects what kind of restart Auto-07p performs:

- :data:`~bifpy.auto.ISW_SPECIAL_POINT_LOCUS` (``2``, the default):
  continue the *locus* of the same kind of special point
  ``restart_point`` is - needs one more free parameter in ``icu``
  than found the original point (:doc:`../tutorial/branch_switching`,
  :doc:`../tutorial/two_parameter_continuation`).
- :data:`~bifpy.auto.ISW_HOPF_TO_PERIODIC_ORBIT` (``1``): branch-switch
  from a Hopf bifurcation, found while continuing an *equilibrium*,
  directly onto the family of periodic orbits that bifurcate from it
  (:doc:`../tutorial/periodic_orbits`) - despite the name, this is
  numerically Auto-07p's ordinary ``ISW=1``, used implicitly for
  every cold start too, not a distinct restart mode in Auto-07p's own
  numbering; Auto-07p's own setup code recognizes this specific
  situation (restarting at a Hopf point while targeting a
  periodic-orbit continuation) automatically.
- Auto-07p's manual documents further values (for example ``ISW=-1``
  for ordinary branch-switching at a branch point or period-doubling
  bifurcation for an ODE, or ``ISW=3`` for a branch point's locus in a
  system with no relevant symmetry, needing two extra free
  parameters); ``isw`` accepts any of these as a plain integer even
  though bifpy has not itself named a constant for each one.

``settings["ips"]`` for a restart is the problem type of *this*
restart run - usually, but not always, the same as ``restart_point``'s
own. ``source_ips`` names ``restart_point``'s own problem type
whenever it genuinely differs (the Hopf-to-periodic-orbit case is
exactly this: ``restart_point`` came from
:data:`~bifpy.auto.IPS_EQUILIBRIUM`, but ``settings["ips"]`` is
:data:`~bifpy.auto.IPS_PERIODIC_ORBIT`) - defaulting to
``settings["ips"]`` otherwise. This only affects the header written
into the restart file (which problem type produced
``restart_point``), never which Fortran driver actually runs
(``settings["ips"]`` alone decides that, exactly as for ``run``).

.. important::

   **A periodic-orbit-specific wrinkle.** For
   :data:`~bifpy.auto.IPS_ALGEBRAIC_SYSTEM` and
   :data:`~bifpy.auto.IPS_EQUILIBRIUM`, one ``restart`` call from the
   original special point is enough to trace the whole locus. For
   :data:`~bifpy.auto.IPS_PERIODIC_ORBIT` restarting fresh from a
   plain, just-found special point, Auto-07p's own extended-system
   setup instead produces only a short "generating starting data"
   sub-run - a handful of points ending in one new labeled point, not
   the locus itself. Tracing the actual locus needs a *second* call
   to ``restart``, from that new point:

   .. code-block:: python

      result = run(func, stpnt, settings, icu=[1, PERIOD_INDEX])
      fold = next(point for ... if point.point_type == PointType.FOLD)
      generated = restart(func, settings, icu=[1, 2, PERIOD_INDEX], restart_point=fold)
      starting_point = next(point for point in generated.branches[0].points if point.is_labeled)
      locus = restart(func, settings, icu=[1, 2, PERIOD_INDEX], restart_point=starting_point)

``ty`` overrides the restart-file solution-type code Auto-07p writes
for ``restart_point`` (normally derived automatically from its own
``point_type``) - rarely needed; see the docstring of
:func:`~bifpy.auto.restart` itself for when Auto-07p's own automatic
choice is not what is wanted.

``transpile`` follows exactly the same convention as ``run``'s own
(:doc:`native_execution`) - a restart already writes the real restart
file (Auto-07p's own ``IRS`` mechanism) this needs regardless of
``transpile``, so there is nothing restart-specific to know beyond
what that chapter already covers.

Two worked examples
-------------------------

Continuing a fold's own locus in two parameters
(:doc:`../tutorial/branch_switching`):

.. code-block:: python

   result = run(func, stpnt, settings, icu=[1])
   fold = next(
       point for branch in result.branches for point in branch.points
       if point.point_type == PointType.FOLD
   )
   fold_locus = restart(func, settings, icu=[1, 2], restart_point=fold)

Branch-switching from a Hopf point onto periodic orbits
(:doc:`../tutorial/periodic_orbits`):

.. code-block:: python

   equilibrium_result = run(func, stpnt, equilibrium_settings, icu=[1])
   hopf = next(
       point for branch in equilibrium_result.branches for point in branch.points
       if point.point_type == PointType.HOPF_BIFURCATION
   )
   periodic_orbit_settings = dict(equilibrium_settings, ips=IPS_PERIODIC_ORBIT)
   orbits = restart(
       func, periodic_orbit_settings, icu=[1, PERIOD_INDEX],
       restart_point=hopf, isw=ISW_HOPF_TO_PERIODIC_ORBIT,
   )

Continue to :doc:`auto_constants` for the complete reference to every
``settings`` field used above.
