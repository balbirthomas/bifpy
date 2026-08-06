AUTO-Constants Reference
===========================

Every value that controls a continuation - problem size, discretization,
step size, tolerances, detection and stopping conditions - is an
**AUTO-constant**, Auto-07p's own term (from its own ``c.xxx``
constants file). bifpy exposes each one either as a field of the
``settings`` dict (:doc:`running_continuations`) or, for anything
variable-length or dict-shaped, as its own keyword argument to
:func:`~bifpy.auto.run`/:func:`~bifpy.auto.restart`. This chapter is
the complete reference, adapted from Auto-07p's own manual
("Description of AUTO-Constants" chapter) [DoedelOldeman2021]_.

.. tip::

   Every field below defaults, when left out of ``settings``, to
   exactly the value in this chapter's own "default" column - the
   same default a real ``c.xxx`` file that omits that AUTO-constant
   would get. See :class:`bifpy.auto._capi.BifpySettings`'s own class
   docstring for the exact policy this implements.

Problem constants
--------------------

.. list-table::
   :header-rows: 1
   :widths: 15 10 75

   * - Field
     - Default
     - Meaning
   * - ``ips``
     - ``1``
     - Problem type - see :doc:`overview` for the complete list of
       ``IPS_*`` values and what each one continues.
   * - ``ndim``
     - ``2``
     - The dimension of ``state`` - must match ``func``'s own list
       length exactly.
   * - ``npar``
     - ``36`` (:data:`~bifpy.auto._capi.NPARX`)
     - The number of parameter slots to allocate - must be at least
       as large as any reserved slot a problem type needs (see
       :doc:`../tutorial/periodic_orbits` for
       :data:`~bifpy.auto.PERIOD_INDEX`, and similar reserved indices
       for other problem types), even if the model itself uses fewer.
   * - ``nbc``
     - ``0``
     - The number of boundary conditions ``bcnd`` returns - only
       meaningful for :data:`~bifpy.auto.IPS_GENERAL_BVP` and its
       Floquet-multiplier variant.
   * - ``nint``
     - ``0``
     - The number of integral conditions ``icnd`` returns - same
       problem types as ``nbc``.
   * - ``jac``
     - ``0``
     - Whether analytic derivatives are supplied: ``0`` (finite
       differences throughout), ``1`` (fully analytic - every needed
       ``*_jac`` callback required), or ``-1`` (analytic state
       derivatives, finite-differenced parameter derivatives). See
       :doc:`defining_a_model`.

Discretization constants
----------------------------

Only meaningful for a mesh-based problem type (a periodic orbit, a
general BVP, HomCont, or a mesh-based parabolic sub-mode) - see
:doc:`../tutorial/periodic_orbits` for what orthogonal collocation
does with them.

.. list-table::
   :header-rows: 1
   :widths: 15 10 75

   * - Field
     - Default
     - Meaning
   * - ``ntst``
     - ``20``
     - Number of mesh intervals.
   * - ``ncol``
     - ``4``
     - Number of collocation points per mesh interval (2-7).
   * - ``iad``
     - ``3``
     - Re-adapt the mesh (to equidistribute discretization error)
       every ``iad`` steps; ``0`` disables adaptation.

Tolerances
--------------

.. list-table::
   :header-rows: 1
   :widths: 15 10 75

   * - Field
     - Default
     - Meaning
   * - ``epsl``
     - ``1e-7``
     - Newton-iteration convergence tolerance for the free
       parameter(s).
   * - ``epsu``
     - ``1e-7``
     - Newton-iteration convergence tolerance for the state.
   * - ``epss``
     - ``1e-5``
     - Convergence tolerance for locating a special point precisely
       (bisecting arclength once a test function's own sign change is
       detected - see :doc:`../tutorial/special_points`).
   * - ``itmx``
     - ``9``
     - Maximum number of iterations for locating a special point.
   * - ``nwtn``
     - ``3``
     - Number of full-Jacobian Newton steps before switching to a
       fixed-Jacobian (chord) corrector for the rest of that step.
   * - ``itnw``
     - ``5``
     - Maximum number of corrector (Newton) iterations per
       continuation step before it is judged non-convergent.

Continuation step size
----------------------------

See :doc:`../tutorial/following_a_branch` for the mathematics behind
each of these.

.. list-table::
   :header-rows: 1
   :widths: 15 10 75

   * - Field
     - Default
     - Meaning
   * - ``ds``
     - ``0.01``
     - Initial pseudo-arclength step size; its **sign** picks which
       direction continuation travels.
   * - ``dsmin``
     - ``0.005``
     - Minimum step size (once adaptive step control is enabled).
   * - ``dsmax``
     - ``0.1``
     - Maximum step size.
   * - ``iads``
     - ``1``
     - Re-adapt the step size (based on recent convergence behavior)
       every ``iads`` steps; ``0`` fixes the step size at ``ds``
       throughout.

``thl``/``thu`` (keyword arguments, not ``settings`` fields) are
per-parameter and per-state-component weights in the pseudo-arclength
equation - dicts, ``{index: weight}``, 1-based like ``icu``. The most
common use, from :doc:`running_continuations`, is
``thl={PERIOD_INDEX: 0.0}`` to exclude a periodic orbit's own period
from the arclength measure.

Diagram limits
------------------

.. list-table::
   :header-rows: 1
   :widths: 15 10 75

   * - Field
     - Default
     - Meaning
   * - ``nmx``
     - ``0``
     - Maximum number of continuation steps - a safety limit; ``0``
       means "stop immediately" (almost always set explicitly).
   * - ``rl0``, ``rl1``
     - :math:`\mp` machine max
     - Stop once the free parameter leaves :math:`[rl0, rl1]`.
   * - ``a0``, ``a1``
     - :math:`\mp` machine max
     - Stop once the principal solution measure (``iplt`` below)
       leaves :math:`[a0, a1]`.

``uzr``/``uzstop``/``stop`` (keyword arguments) add further stopping
and labeling conditions - see :doc:`running_continuations` and
:doc:`../tutorial/special_points`.

Free parameters
-------------------

``icu`` (a keyword argument, Auto-07p's own ``ICP``) selects which
parameter(s) are continued in - see :doc:`running_continuations` for
its full convention (1-based, and how many entries a given kind of
restart needs).

Computation constants
--------------------------

.. list-table::
   :header-rows: 1
   :widths: 15 10 75

   * - Field
     - Default
     - Meaning
   * - ``ilp``
     - ``1``
     - Fold detection: ``1`` on, ``0`` off.
   * - ``isp``
     - ``2``
     - Bifurcation-point detection: ``0`` off, ``1`` branch points
       only, ``2`` every kind of special point Auto-07p knows about
       for this problem type, ``3`` branch points for periodic
       orbits/BVPs specifically (see the manual's own quick-reference
       table for every value's exact scope).
   * - ``mxbf``
     - ``10``
     - Maximum number of branch points to automatically switch onto
       and trace (algebraic systems/equilibria only) - see
       :doc:`../tutorial/branch_switching`. Positive traces the new
       branch in both directions; negative traces only one.

``isw`` (a ``restart``-only keyword argument, not a ``settings``
field) selects the kind of restart - see :doc:`running_continuations`
for :data:`~bifpy.auto.ISW_SPECIAL_POINT_LOCUS`/
:data:`~bifpy.auto.ISW_HOPF_TO_PERIODIC_ORBIT` and the further values
Auto-07p's manual documents.

``sp`` (a keyword argument) overrides ``ilp``/``isp``'s own detection
choice on a per-type basis - a list of type codes, each optionally
followed by a whole number: a bare code (e.g. ``"LP"``) forces
detection of that type on; a trailing ``0`` (e.g. ``"LP0"``) forces it
off; a trailing positive count (e.g. ``"HB3"``) forces it on and adds
the same stopping behavior ``stop`` provides. Predates ``stop`` in
Auto-07p's own history and is kept mainly for the on/off override
``stop`` alone cannot express - see :doc:`running_continuations`.

Output control
------------------

.. list-table::
   :header-rows: 1
   :widths: 15 10 75

   * - Field
     - Default
     - Meaning
   * - ``iplt``
     - ``0``
     - Selects the "principal solution measure" reported as
       :attr:`SolutionPoint.solution_measure
       <bifpy.results.SolutionPoint.solution_measure>`: ``0`` for the
       :math:`L_2`-norm (most common); ``1`` to ``ndim`` for the
       maximum of that state component; ``-1`` to ``-ndim`` for its
       minimum; further ranges (see Auto-07p's own manual, "IPLT"
       section) select an integral or a component-wise :math:`L_2`
       norm instead.
   * - ``iid``
     - ``2``
     - Diagnostic detail written by Auto-07p (not itself parsed by
       bifpy beyond ``iid >= 1``, which is what makes
       :attr:`SolutionPoint.eigenvalues
       <bifpy.results.SolutionPoint.eigenvalues>`/
       ``floquet_multipliers``/``map_multipliers`` populated - see
       :doc:`results_and_output`). ``0`` none, ``1`` minimal, ``2``
       regular (recommended), ``3``-``5`` increasingly verbose,
       intended for direct inspection of Auto-07p's own diagnostic
       output rather than for bifpy's own parsed result.
   * - ``iis``
     - ``3``
     - How much of the branch-direction (tangent) vector Auto-07p
       writes per point - ``0`` never, ``1``-``2`` only at points from
       which branch-switching is possible, ``3`` (default) always.
       Lowering this shrinks output but can make a labeled point
       unusable as a later restart point - see
       :attr:`SolutionPoint.tangent <bifpy.results.SolutionPoint.tangent>`.
   * - ``npr``
     - ``0``
     - Regularly write labeled output every ``npr`` steps,
       independent of any bifurcation - ``0`` (or ``npr >= nmx``)
       writes none this way (special points are always written
       regardless).
   * - ``ibr``
     - ``0``
     - Initial branch number ``BR`` - ``0`` lets Auto-07p pick it
       automatically (starting at ``1`` for a fresh run); any other
       value fixes it, reported unchanged on every point as
       :attr:`SolutionBranch.branch_number
       <bifpy.results.SolutionBranch.branch_number>`. On ``restart``,
       an explicit nonzero value always wins; ``0`` instead inherits
       the restart point's own branch number unchanged.
   * - ``lab``
     - ``0``
     - Initial label number ``LAB`` - ``0`` lets Auto-07p pick it
       automatically (one past the highest label already in use, or
       ``1`` for a fresh run); any other value fixes the *first*
       labeled point's own :attr:`SolutionPoint.label
       <bifpy.results.SolutionPoint.label>`, with every later labeled
       point in the same run numbered from there. A nonzero value
       avoids the need to relabel after a non-appended continuation.

``parnames``/``unames`` (keyword arguments) register names for
``PAR(*)``/``U(*)`` positions - see :doc:`running_continuations`.

HomCont constants
---------------------

``nunstab``, ``nstab``, ``iequib``, ``itwist``, ``istart`` are
``settings`` fields, and ``ifixed``, ``ipsi``, ``irev`` are keyword
arguments, all meaningful only for
:data:`~bifpy.auto.IPS_HOMCONT` - see :doc:`homcont` for the complete
reference.

Continue to :doc:`results_and_output` for how a finished continuation's
own data - including the ``iid``-controlled eigenvalue/Floquet data
above - is represented in bifpy.
