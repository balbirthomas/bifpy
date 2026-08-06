Results and Output
=====================

Auto-07p writes its results to a set of plain-text files (``fort.7``,
``fort.8``, ``fort.9``, and, in Python-command mode, restart/data
files with their own naming convention - see Auto-07p's own manual,
"Output Files" chapter). bifpy parses all of this into ordinary Python
objects and returns them directly - a
:class:`~bifpy.results.ContinuationResult` - rather than asking a
caller to read any file itself. This chapter documents that data
model completely.

The shape of a result
--------------------------

.. code-block:: text

   ContinuationResult
   └── branches: tuple[SolutionBranch, ...]
       └── points: tuple[SolutionPoint, ...]

:class:`~bifpy.results.ContinuationResult` is what
:func:`~bifpy.auto.run`/:func:`~bifpy.auto.restart` return: a tuple of
:class:`~bifpy.results.SolutionBranch` objects, each holding the
:class:`~bifpy.results.SolutionPoint`\ s Auto-07p computed along that
branch, in computed order. Most continuations produce exactly one
branch; a second appears whenever automatic branch switching
(``mxbf``, :doc:`../tutorial/branch_switching`) or a restart onto a
genuinely new family adds one. A :class:`~bifpy.results.SolutionBranch`
also supports lookup by column name or point-type keyword directly
(``branch["solution_measure"]``, ``branch.labeled_points`` for only
the points Auto-07p wrote a full record for - see below) - see its
own class docstring for the complete indexing behavior.

Every point: the common fields
------------------------------------

Every :class:`~bifpy.results.SolutionPoint`, labeled or not, carries:

``point_type`` / ``point_type_code``
   What kind of point this is (:class:`~bifpy.results.PointType` -
   see :doc:`../tutorial/special_points`) and Auto-07p's own raw
   numeric code for it (its ``TY`` column - kept alongside so
   Auto-07p's manual can be cross-referenced by the exact code it
   uses; the same :attr:`~bifpy.results.PointType` can correspond to
   more than one code depending on problem type - a fold is code 2
   for an algebraic system but code 5 for an ODE).

``parameters`` / ``state``
   The continued parameters and the state, as 0-based tuples (see
   :doc:`../tutorial/first_run` for this convention). For any
   problem type with a whole mesh of values at each point (a
   periodic orbit, a general BVP, a stationary parabolic profile),
   ``state`` instead holds each state component's own *maximum* value
   anywhere on the mesh (Auto-07p's own ``fort.7`` "MAX U(i)"
   columns) - a summary for an overview plot, not any single physical
   point's own value; the full profile is available separately (see
   below).

``solution_measure``
   A single summary number - by default the solution's :math:`L_2`
   norm (``settings["iplt"] = 0`` - see :doc:`auto_constants`).

``branch_number`` / ``point_number`` / ``label``
   Auto-07p's own identifiers - a positive branch number, this
   point's 1-based position within its branch, and a unique label
   (``0`` if this point was never saved as a labeled point - see
   ``is_labeled`` below). bifpy always reports these as plain
   positive numbers, even though Auto-07p's own raw files encode
   extra information (stability, periodic-orbit-branch membership) as
   a sign on some of them - see ``stability`` below for where that
   information actually is instead.

``stability``
   :class:`~bifpy.results.Stability` - ``STABLE``, ``UNSTABLE``, or
   ``NOT_EVALUATED`` (a three-valued enum, deliberately not a plain
   boolean - a problem type with no associated dynamics, like a plain
   algebraic system, never has this question asked of it at all, a
   genuinely different thing from "asked, and the answer was no").
   Derived from the eigenvalues/Floquet multipliers below.

Labeled points: everything Auto-07p kept in full
-------------------------------------------------------

Auto-07p does not write every computed point to its own restart-data
file (``fort.8``) - only **labeled** points: bifurcations, user-
requested output (``npr``/``uzr``/``uzstop``), and endpoints. A
:class:`~bifpy.results.SolutionPoint`'s
:attr:`~bifpy.results.SolutionPoint.is_labeled` property is true
exactly when ``label != 0``. Only labeled points carry the following
- all ``None`` otherwise:

``tangent`` / ``all_parameters`` / ``extended_state``
   :class:`~bifpy.results.Tangent` - the curve's own rate of change
   with respect to arclength at this point, exactly what
   :func:`~bifpy.auto.restart` needs to resume from it (see
   :doc:`running_continuations`) - together with every one of the
   model's own parameter values (not only the continued ones - see
   :doc:`../tutorial/first_run`'s ``parameters`` vs.
   ``all_parameters`` distinction) and, for the one problem type that
   needs it (an optimization with more than two free parameters),
   Auto-07p's own extended internal state. Populated for a labeled
   point of an algebraic, equilibrium, or (via
   :attr:`PeriodicOrbit.tangent <bifpy.results.PeriodicOrbit.tangent>`
   instead) periodic-orbit continuation.

``eigenvalues`` / ``floquet_multipliers`` / ``map_multipliers``
   Complex-number tuples - the equilibrium eigenvalues, periodic-orbit
   Floquet multipliers, or map multipliers underlying ``stability``
   above (see :doc:`../tutorial/special_points`,
   :doc:`../tutorial/periodic_orbits`). Populated whenever
   ``settings["iid"]`` is at least 1 (its default) and the problem
   type produces one of these at all - parsed from ``fort.9``, unlike
   everything else in this chapter, which comes from ``fort.7``/
   ``fort.8``.

``periodic_orbit`` / ``homoclinic_orbit`` / ``boundary_value_solution`` / ``optimality_orbit``
   The full computed shape of this point's own solution - see below.
   At most one is ever set, matching this run's own problem type.

Full solution shapes
-------------------------

For any problem type with more to a solution than a single vector, a
labeled point's full shape is one of four classes, all sharing the
same basic form: a sequence of mesh points, each with its own
:class:`~bifpy.results.NamedValues` state, and a corresponding
:attr:`normalized_time` (or, for :class:`~bifpy.results.HomoclinicOrbit`,
the actual time) in :math:`[0, 1]`:

- :class:`~bifpy.results.PeriodicOrbit` (``point.periodic_orbit``) -
  one full period of a periodic-orbit continuation
  (:doc:`../tutorial/periodic_orbits`), with its own
  :class:`~bifpy.results.PeriodicOrbitTangent`.
- :class:`~bifpy.results.HomoclinicOrbit` (``point.homoclinic_orbit``)
  - a HomCont connecting orbit (:doc:`homcont`), with its own
  :class:`~bifpy.results.HomoclinicOrbitTangent`.
- :class:`~bifpy.results.BoundaryValueSolution`
  (``point.boundary_value_solution``) - a general BVP or stationary/
  time-evolution parabolic-PDE profile
  (:doc:`../tutorial/general_bvps_and_connecting_orbits`), with its
  own :class:`~bifpy.results.BoundaryValueSolutionTangent`.
- :class:`~bifpy.results.OptimalityOrbit`
  (``point.optimality_orbit``) - the primal and adjoint state of an
  optimization-of-periodic-solutions extremum
  (:data:`~bifpy.auto.IPS_OPTIMIZATION_OF_PERIODIC_SOLUTIONS`), with
  its own :class:`~bifpy.results.OptimalityOrbitTangent`.

These are exactly the objects :func:`~bifpy.auto.run`'s own ``dat``
argument accepts directly (:doc:`running_continuations`), so a
labeled point's own orbit can seed a fresh continuation with no
reshaping at all.

``NamedValues``
--------------------

Every mesh point's own state (and every ``parameters``/``state``/
``all_parameters`` tuple above) is a
:class:`~bifpy.results.NamedValues` - an ordinary tuple, indexable by
plain integer exactly as before, but *also* indexable by name once
``parnames``/``unames`` registered one for that position (see
:doc:`running_continuations` and the cusp example in
:doc:`../tutorial/two_parameter_continuation`) -
``point.parameters["lambda"]`` alongside ``point.parameters[0]``. A
position with no registered name still has one: an automatically
generated placeholder matching Auto-07p's own convention
(``"PAR(3)"``, ``"U(2)"``, ...).

Where the raw output goes: ``keep_output``
-------------------------------------------------

Auto-07p's own raw output files are written to a fresh temporary
directory for the duration of a run, and deleted once parsed - unless
``keep_output=True``, in which case they are left in place, and their
path is available afterward as
:attr:`ContinuationResult.output_directory
<bifpy.results.ContinuationResult.output_directory>`. A *failed* run's
output is always left in place regardless of ``keep_output`` (see
:doc:`running_continuations`), since it is useful evidence for
diagnosing what went wrong.

Continue to :doc:`visualization` to plot any of the data above
directly.
