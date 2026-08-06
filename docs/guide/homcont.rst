HomCont
========

HomCont is Auto-07p's own dedicated toolkit for continuing homoclinic
and heteroclinic orbits in two or more parameters, including accurate
detection and continuation of the codimension-two singularities that
involve a unique connecting orbit. This chapter adapts Auto-07p's own
manual's "HomCont" chapter [DoedelOldeman2021]_, based on
[ChampneysKuznetsov1994]_ and its companion papers.
:doc:`../tutorial/general_bvps_and_connecting_orbits` gives the
conceptual introduction this chapter assumes.

.. note::

   Auto-07p's own manual describes its current HomCont implementation
   as experimental. This chapter documents it as bifpy exposes it
   today; treat any surprising result as worth double-checking against
   the demos in :doc:`demos`.

Selecting HomCont
---------------------

``settings["ips"]`` set to :data:`~bifpy.auto.IPS_HOMCONT` selects
homoclinic/heteroclinic continuation. ``settings["nbc"]``/
``settings["nint"]`` are irrelevant for this problem type - Auto-07p
sets them automatically. ``settings["jac"] = 1`` (analytic
derivatives, :doc:`defining_a_model`) is strongly recommended, since
the Jacobian is used extensively in linearizing at the equilibria and
evaluating boundary conditions and test functions - though this does
not necessarily mean Auto-07p uses the analytic Jacobian for
continuation itself.

HomCont-specific settings
------------------------------

Five further ``settings`` fields are only meaningful for
:data:`~bifpy.auto.IPS_HOMCONT`:

``nunstab`` / ``nstab``
   The number of unstable eigenvalues of the left-hand equilibrium
   (approached as :math:`t \to -\infty`) / stable eigenvalues of the
   right-hand equilibrium (approached as :math:`t \to +\infty`).
   Default ``-1``, meaning autodetection - almost always sufficient;
   the exception is starting from a homoclinic orbit to a saddle-node
   equilibrium with ``iequib != 1`` (below). Only one of the two
   generally needs to be specified explicitly, the other computed as
   ``ndim`` minus it.

``iequib``
   What kind of equilibrium/equilibria the orbit connects:

   - ``0``: hyperbolic, specified explicitly in ``pvls`` (stored in
     ``all_parameters[11:11+ndim]``, i.e.
     :data:`~bifpy.auto.HOMCONT_EQUILIBRIUM_STATE_INDEX` onward).
   - ``1`` (default): hyperbolic, solved for during continuation
     (initial values from ``stpnt``, same slots as above).
   - ``2``: a saddle-node (initial values from ``stpnt``, same slots).
   - ``-1``: heteroclinic, to two hyperbolic equilibria specified
     explicitly in ``pvls`` (left-hand in the same slots as ``0``
     above; right-hand in the following ``ndim`` slots).
   - ``-2``: heteroclinic, to two hyperbolic equilibria solved for
     during continuation (initial values from ``stpnt``, same layout
     as ``-1``).

``itwist``
   Whether the orbit's own orientation is computed (``0`` default,
   off; ``1`` on, by solving the adjoint variational equation for its
   unique bounded solution) - needed for Lin's-method-based homoclinic
   branch switching (below). If ``itwist`` is raised from ``0`` on a
   restart, Auto-07p generates the initial adjoint solution
   automatically; a dummy Newton step (:func:`~bifpy.auto.restart`
   with ``settings["nmx"] = 0``, or similar) is then needed before
   continuing further.

``istart``
   Controls how the starting orbit is obtained: ``1`` no special
   action; ``2`` an explicit solution from ``stpnt`` (cold start
   only); ``3`` the "homotopy" starting strategy (not available with
   ``iequib=2``); ``4`` a phase-shift so the equilibrium corresponds
   to :math:`t = 0` and :math:`t = 1` (needed when continuing a
   near-homoclinic periodic orbit into a genuine homoclinic one);
   ``5`` (default) like ``1`` for a cold start or a restart from an
   existing homoclinic solution, otherwise like ``4``; a negative
   value ``-N`` selects homoclinic branch switching (see Auto-07p's
   own manual's "ISTART" section and its homoclinic-branch-switching
   demo for the full, involved convention - reproduced in bifpy's own
   ``examples/auto`` HomCont branch-switching demos, see
   :doc:`demos`).

HomCont keyword arguments
--------------------------------

Three further keyword arguments to :func:`~bifpy.auto.run`/
:func:`~bifpy.auto.restart` are only meaningful for
:data:`~bifpy.auto.IPS_HOMCONT`:

``irev``
   If given (non-empty), the system is assumed reversible under
   :math:`t \to -t`, :math:`U(i) \to -U(i)` for every index ``i`` with
   a positive entry in ``irev`` - only half the orbit is then solved
   for, with a symmetry boundary condition, reducing the number of
   free parameters needed by one. Default: not reversible.

``ifixed``
   Labels of test functions to hold fixed - computes a locus, in one
   extra free parameter, of the singularity defined by that test
   function reaching zero. Default: none.

``ipsi``
   Labels of test functions to activate for detecting homoclinic
   bifurcations. Whenever a test function is activated, its
   corresponding parameter (index ``ipsi[i] + 20``) must also appear
   in ``icu``, with a matching ``uzr`` entry at zero. Default: none.
   See Auto-07p's own manual's "HomCont-Constants" chapter section
   "PSI" for the complete list of test functions and what each one
   detects.

Restrictions
----------------

- Orientation computation (``itwist=1``) is not implemented for
  heteroclinic orbits (``iequib < 0``), saddle-node homoclinics
  (``iequib=2``), reversible systems (``irev`` non-empty), the
  homotopy starting strategy (``istart=3``), or when the equilibrium's
  own linearization has complex eigenvalues.
- The homotopy starting strategy (``istart=3``) is not fully
  implemented for heteroclinic connections, saddle-node homoclinic
  orbits, or reversible systems.
- Certain test functions only make sense for certain configurations
  (for example, some only apply when ``itwist=1``, others only for
  ``iequib=2``) - see Auto-07p's own manual for the complete
  applicability table.

Reserved parameter slots
-----------------------------

``all_parameters[0:9]`` (``PAR(1)`` through ``PAR(9)``) are free for
ordinary model parameters; the rest are used internally - see
:doc:`notes_on_using_bifpy`'s reserved-slots table for the complete
list (:data:`~bifpy.auto.HOMCONT_ORBIT_LENGTH_INDEX`,
:data:`~bifpy.auto.HOMCONT_EQUILIBRIUM_STATE_INDEX`, and the
homotopy-method/branch-switching slots from 12 upward).

Continue to :doc:`demos` for bifpy's complete example catalog,
including several full HomCont continuations (homoclinic branch
switching, Shil'nikov orbits, orbit- and inclination-flip
bifurcations, and reversible systems).
