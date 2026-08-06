Next Steps
===========

This tutorial has covered, from first principles, most of the
conceptual ground bifpy needs: what continuation computes and why
(:doc:`introduction`, :doc:`first_run`, :doc:`following_a_branch`),
the bifurcations it can detect and how to work with them
(:doc:`special_points`, :doc:`branch_switching`,
:doc:`two_parameter_continuation`), periodic orbits
(:doc:`periodic_orbits`), general boundary value and connecting-orbit
problems (:doc:`general_bvps_and_connecting_orbits`), and how to plot
the results (:doc:`visualization`). From here, three resources cover
everything this tutorial left out:

:doc:`../guide/index`
   The **User Guide** is a complete, systematic reference to bifpy -
   adapted chapter for chapter from Auto-07p's own manual - rather
   than a graded introduction. Reach for it once you know roughly
   *what* you want to do and need the precise details: every
   AUTO-constant (:doc:`../guide/auto_constants`), every field of
   every result object (:doc:`../guide/results_and_output`), the
   complete rules for defining a model
   (:doc:`../guide/defining_a_model`) and running a continuation
   (:doc:`../guide/running_continuations`), HomCont in full
   (:doc:`../guide/homcont`), practical guidance on efficiency and
   correctness (:doc:`../guide/notes_on_using_bifpy`), and a
   native-execution fast path for performance-critical runs
   (:doc:`../guide/native_execution`).

:doc:`../guide/demos`
   A catalog of every example under ``examples/auto/`` - one
   richly-documented Python script per Auto-07p demo, each verified
   against real Auto-07p's own output. Several were already referenced
   directly in this tutorial (the cusp locus, Bratu's equation); the
   full catalog covers everything from algebraic systems and periodic
   orbits to parabolic PDEs, optimization, and every HomCont
   configuration. Reading (and running) a demo close to your own
   problem is often the fastest way to get started on it.

:doc:`../api/index` and :doc:`../reference/index`
   The **API Reference** documents every public (and private) name in
   :mod:`bifpy.auto`, :mod:`bifpy.results`, :mod:`bifpy.diagrams`, and
   :mod:`bifpy.views` directly from their own docstrings - reach for
   it as a precise lookup, the same way you would reach for any
   Python library's own API documentation. The **Developer Reference**
   is instead for contributing to bifpy itself: its package layout,
   its subprocess/worker architecture, and its testing conventions.

If something you need turns out to be missing from bifpy entirely - an
Auto-07p capability with no bifpy equivalent yet - that is a gap to
close, not a permanent limitation: full feature parity with Auto-07p
is one of bifpy's own explicit, standing design goals (see
``AGENTS.md`` at the repository root), and gaps found in practice are
closed as they turn up.
