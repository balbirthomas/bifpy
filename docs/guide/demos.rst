Demo Catalog
==============

``examples/auto/`` holds a working, richly-documented bifpy script for
**every demo Auto-07p itself ships** - the canonical, complete
correspondence table (Python file, matching Auto-07p demo name,
typical run time, and a paragraph on what each one covers and how
closely it matches the real demo's own output) lives in
``examples/auto/README.md``, not duplicated here. This chapter is a
topic map into that table, plus what every demo has in common.

.. tip::

   Each example's own module docstring is written to the same
   standard as this manual - richer, in fact, than Auto-07p's own
   manual chapter for the same demo in several cases (see
   ``examples/auto/README.md``'s own "Notes" section). Reading (and
   running) the demo closest to your own problem is often the fastest
   way to get started - copy it and adapt the model.

What every demo has in common
------------------------------------

- Same model, parameter names/order, and AUTO-constant values as the
  real Auto-07p demo, so its output can be checked directly against
  Auto-07p's own (and, where a demo ships a ``plaut04.rc``, against
  PLAUT04's own default view too - see :doc:`visualization`).
- A module docstring explaining the model's own mathematics, not just
  the bifpy mechanics of running it.
- Runnable directly: ``python examples/auto/<file>.py``.
- Most end by plotting with :mod:`bifpy.diagrams` or
  :mod:`bifpy.views`, matching whichever real Auto-07p visualization
  tool the demo's own workflow used.

Finding a demo by topic
-----------------------------

Every problem type from :doc:`overview` has at least one demo; a few
representative starting points per topic (see
``examples/auto/README.md`` for the complete list under each):

- **Algebraic systems and their bifurcations**: fold and cusp loci
  (``cusp_fold_locus_continuation.py``, the running example of
  :doc:`../tutorial/two_parameter_continuation`), branch points
  (``branch_point_locus_continuation.py``, of
  :doc:`../tutorial/branch_switching`).
- **Equilibria and Hopf bifurcations**: chemical reactor and
  population models with Hopf bifurcations branch-switched onto
  periodic-orbit families (``a_to_b_reaction_hopf_continuation.py``,
  ``chemical_reaction_chain_hopf_continuation.py``).
- **Periodic orbits**: period-doubling and torus bifurcations,
  two-parameter loci, rotations (a pendulum-like phase variable) -
  see :doc:`../tutorial/periodic_orbits`.
- **General boundary value problems**: Bratu's equation
  (``bratu_equation_fold_continuation.py``, the running example of
  :doc:`../tutorial/general_bvps_and_connecting_orbits`) and several
  others with integral constraints.
- **Parabolic PDEs**: travelling waves, solitary waves, and
  reaction-diffusion time evolution.
- **HomCont**: homoclinic and heteroclinic orbits, Shil'nikov orbits,
  orbit- and inclination-flip bifurcations, reversible systems, and
  homoclinic branch switching - see :doc:`homcont`.
- **Optimization**: extremizing an objective functional along a
  solution family, both for algebraic systems and periodic orbits.
- **3D, PyVista-based views**: the densest, most genuinely
  three-dimensional demos (many-orbit manifolds, dense solution
  families) use :mod:`bifpy.views` rather than :mod:`bifpy.diagrams` -
  see :doc:`visualization`.

Two demos - a plain phase-plane sketch and a "Skiba" bang-bang
optimal-control-style example - have no official Auto-07p PLAUT04
view to compare against; their own module docstrings say so
explicitly, and show bifpy's own reasonable choice of view instead.

If something you need is not covered
-------------------------------------------

If, while adapting a demo, you find an Auto-07p capability with no
bifpy equivalent, that is a gap in bifpy to close, not a permanent
limitation - see ``AGENTS.md`` at the repository root for the
project's own standing feature-parity goal and how a contributor
tracks and works through gaps like this one.

This concludes the User Guide. See :doc:`../api/index` for the
complete API reference, or :doc:`../reference/index` to start
contributing to bifpy itself.
