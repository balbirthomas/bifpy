Notes on Using bifpy
=======================

Practical guidance, adapted from Auto-07p's own manual's "Notes on
Using AUTO" chapter [DoedelOldeman2021]_, on getting a continuation to
behave well and interpreting its output correctly.

Reserved parameter slots
-----------------------------

Auto-07p reserves specific ``PAR``/parameter indices internally for
several problem types, so a model's own parameters should generally
avoid them. bifpy names each one as a ``*_INDEX`` constant in
:mod:`bifpy.auto` rather than a bare number:

.. list-table::
   :header-rows: 1
   :widths: 30 15 55

   * - Problem type
     - Constant
     - Reserved for
   * - Equilibrium/periodic orbit/BVP-with-Floquet
     - :data:`~bifpy.auto.PERIOD_INDEX` (11)
     - The period, at a Hopf bifurcation or continuously for a
       periodic orbit; equilibria and BVPs-with-Floquet also reserve
       12 for the torus bifurcation angle.
   * - Map (:data:`~bifpy.auto.IPS_MAP`)
     - :data:`~bifpy.auto.MAP_ITERATION_COUNT_INDEX`
     - The iteration count.
   * - Time integration (:data:`~bifpy.auto.IPS_TIME_INTEGRATION`)
     - :data:`~bifpy.auto.TIME_INDEX` (14)
     - The integration time.
   * - Optimization (:data:`~bifpy.auto.IPS_OPTIMIZATION`)
     - :data:`~bifpy.auto.OBJECTIVE_FUNCTION_INDEX` (10)
     - The objective functional's own value.
   * - HomCont (:data:`~bifpy.auto.IPS_HOMCONT`)
     - :data:`~bifpy.auto.HOMCONT_ORBIT_LENGTH_INDEX` (11),
       :data:`~bifpy.auto.HOMCONT_EQUILIBRIUM_STATE_INDEX` (12+)
     - The truncated orbit's own time length, and the equilibria's own
       state components. Indices 21-36 may hold HomCont test-function
       values; homoclinic branch switching (:doc:`homcont`) uses 20
       and higher for time intervals and gap sizes.
   * - Parabolic waves (:data:`~bifpy.auto.IPS_PARABOLIC_WAVES` and
       related)
     - :data:`~bifpy.auto.WAVE_SPEED_INDEX` (10),
       :data:`~bifpy.auto.WAVE_DIFFUSION_COEFFICIENT_INDEX` (15+),
       :data:`~bifpy.auto.WAVE_TRAIN_WAVELENGTH_INDEX`/
       :data:`~bifpy.auto.PARABOLIC_DOMAIN_LENGTH_INDEX` (11),
       :data:`~bifpy.auto.PARABOLIC_PREVIOUS_TIME_INDEX` (12)
     - The wave speed, diffusion constants, wave length/domain length,
       and (for time evolution) the previous time step.

``settings["npar"]`` must be large enough to include whichever of
these a problem type needs, even if the model itself uses fewer
parameters - see :doc:`auto_constants`. Auto-07p's own default,
:data:`~bifpy.auto._capi.NPARX` (36), is large enough for every
problem type at once, so leaving ``npar`` at its default is always
safe if in doubt.

Efficiency
--------------

Auto-07p sometimes trades efficiency for generality - most visibly
when it builds an extended system internally, as for a locus
continuation (``isw=2``, :doc:`../tutorial/branch_switching`). The
main levers a caller has are:

- ``ntst``/``ncol``: for a slowly-varying solution, remarkably small
  values (``ntst=5``, ``ncol=2``) can suffice; generally,
  ``ncol=4`` with the *smallest* ``ntst`` that still converges is
  recommended.
- ``ds``/``dsmin``/``dsmax``: highly problem-dependent, found by
  experimentation (:doc:`../tutorial/following_a_branch`). ``dsmin``
  should not be too small (excessive step-refinement on
  non-convergence) or too large (instant non-convergence). ``dsmax``
  should be large enough to keep computation and output volume down,
  but small enough not to step over an undetected bifurcation.
- ``itnw``/``nwtn``/``thl``/``epsu``/``epsl``/``epss``: see
  :doc:`auto_constants` and :doc:`../tutorial/following_a_branch` for
  what each controls.
- It is recommended that *initial* exploration of a new model be done
  with ``ilp=0`` (no fold detection) and ``isp=1`` (branch-point
  detection only, no Hopf/period-doubling/torus detection) - both
  cheaper than full detection, useful once the overall shape of a
  family is already understood and only specific bifurcations are
  being sought.
- For a run whose own equations, not Auto-07p's own solver overhead,
  dominate total time, ``run``/``restart``'s own ``transpile=True``
  compiles them to a standalone Fortran executable instead of
  interpreting them - see :doc:`native_execution` for what it requires
  and when it is (and is not) worth reaching for.

Correctness of results
---------------------------

Auto-07p-computed ODE solutions are almost always structurally
correct - the mesh-adaptation strategy (``iad > 0``) guards to some
extent against spurious solutions. If a solution family's shape looks
unusual (possibly near an infinite-period orbit, i.e. an
almost-homoclinic periodic orbit), repeating the computation with a
larger ``ntst`` is the first thing to try.

Bifurcation detection caveats
-----------------------------------

- Detection of folds and bifurcation points is best left disabled
  initially for a "vertical" solution family, where Auto-07p might
  otherwise chase one fold after another.
- Degenerate bifurcations generally cannot be detected, and two
  bifurcations close together may be missed if the pseudo-arclength
  step is not small enough there.
- A Hopf bifurcation can go unnoticed if no clear crossing of the
  imaginary axis occurs - for example, when another eigenvalue pair
  sits close to the imaginary axis too, or when a real-to-complex
  switch followed by an axis crossing happens too fast relative to
  the step size (a Hopf bifurcation close to a fold is a typical
  case). Secondary periodic bifurcations can be missed for the same
  kind of reason.
- When in doubt, inspect Auto-07p's own diagnostic output directly -
  bifpy's ``keep_output=True`` (:doc:`running_continuations`)
  preserves it, as ``fort.9`` in
  :attr:`ContinuationResult.output_directory
  <bifpy.results.ContinuationResult.output_directory>`.

Floquet multipliers
------------------------

Auto-07p extracts an approximation to the linearized Poincaré map
from the Jacobian of the linearized collocation system that already
arises in Newton's method - essentially free, not a separate
computation. For a periodic solution, the exact linearized Poincaré
map always has a multiplier exactly :math:`1` (perturbing along the
orbit itself neither grows nor decays); this makes a good accuracy
check in its own right, and Auto-07p automatically stops trusting its
own secondary-bifurcation detection (with a warning in ``fort.9``) if
this multiplier's own accuracy degrades too far. It is worth
habitually checking, in particular, whether a point Auto-07p labeled
:attr:`~bifpy.results.PointType.BRANCH_POINT` or
:attr:`~bifpy.results.PointType.TORUS` has genuinely been classified
correctly.

Memory requirements
------------------------

Run-time memory scales roughly as

.. math::

   \mathtt{ntst} \times \bigl(\mathtt{ndim} \times (\mathtt{ncol} + 1) + \mathtt{nbc}\bigr)
   \times \bigl(\mathtt{ndim} \times \mathtt{ncol} + \mathtt{nint} + 1\bigr).

Continue to :doc:`homcont` for HomCont's own further set of practical
considerations (its constants' own restrictions, starting strategies,
and known limitations), or to :doc:`demos` for a complete catalog of
worked examples.
