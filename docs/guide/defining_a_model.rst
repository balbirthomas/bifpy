Defining a Model
==================

Auto-07p's own manual devotes a chapter to the two files a model
needs: an equations file (Fortran or C source) and a constants file.
bifpy needs neither - a model is a handful of plain Python functions,
and ``settings`` is an ordinary dict (:doc:`auto_constants`) - but
every one of Auto-07p's own user-supplied routines still has a direct
bifpy equivalent, with the same name and role. This chapter documents
each one completely.

.. important::

   Every callback below is called from inside Auto-07p's own Fortran
   code, across the C boundary bifpy's compiled engine provides. An
   exception raised inside one of these callbacks is not always able
   to propagate back to Python the way an ordinary Python exception
   would - a bug in a callback can instead surface as a confusing
   Auto-07p-level failure, or a crash. See
   :mod:`bifpy.auto._worker`'s own module docstring for the exact
   failure modes and how to guard against them (in short: keep
   callbacks simple, and test them directly, outside of a
   :func:`~bifpy.auto.run` call, whenever something is not behaving
   as expected).

The equations of motion: ``func``
--------------------------------------

.. code-block:: python

   func(state, parameters) -> equations

Defines :math:`f(u, p)` - Auto-07p's ``FUNC``. ``state``/``parameters``
are numpy arrays (``parameters`` is always
:data:`~bifpy.auto._capi.NPARX` long, Auto-07p's own fixed parameter
array size, regardless of ``settings["npar"]``). Return one value per
state variable - a plain list is fine, as is anything convertible to
one. Required for every problem type.

The starting point: ``stpnt``
------------------------------------

.. code-block:: python

   stpnt(state, parameters, normalized_time)

Sets the starting solution in place - assign into ``state[:]``/
``parameters[:]`` rather than returning anything. Only called for a
cold start (:func:`~bifpy.auto.run`; a restart reads its own starting
point from ``restart_point`` instead - see
:doc:`running_continuations`). Its meaning depends on the problem
type:

- **Algebraic system or equilibrium**: called once. ``normalized_time``
  is always ``0.0`` (there is no time for a point).
- **Periodic orbit, general BVP, or HomCont** (any mesh-based problem
  type): called once *per mesh point*, with ``normalized_time``
  sweeping :math:`0 \to 1` across the domain - ``state`` should be set
  to a guess of the solution's own shape at that point, and, for a
  periodic orbit specifically, ``parameters[bifpy.auto.PERIOD_INDEX - 1]``
  should be set to a guess of the period (see
  :doc:`../tutorial/periodic_orbits`).
- **A parabolic-wave problem** (:data:`~bifpy.auto.IPS_PARABOLIC_WAVES`):
  ``state`` is *twice* ``func``'s own length - the first half is a
  guess of the model's own true state, the second half a guess of its
  derivative with respect to the travelling-wave coordinate (Auto-07p
  builds the associated travelling-wave ODE internally); ``func``
  itself still only ever sees, and only needs to return equations for,
  the true, undoubled state.

Optional whenever ``dat`` supplies the whole starting orbit's own
shape directly instead - see :func:`~bifpy.auto.run`'s own docstring
for that mechanism, and :doc:`running_continuations` for the general
case.

Boundary and integral conditions: ``bcnd``/``icnd``
----------------------------------------------------------

.. code-block:: python

   bcnd(state_at_left, state_at_right, parameters) -> boundary_residuals
   icnd(state, state_at_previous_step, tangent, tangent_at_previous_step, parameters) -> integrand_values

Only meaningful for :data:`~bifpy.auto.IPS_GENERAL_BVP`/
:data:`~bifpy.auto.IPS_GENERAL_BVP_WITH_FLOQUET_MULTIPLIERS`
(``bcnd``, whenever ``settings["nbc"] > 0``; ``icnd``, whenever
``settings["nint"] > 0``) - see
:doc:`../tutorial/general_bvps_and_connecting_orbits`. ``bcnd``
receives the state at both ends of the domain at once (so a condition
may mix them, unlike a periodic orbit's own automatic
:math:`u(0) = u(1)`) and returns one residual per boundary condition.
``icnd`` is called once per mesh point, like ``func``, and returns one
value per integral condition; Auto-07p integrates each across the
whole domain itself and drives the result to zero.

``icnd``'s three extra arguments beyond ``state``/``parameters`` -
``state_at_previous_step``, ``tangent``, and
``tangent_at_previous_step`` - exist specifically to let a model build
a genuine integral **phase condition** of its own, the same
construction Auto-07p's native :data:`~bifpy.auto.IPS_PERIODIC_ORBIT`
already builds internally for an autonomous periodic orbit (needed
because translation invariance in time otherwise makes the
linearization singular - see :doc:`../tutorial/periodic_orbits`):

.. math::

   \int_0^1 \bigl(u(t) - u_{\text{old}}(t)\bigr) \cdot \dot u_{\text{old}}(t)\;dt,

with ``state_at_previous_step``/``tangent_at_previous_step`` supplied
by Auto-07p itself (its own reference orbit and rate of change from
the previous continuation step, updated automatically) - a model
needs to compute nothing beyond forming this dot product and summing
it into whichever ``icnd`` return slot is meant to be the phase
condition.

The objective functional: ``fopt``
-----------------------------------------

.. code-block:: python

   fopt(state, parameters) -> objective_value

Only meaningful for :data:`~bifpy.auto.IPS_OPTIMIZATION`. Returns a
single number; Auto-07p continues this value itself, in
:data:`~bifpy.auto.OBJECTIVE_FUNCTION_INDEX`, and reports a fold in it
as an extremum. Note one asymmetry: for this problem type, ``stpnt``
is called with a ``state`` one entry *longer* than ``func``/``fopt``'s
own (an internal Lagrange-multiplier-style slot Auto-07p overwrites
itself immediately) - ``stpnt`` does not need to set that extra entry.

Solution measures: ``pvls``
--------------------------------

.. code-block:: python

   pvls(state, parameters, extras)

Optional; defaults to doing nothing. Called once per accepted step,
after everything else - the usual use is recording a derived quantity
into an otherwise-unused parameter slot, so ``uzr``/``uzstop``/``stop``
can then bound or report on it. ``extras`` (a
:class:`~bifpy.auto.PvlsExtras`) exposes Auto-07p's own real ``GETP``
function directly, giving access to whole-mesh norms, integrals,
maxima, and minima computed exactly the way Auto-07p's own weighted
quadrature computes them, not merely approximated - see
:meth:`PvlsExtras.getp <bifpy.auto.PvlsExtras.getp>`'s own docstring
for the most useful codes.

``state``'s own shape depends on the problem type: a single
length-``ndim`` array for an algebraic system or equilibrium (matching
``stpnt``'s own single-point shape), or the *entire* mesh - shape
``(ntst * ncol + 1, ndim)`` - for any mesh-based problem type.

Supplying analytic derivatives
------------------------------------

By default (``settings["jac"] = 0``), Auto-07p differentiates every
callback above by finite differences. Four further callbacks -
``jac``, ``bcnd_jac``, ``icnd_jac``, ``fopt_jac`` - let a model supply
analytic derivatives instead, each paired with the plain callback it
differentiates:

.. code-block:: python

   jac(state, parameters) -> (d_equations_d_state, d_equations_d_icu)
   bcnd_jac(state_at_left, state_at_right, parameters) -> (d_residuals_d_state_at_left, d_residuals_d_state_at_right, d_residuals_d_icu)
   icnd_jac(state, state_at_previous_step, tangent, tangent_at_previous_step, parameters) -> (d_integrand_d_state, d_integrand_d_icu)
   fopt_jac(state, parameters) -> (d_objective_d_state, d_objective_d_icu)

Each returns a **state-derivative** matrix (``ndim``-by-``ndim`` for
``jac``, and correspondingly shaped for the others) and an
**icu-derivative** matrix - deliberately only as wide as ``len(icu)``,
one column per parameter actually being continued in, *not* one
column per parameter the model has (Auto-07p itself never reads any
other column, even though its own internal buffer is sized for every
parameter up to ``settings["npar"]``).

.. important::

   ``settings["jac"] = 1`` requires supplying every derivative
   callback the problem type actually needs (``jac`` always;
   ``bcnd_jac``/``icnd_jac`` whenever ``settings["nbc"]``/
   ``settings["nint"]`` are positive; ``fopt_jac`` for
   :data:`~bifpy.auto.IPS_OPTIMIZATION`) - :func:`~bifpy.auto.run`/
   :func:`~bifpy.auto.restart` check this immediately and raise
   ``ValueError`` if one is missing, rather than letting uninitialized
   derivative data reach Auto-07p's own Newton corrector.
   ``settings["jac"] = -1`` relaxes this only for the *parameter*
   half: Auto-07p finite-differences ``d_equations_d_icu`` (and the
   other callbacks' equivalents) itself in that case, so those may be
   anything at all - but the state-derivative half is still needed
   whenever the problem type needs one at all. This is occasionally
   worth using even when analytic parameter derivatives would be easy
   to write, since Auto-07p's own manual recommends it specifically
   for sensitive problems and for computations where Auto-07p builds
   an extended system internally (a locus continuation,
   :doc:`../tutorial/branch_switching`).

.. tip::

   Writing (and keeping correct) one of these four by hand is not the
   only option: :doc:`native_execution`'s own ``transpile=True`` path
   can derive any of them for you automatically, exactly, from the
   plain callback it pairs with - see that chapter's
   :ref:`auto-jacobian` section.

Continue to :doc:`running_continuations` for how these callbacks are
actually driven by :func:`~bifpy.auto.run`/:func:`~bifpy.auto.restart`.
