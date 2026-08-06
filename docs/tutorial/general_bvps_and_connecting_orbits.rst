General Boundary Value Problems and Connecting Orbits
========================================================

:doc:`periodic_orbits` introduced boundary value problems (BVPs)
through one specific case: a periodic orbit, with the periodicity
condition :math:`u(0) = u(1)` supplied automatically. This chapter
covers Auto-07p's genuinely general boundary value problem type -
where *you* supply the boundary and integral conditions - and its
special case of a **connecting orbit**: a trajectory that runs between
two equilibria (or from one equilibrium back to itself) rather than
repeating.

General boundary value problems
------------------------------------

Auto-07p's most general ODE problem type continues solutions of

.. math::

   \dot u(t) = f\bigl(u(t), p\bigr), \qquad t \in [0, 1],

subject to :math:`n_{bc}` boundary conditions
:math:`b\bigl(u(0), u(1), p\bigr) = 0` and :math:`n_{int}` integral
conditions :math:`\int_0^1 q\bigl(u(t), p\bigr)\,dt = 0`. Unlike a
periodic orbit's own boundary condition, these need not be
"separated" (a condition on :math:`u(0)` alone, or :math:`u(1)`
alone) - they may involve *both* ends of the domain at once, and the
number of conditions need not even match :math:`n` (the state
dimension), provided a matching number of extra free parameters makes
up the difference. In bifpy this is
:data:`~bifpy.auto.IPS_GENERAL_BVP`, and the boundary/integral
conditions are supplied as two further callbacks, ``bcnd``/``icnd``,
alongside the model's own ``func`` (see :mod:`bifpy.auto._worker`'s
own docstring for their exact calling convention).

A classic example: Bratu's equation
------------------------------------------

Bratu's equation, :math:`u''(x) + \lambda e^{u(x)} = 0` for
:math:`x \in [0, 1]`, with :math:`u(0) = u(1) = 0`, is a textbook
nonlinear BVP (a simplified model of thermal ignition, among other
things). Written as a first-order system (:math:`v = u'`):

.. code-block:: python

   import math

   def bratu_equation(state, parameters):
       u, v = state[0], state[1]
       lam = parameters[0]
       return [v, -lam * math.exp(u)]

   def boundary_conditions(state_at_left, state_at_right, parameters):
       return [state_at_left[0], state_at_right[0]]

   def starting_point(state, parameters, normalized_time):
       parameters[0] = 0.0
       state[0] = 0.0
       state[1] = 0.0

``bcnd`` (``boundary_conditions`` above) receives the state at each
end of the domain separately and returns one residual per boundary
condition (``nbc=2`` here) - both are the simple, separated kind in
this example, but nothing stops a condition from mixing
``state_at_left`` and ``state_at_right`` together, which is exactly
what a connecting orbit needs, below.

Bratu's equation is famous for having, depending on :math:`\lambda`,
zero, one, or two solutions - two below a critical value
:math:`\lambda_c`, colliding in a fold exactly at :math:`\lambda_c`,
and none above it:

.. figure:: /_static/images/tutorial/bratu_fold.svg
   :alt: Left: Bratu's equation's own solution measure vs lambda, folding back at lambda_c. Right: the two solution profiles u(x) at the same lambda, "small" and "large".
   :width: 100%
   :align: center

   Left: continuing Bratu's equation from the trivial solution
   (:math:`u \equiv 0` at :math:`\lambda = 0`) finds the fold at
   :math:`\lambda_c \approx 3.5138`, matching the closed-form value
   exactly - bifpy is never told it. Right: the "small" and "large"
   solution profiles that coexist at the same :math:`\lambda`, on
   either side of the fold in the left panel.

The full, richly-commented version of this example -
``bratu_equation_fold_continuation.py`` - is cataloged in
:doc:`../guide/demos`.

Homoclinic and heteroclinic orbits
----------------------------------------

A **connecting orbit** is a trajectory :math:`u(t)` for
:math:`t \in (-\infty, \infty)` that approaches an equilibrium as
:math:`t \to -\infty` and (possibly a different) equilibrium as
:math:`t \to +\infty`, rather than repeating like a periodic orbit.
Two named cases:

- A **homoclinic orbit** leaves an equilibrium and returns to the
  *same* one - a loop in phase space that never quite closes, taking
  infinitely long to complete. The pendulum's own separatrix - the
  trajectory dividing "swings back and forth" from "goes over the
  top" - is the standard first example:

  .. figure:: /_static/images/tutorial/homoclinic_sketch.svg
     :alt: The pendulum's exact separatrix, leaving and returning to the same saddle equilibrium, both in time and in phase space.
     :width: 90%
     :align: center

     The pendulum's own homoclinic orbit, :math:`\theta(t) = 4\arctan(e^t) - \pi`
     - a closed-form solution shown here for illustration, not a
     bifpy-computed one. It leaves the saddle equilibrium at
     :math:`\theta = -\pi` as :math:`t \to -\infty` and returns to the
     *same* equilibrium (:math:`\theta = \pi`, identified with
     :math:`-\pi` since :math:`\theta` is an angle) as
     :math:`t \to +\infty`.

- A **heteroclinic orbit** instead connects two *different*
  equilibria.

Because an infinite time domain cannot be discretized directly,
Auto-07p truncates it to a large but finite interval and imposes
*projection boundary conditions* - that the trajectory's endpoints lie
on the equilibria's own stable/unstable manifolds, to high accuracy -
rather than pinning them to the equilibria exactly. This machinery is
**HomCont**, Auto-07p's dedicated toolkit for connecting orbits
(:data:`~bifpy.auto.IPS_HOMCONT`), with its own further AUTO-constants
(``nunstab``/``nstab``/``iequib``/``itwist``/``istart``, and the
``ifixed``/``ipsi``/``irev`` keyword arguments to
:func:`~bifpy.auto.run`/:func:`~bifpy.auto.restart`) governing how the
equilibria and their manifolds are specified. This tutorial does not
go further into HomCont's own details - see
:doc:`../guide/homcont` for the complete reference, adapted from
Auto-07p's own manual, and :doc:`../guide/demos` for several
fully-worked bifpy examples (homoclinic branch switching, Shil'nikov
orbits, orbit- and inclination-flip bifurcations, and more).

Continue to :doc:`visualization` to see bifpy's own plotting
packages, used informally throughout this tutorial already, covered
properly.
