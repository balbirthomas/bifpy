Introduction
============

What problem does bifpy solve?
-------------------------------

Many models in science and engineering - a chemical reactor, a
population of predators and prey, an electrical circuit, a bridge
under load - can be written as a system of equations that depends on
one or more **parameters**: quantities that are fixed for any one
experiment but that we, the modeler, are free to choose. A natural
question to ask of such a model is not just "what is the solution?"
but "how does the solution *change* as I turn this parameter's own
dial?"

bifpy answers that question numerically. It is a Python interface to
`Auto-07p <https://github.com/auto-07p/auto-07p>`_, a Fortran package
that has been the workhorse of numerical bifurcation analysis for
decades. Auto-07p's core technique is called **numerical
continuation**: instead of solving a model once, for one fixed set of
parameters, it traces out an entire curve (or surface) of solutions as
a parameter varies, and along the way it automatically detects the
special points where the *qualitative* nature of the solution changes
- where a stable state becomes unstable, where two solutions collide
and disappear, where oscillations are born. Those qualitative changes
are called **bifurcations**, and the branch of mathematics that
studies them is **bifurcation theory**.

This tutorial teaches both the numerical ideas (what continuation
actually computes, and why) and the bifpy code that drives them,
side by side. No prior exposure to bifurcation theory or to Auto-07p
is assumed - only the calculus, linear algebra, and ordinary
differential equations (ODE) background of a typical science or
engineering degree.

A motivating example
---------------------

Consider the single equation

.. math::

   f(x, p) \;=\; x^3 - x - p \;=\; 0,

where :math:`x` is a state variable and :math:`p` is a parameter we
are free to choose. For any fixed value of :math:`p`, this is a cubic
equation in :math:`x`, so it has either one or three real roots. As
:math:`p` varies continuously, so - generally - do the roots: they
trace out a curve in the :math:`(p, x)` plane. That curve is exactly
what continuation computes, and Auto-07p produced the one below with
no more information than the equation itself and one starting guess
:math:`(x, p) = (0, 0)`:

.. figure:: /_static/images/tutorial/introduction_fold_curve.svg
   :alt: The S-shaped solution curve of x^3 - x - p = 0, with two folds marked.
   :width: 80%
   :align: center

   The solution family of :math:`x^3 - x - p = 0`. For
   :math:`-0.385 < p < 0.385` there are three real roots; outside that
   range there is only one. The two marked points, where the curve
   folds back on itself, are the bifurcations bifpy detected
   automatically while tracing the curve.

Two features of this picture are worth dwelling on, because they
reappear, in more elaborate forms, throughout the rest of this manual.

**The curve is not a graph of a function.** For a fixed :math:`p`
between roughly :math:`-0.385` and :math:`0.385`, there are *three*
values of :math:`x` that satisfy the equation, not one - the curve
loops back on itself. No single-valued function :math:`x(p)` can
describe this whole picture; not even a numerical solver that simply
"solves for :math:`x` given :math:`p`" (say, by Newton's method,
holding :math:`p` fixed at each step) can follow this curve past
either fold, because near a fold, :math:`\partial f/\partial x`
vanishes and the Newton iteration for :math:`x` alone becomes
singular. This is precisely the obstacle numerical continuation is
built to get around - see :doc:`following_a_branch` for exactly how.

**Two points on the curve are qualitatively different from the
rest.** At the two marked points, the curve's own tangent line is
vertical: an infinitesimal change in :math:`x` produces no change in
:math:`p` to first order. These points are called **folds** (or
**limit points**, or, in the language of singularity theory,
**saddle-node bifurcations**) - the simplest bifurcation, and the
first one this tutorial studies in detail in
:doc:`special_points`. Auto-07p located both of them automatically,
without being told in advance where to look, simply by monitoring a
quantity (a **test function**) that changes sign exactly at a fold.

Why not just solve the equation directly?
-------------------------------------------

For :math:`x^3 - x - p = 0`, the roots can of course be written down
in closed form (Cardano's formula), and the fold locations found by
solving :math:`\partial f/\partial x = 3x^2 - 1 = 0` by hand. Realistic
models are rarely so cooperative. A model might be:

- A system of dozens or hundreds of coupled nonlinear equations (a
  discretized chemical reaction network, a power grid), with no
  closed-form solution at all.
- A boundary value problem for a system of ODEs, where a "point" on
  the solution curve is not a single vector but an entire function -
  a full trajectory over the ODE's own time domain (see
  :doc:`periodic_orbits` and
  :doc:`general_bvps_and_connecting_orbits`).
- Sensitive enough that hand-tuning a solver's own starting guess at
  every parameter value, one at a time, is impractical - continuation
  instead reuses each converged solution as the starting guess for
  the *next* one, a step away, which is both far more robust and far
  faster than restarting from scratch.

bifpy's job is to make Auto-07p's own robust, general algorithms for
exactly this kind of problem available from ordinary Python code:
define the model as a Python function, give a starting guess, and get
back the branch of solutions with every bifurcation Auto-07p found
already labeled.

.. note::

   **A word on terminology.** Different corners of the literature use
   different names for the same handful of central objects; this
   manual tries to mention the common alternates the first time each
   one is introduced (as it just did for "fold"/"limit point"/
   "saddle-node bifurcation"), and consistently uses whichever name
   Auto-07p's own manual and source code use as the primary term
   throughout, so that this manual, bifpy's own docstrings, and
   Auto-07p's own diagnostic output all agree.

What's ahead
-------------

The rest of this tutorial builds up, one chapter at a time, from this
single example to the full range of problems bifpy can handle:

- :doc:`first_run` writes the code above from scratch, explaining
  every piece of it.
- :doc:`following_a_branch` explains *how* continuation actually
  works (pseudo-arclength continuation) and what the numeric
  step-size settings mean.
- :doc:`special_points` covers the different kinds of bifurcation
  Auto-07p can detect along a branch, starting with the fold seen
  above.
- :doc:`branch_switching` shows how to move from one branch to
  another at a bifurcation, and how to continue a bifurcation's own
  *locus* as a curve in two parameters.
- :doc:`periodic_orbits` extends everything so far from algebraic
  equations to ODEs, and to their oscillating (periodic) solutions.
- :doc:`two_parameter_continuation` and
  :doc:`general_bvps_and_connecting_orbits` cover two-parameter
  continuation in more depth and Auto-07p's most general boundary
  value and connecting-orbit problems.
- :doc:`visualization` introduces bifpy's own plotting packages.
- :doc:`next_steps` points to the complete :doc:`../guide/index` and
  the :doc:`../guide/demos` catalog for everything this tutorial does
  not cover.

Continue to :doc:`first_run`.
