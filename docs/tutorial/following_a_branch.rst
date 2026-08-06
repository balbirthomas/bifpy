Following a Branch: Pseudo-Arclength Continuation
====================================================

:doc:`introduction` showed that natural parameter continuation - fix
a solver, step :math:`p` forward, resolve for :math:`x` - cannot
follow the S-curve of :math:`x^3 - x - p = 0` past a fold: at a fold,
:math:`\partial f/\partial x = 0`, so Newton's method for "solve
:math:`f(x, p) = 0` for :math:`x`, given :math:`p`" has a singular
Jacobian and simply fails to converge. Yet Auto-07p traced straight
through both folds without incident. This chapter explains how.

Reparametrizing by arclength
-------------------------------

The fix is to stop treating :math:`p` as the given, independent
quantity and :math:`x` as the unknown to solve for. Instead, treat
*both* :math:`x` and :math:`p` as unknowns, functions of a new
independent variable: **arclength** :math:`s` along the curve itself,
measured in the combined :math:`(x, p)` space. Near the fold, the
curve's tangent is briefly vertical in the :math:`(p, x)` plane - but
it is never zero-length, so parametrizing by how *far along the
curve* you've traveled, rather than by :math:`p` directly, never
becomes singular, no matter how the curve bends.

More generally, for a system of :math:`n` equations in :math:`n`
state variables and one free parameter,

.. math::

   f(u, p) = 0, \qquad f(\cdot, \cdot), u \in \mathbb{R}^n, \quad p \in \mathbb{R},

a point on the solution curve is the pair :math:`(u, p) \in
\mathbb{R}^{n+1}`, and the curve itself is parametrized as
:math:`(u(s), p(s))`. This is the essential idea behind Auto-07p's own
continuation algorithm, due to Keller [Keller1977]_ (see
:doc:`../guide/overview` and the :doc:`../bibliography` for the full
citation and its companions).

Predictor-corrector: one continuation step
---------------------------------------------

Suppose the point :math:`(u_k, p_k)` at arclength :math:`s_k` is
already known (found exactly this way, one step at a time, starting
from the user-supplied initial guess). One continuation step finds the
next point, at arclength :math:`s_k + \Delta s`, in two stages:

.. figure:: /_static/images/tutorial/pseudo_arclength_step.svg
   :alt: A schematic tangent predictor step followed by a perpendicular Newton corrector step back onto the curve.
   :width: 75%
   :align: center

   One pseudo-arclength continuation step: a linear predictor along
   the tangent, then a Newton corrector confined to the hyperplane
   perpendicular to it.

1. **Predictor.** Take a step of length :math:`\Delta s` along the
   curve's own tangent direction
   :math:`(\dot{u}_k, \dot{p}_k)` at :math:`(u_k, p_k)` (computed from
   the *previous* step, or, for the very first step, estimated
   directly):

   .. math::

      (u^{(0)}, p^{(0)}) = (u_k, p_k) + \Delta s \, (\dot{u}_k, \dot{p}_k).

   This lands close to, but not exactly on, the true curve - the
   tangent line is only a first-order approximation to it.

2. **Corrector.** Refine :math:`(u^{(0)}, p^{(0)})` back onto the
   curve by Newton's method, but applied to an *extended*, augmented
   system: not :math:`f(u, p) = 0` alone (:math:`n` equations for
   :math:`n+1` unknowns - underdetermined, with a whole curve of
   solutions), but :math:`f(u, p) = 0` together with one more
   equation that pins down *which* point on that curve to converge to
   - specifically, that the correction stays in the hyperplane
   perpendicular to the tangent:

   .. math::

      \dot{u}_k^\mathsf{T}(u - u_k) + \dot{p}_k(p - p_k) - \Delta s = 0.

   Together these :math:`n+1` equations in :math:`n+1` unknowns
   :math:`(u, p)` have a well-posed (generically nonsingular)
   Jacobian, even exactly *at* a fold, where
   :math:`\partial f/\partial u` alone is singular - because the extra
   equation's own contribution to the Jacobian is exactly the tangent
   direction that :math:`\partial f/\partial u` is missing. This is
   the whole trick: augmenting the system, rather than changing which
   variable is "solved for," is what keeps Newton's method
   well-posed through a fold.

Auto-07p uses this same predictor-corrector scheme uniformly for
every problem type it supports - algebraic systems, ODEs, boundary
value problems - only the meaning of :math:`u` changes (a finite
vector for an algebraic system; an entire discretized trajectory, via
orthogonal collocation, for a boundary value problem - see
:doc:`periodic_orbits`).

The step-size settings
------------------------

Three of the AUTO-constants from :doc:`first_run` directly control
:math:`\Delta s`:

``ds``
   The step size used for the *first* continuation step, and its
   **sign** picks which direction along the curve continuation
   travels (see the note at the end of :doc:`first_run` for the
   concrete effect this had on the S-curve example).

``dsmin``, ``dsmax``
   The allowed range for :math:`\Delta s` after the first step, if
   adaptive step-size control (``iads``, below) is enabled. The right
   values are problem-dependent and usually found by a little
   experimentation:

   .. important::

      ``dsmax`` too large risks stepping over a bifurcation
      entirely, without ever detecting it - the test function that
      would have flagged it is only ever evaluated *at* the points
      continuation actually visits. ``dsmin`` too large forces a
      large step even where the corrector is struggling to converge,
      risking outright failure; too small wastes time on needless
      step-halving. See :doc:`../guide/notes_on_using_bifpy` for
      Auto-07p's own guidance on choosing both.

``iads``
   How often the step size itself is adaptively adjusted (based on how
   quickly the corrector converged on recent steps): every ``iads``
   steps, within the ``[dsmin, dsmax]`` range. ``iads=0`` disables
   adaptation entirely, fixing the step size at ``ds`` throughout.

The corrector's own Newton iteration is in turn controlled by:

``itnw``, ``nwtn``
   The maximum number of full Newton iterations allowed per step
   (``itnw``) before it is judged non-convergent - after the first
   ``nwtn`` of those iterations, Auto-07p switches from recomputing
   the full Jacobian at every iteration to reusing a fixed one (a
   quasi-Newton chord method), trading some robustness for
   substantially lower cost per step.

``epsl``, ``epsu``, ``epss``
   Convergence tolerances: ``epsl`` for the free parameter(s),
   ``epsu`` for the state, and ``epss`` for arclength itself. A step
   is accepted once successive Newton iterates change by less than
   these.

``itmx``
   A separate, larger iteration budget that only applies at special
   points (see :doc:`special_points`), where Auto-07p solves an
   additional equation to locate the bifurcation precisely.

Watching this play out
------------------------

Rerunning the S-curve example from :doc:`first_run` with a much
coarser ``dsmax`` shows the effect directly - fewer points are output
along each smooth stretch of the curve, but the fold itself is still
found exactly, because Auto-07p refines the step size specifically
*near* a detected sign change in its test function, regardless of
``dsmax``:

.. code-block:: python

   >>> coarse = auto.run(equation, starting_point, dict(settings, dsmax=0.3), icu=[1])
   >>> len(coarse.branches[0].points)  # fewer points than the dsmax=0.05 run in first_run
   9

Push ``dsmax`` far enough past what the problem's own curvature can
tolerate, however, and the corrector step can fail to converge
outright, or - more subtly - converge to the *wrong* nearby solution,
silently skipping structure in between. This is precisely why
Auto-07p's own manual (and :doc:`../guide/notes_on_using_bifpy`)
recommends starting any new model with conservative step sizes and
loosening them only once the overall shape of the solution family is
already understood.

Continue to :doc:`special_points` for what happens when continuation
crosses a bifurcation, and how Auto-07p detects one automatically.
