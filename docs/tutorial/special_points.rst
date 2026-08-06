Special Points and Bifurcations
==================================

The fold in :doc:`introduction` is only the simplest member of a whole
family of "special points" Auto-07p can detect while continuing a
branch. This chapter explains, mathematically, what a few of the most
important ones mean, how Auto-07p finds them without being told where
to look, and how bifpy exposes them in a
:class:`~bifpy.results.SolutionPoint`. Strogatz [Strogatz2015]_ and
Kuznetsov [Kuznetsov2004]_ are two widely used textbook treatments of
this material, at an introductory and a graduate level respectively,
for going further than this tutorial does.

Test functions: detecting a bifurcation without knowing where it is
------------------------------------------------------------------------

At every accepted step, alongside the state and parameter values
themselves, Auto-07p evaluates one or more scalar **test functions** -
quantities constructed so that a bifurcation of a particular kind
occurs exactly where the corresponding test function is zero. A
bifurcation is detected not by search, but simply by watching for a
*sign change* in a test function between one accepted step and the
next: if :math:`\psi(s_k)` and :math:`\psi(s_{k+1})` have opposite
signs, a root of :math:`\psi` lies somewhere in between, and Auto-07p
locates it precisely by a further Newton iteration (bounded by the
``itmx`` setting from :doc:`following_a_branch`), bisecting arclength
rather than the state directly.

This is why continuation can find a fold "by accident," with no prior
knowledge of where it is: the test function for a fold is simply
:math:`\det\bigl(\partial f/\partial u\bigr)` (or, for efficiency, a
closely related quantity Auto-07p already has on hand from the
corrector's own Jacobian factorization) - it is evaluated at *every*
step regardless, and a sign change is unmistakable once it happens.

Stability and eigenvalues
----------------------------

Many of the bifurcations below are best understood in terms of
**stability**. For a system of ODEs

.. math::

   \dot u = f(u, p),

an equilibrium :math:`u^*` (a solution of :math:`f(u^*, p) = 0` that
does not move) is **stable** if small perturbations to it decay over
time, and **unstable** if they grow. Whether a perturbation grows or
decays is governed, to first order, by the eigenvalues of the
Jacobian :math:`\partial f/\partial u` evaluated at :math:`u^*`: the
equilibrium is stable exactly when every eigenvalue has negative real
part (Lyapunov's theorem). A bifurcation, in this language, is
precisely a point where an eigenvalue crosses the imaginary axis
(:math:`\mathrm{Re}(\lambda) = 0`) as the parameter varies - which is
exactly why the bifurcations below correspond to the ways an
eigenvalue can cross that axis. bifpy reports these eigenvalues
directly on every point of an equilibrium family, as
:attr:`SolutionPoint.eigenvalues <bifpy.results.SolutionPoint.eigenvalues>`
(populated whenever ``settings["iid"]`` is at least 1, its default -
see :doc:`../guide/results_and_output`).

Folds (limit points, saddle-node bifurcations)
--------------------------------------------------

Already introduced in :doc:`introduction`: a point where a *real*
eigenvalue of :math:`\partial f/\partial u` crosses zero, so the
solution curve turns back on itself in the :math:`(p, u)` plane. In
:attr:`SolutionPoint.point_type <bifpy.results.SolutionPoint.point_type>`
this is :attr:`~bifpy.results.PointType.FOLD`. Controlled by the
``ilp`` AUTO-constant (:doc:`first_run`); off entirely when
``ilp=0``.

Branch points (transcritical and pitchfork bifurcations)
--------------------------------------------------------------

A point where *two different* solution families cross - not the same
family turning back on itself (a fold), but genuinely two distinct
curves of solutions passing through the same point. In a system with
a relevant symmetry, this often takes the specific form of a
**pitchfork bifurcation**, where a single symmetric family splits into
two asymmetric ones as a parameter crosses a critical value (a
textbook example: a straight column under increasing compressive
load, buckling to the left or to the right); without such a symmetry
it is usually a **transcritical bifurcation**, where two families
simply cross, each continuing on the far side largely unaffected in
kind. bifpy reports both as
:attr:`~bifpy.results.PointType.BRANCH_POINT` (Auto-07p itself does
not distinguish them numerically; which case applies is a property of
the model, not something a generic test function can determine).
Auto-07p can automatically switch onto the *other* branch through a
point like this - the subject of :doc:`branch_switching`.

Hopf bifurcations
----------------------

A point where a *complex-conjugate pair* of eigenvalues crosses the
imaginary axis: :math:`\lambda_{1,2} = \pm i\omega` with
:math:`\omega \ne 0`, rather than a single real eigenvalue crossing
zero. Where a fold marks a steady state simply appearing or
disappearing, a Hopf bifurcation marks a steady state's stability
changing while a *family of small-amplitude periodic oscillations*
branches off from it, with a period close to :math:`2\pi/\omega` -
the birth of oscillation from an equilibrium. Reported as
:attr:`~bifpy.results.PointType.HOPF_BIFURCATION`; controlled by
``isp`` (bifurcation detection for ODEs, :doc:`first_run`).
:doc:`periodic_orbits` continues the family of periodic orbits that
branches off from a Hopf point in detail.

Period-doubling and torus bifurcations
-------------------------------------------

Two more bifurcations, specific to families of *periodic* orbits
rather than equilibria, are detected from the **Floquet
multipliers** - the eigenvalues of the linearized Poincaré return map
of the orbit (see :doc:`periodic_orbits` for the full definition). A
periodic orbit is stable when every Floquet multiplier lies strictly
inside the unit circle in the complex plane (the discrete-time analog
of "every eigenvalue has negative real part"). The two ways a
multiplier can cross the *unit circle* give two more bifurcations:

- :attr:`~bifpy.results.PointType.PERIOD_DOUBLING` (also called a
  *flip* bifurcation): a real multiplier crosses through
  :math:`-1`, and a new family of periodic orbits branches off with
  roughly twice the period of the original.
- :attr:`~bifpy.results.PointType.TORUS` (also called a
  *Neimark-Sacker* bifurcation): a complex-conjugate pair of
  multipliers crosses the unit circle away from :math:`\pm 1`, and
  the orbit loses stability to quasi-periodic motion winding around a
  torus.

Codimension-two points
-------------------------

All of the bifurcations above are **codimension-one**: generically,
each occurs at isolated points along a curve traced in a *single*
parameter. Continuing such a point itself as a second parameter also
varies traces out a *curve* of bifurcations in the
:math:`(p_1, p_2)` plane (the subject of
:doc:`two_parameter_continuation`) - and *that* curve can itself pass
through further, more degenerate points, called **codimension-two**
points, where two codimension-one conditions hold simultaneously.
bifpy's :class:`~bifpy.results.PointType` names several of these
directly: :attr:`~bifpy.results.PointType.CUSP` (two fold curves
meeting tangentially), :attr:`~bifpy.results.PointType.BOGDANOV_TAKENS`
(a fold and a Hopf bifurcation coinciding),
:attr:`~bifpy.results.PointType.GENERALIZED_HOPF` (also called a
*Bautin* bifurcation, where a curve of Hopf bifurcations changes from
sub- to super-critical), :attr:`~bifpy.results.PointType.ZERO_HOPF`
(also called *fold-Hopf*), and, for discrete-time maps, several
further resonance and mixed-type points. Each is detected from its own
pair of simultaneously-vanishing test functions, exactly as a
codimension-one point is detected from one.

User-defined and terminal points
-------------------------------------

Not every labeled point is a bifurcation. Two AUTO-constants let
*you* mark points of interest that have nothing to do with the
system's own qualitative structure:

``uzr`` ("user zero")
   A dict of ``{parameter_index: value_or_values}``. Continuation
   pauses and records a labeled point every time the named parameter
   passes through the given value, without stopping the run - useful
   for sampling the branch at chosen parameter values. Reported as
   :attr:`~bifpy.results.PointType.USER_SPECIFIED_VALUE`.

``uzstop``
   The same shape as ``uzr``, but *always* stops the run once
   reached - already used in :doc:`introduction` and :doc:`first_run`
   to keep the S-curve example within a chosen range of :math:`p`.

A run can also end for reasons that have nothing to do with any of
the above: reaching ``nmx`` steps, leaving the ``rl0``/``rl1``/``a0``/
``a1`` bounds (:attr:`~bifpy.results.PointType.END_POINT`), or the
corrector simply failing to converge
(:attr:`~bifpy.results.PointType.ABNORMAL_TERMINATION` - worth
inspecting closely; see :doc:`../guide/notes_on_using_bifpy`).

Every point type above, and several more not covered in this
tutorial-level introduction, is documented completely in
:class:`bifpy.results.PointType`'s own class docstring, and in
Auto-07p's own manual's "Output Files" chapter ("Solution Types" and
"Codimension-two Solution Types" tables) - see
:doc:`../guide/results_and_output` for the full reference.

Continue to :doc:`branch_switching` to see what happens *after*
finding a branch point or a fold: switching onto the new family, or
tracing the bifurcation itself as a curve.
