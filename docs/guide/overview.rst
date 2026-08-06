Overview of Capabilities
==========================

This chapter surveys the complete range of problems bifpy (via
Auto-07p) can continue, and gives every problem type its bifpy name
(the ``settings["ips"]`` value from :doc:`../tutorial/first_run`
- see :mod:`bifpy.auto`'s ``IPS_*`` constants). It adapts Auto-07p's
own manual's "Overview of Capabilities" chapter [DoedelOldeman2021]_ -
the direct successor to the original AUTO paper, [Doedel1981]_; the
underlying algorithms are described fully in
[Keller1977]_, [DoedelKellerKernevez1991a]_, and
[DoedelKellerKernevez1991b]_.

Algebraic systems
--------------------

:data:`~bifpy.auto.IPS_ALGEBRAIC_SYSTEM` (``ips=0``) continues
solutions of

.. math::

   f(u, p) = 0, \qquad f(\cdot, \cdot), u \in \mathbb{R}^n,

with no associated dynamics. bifpy can:

- Compute solution families (:doc:`../tutorial/introduction`).
- Locate folds (limit points), continue their locus in two
  parameters, and detect cusp, zero-Hopf, and Bogdanov-Takens points
  along it (:doc:`../tutorial/two_parameter_continuation`).
- Locate branch points, continue their locus in two or three
  parameters, and automatically switch onto the bifurcating family
  (:doc:`../tutorial/branch_switching`).
- Locate Hopf bifurcation points, continue their locus in two
  parameters, and detect zero-Hopf, Bogdanov-Takens, and generalized
  Hopf (Bautin) points along it.
- Find extrema of an objective function along a solution family and
  continue such extrema in more parameters
  (:data:`~bifpy.auto.IPS_OPTIMIZATION`, ``ips=5``).

:data:`~bifpy.auto.IPS_EQUILIBRIUM` (``ips=1``) continues the same
kind of algebraic system, but interpreted as the equilibria
(:math:`\dot u = f(u, p) = 0`) of an ODE - the distinction only
matters for which further problem types a restart can branch-switch
into (a periodic orbit only bifurcates from an equilibrium's own Hopf
point, never from a plain algebraic system's), and for whether
stability/eigenvalue information is reported at all (an algebraic
system has no associated dynamics to be stable or unstable in).
:data:`~bifpy.auto.IPS_MAP` (``ips=-1``) continues fixed points
:math:`u = f(u, p)` of an iterated map instead, with its own
multiplier-based stability and its own map-specific bifurcations
(period-doubling and torus, in the discrete-time sense - see
:doc:`../tutorial/special_points`).

Ordinary differential equations
------------------------------------

For an ODE :math:`\dot u = f(u, p)`, beyond everything above for its
equilibria, bifpy can:

- Compute families of periodic solutions and their Floquet
  multipliers (:data:`~bifpy.auto.IPS_PERIODIC_ORBIT`, ``ips=2`` -
  :doc:`../tutorial/periodic_orbits`), with starting data generated
  automatically at a Hopf bifurcation.
- Locate folds, branch points, period-doubling bifurcations, and
  torus bifurcations along a family of periodic orbits, and switch
  branches at branch points and period-doublings.
- Continue folds, period-doublings, and torus bifurcations in two
  parameters, detecting 1:1, 1:2, 1:3, and 1:4 resonances.
- Continue orbits of fixed period - the simplest way to approximate a
  homoclinic orbit, if the period is large enough.
- Do all of the above for *rotations* - solution components that are
  periodic modulo a phase gain of a multiple of :math:`2\pi` (a
  pendulum's own angle, for instance).
- Follow curves of homoclinic and heteroclinic orbits, and detect and
  continue their codimension-two bifurcations, using HomCont
  (:data:`~bifpy.auto.IPS_HOMCONT`, ``ips=9`` - :doc:`homcont`),
  based on [ChampneysKuznetsov1994]_.
- Locate extrema of an integral objective functional along a family
  of periodic orbits and continue such extrema in more parameters
  (:data:`~bifpy.auto.IPS_OPTIMIZATION_OF_PERIODIC_SOLUTIONS`, ``ips=15``).
- Compute curves of solutions to :math:`\dot u = f(u, p)` on
  :math:`[0, 1]`, subject to general nonlinear boundary and integral
  conditions - not necessarily separated (a condition may involve
  both :math:`u(0)` and :math:`u(1)` at once), and not necessarily
  matching :math:`n` in number, given a matching number of extra free
  parameters (:data:`~bifpy.auto.IPS_GENERAL_BVP`, ``ips=4``, and its
  Floquet-multiplier-reporting variant
  :data:`~bifpy.auto.IPS_GENERAL_BVP_WITH_FLOQUET_MULTIPLIERS`,
  ``ips=7`` - :doc:`../tutorial/general_bvps_and_connecting_orbits`).
- Determine folds and branch points along such a boundary value
  family, and switch branches at a branch point.

Parabolic PDEs
------------------

For the reaction-diffusion equation :math:`u_t = D u_{xx} + f(u, p)`
(:math:`D` a diagonal matrix of diffusion constants), bifpy can:

- Trace families of spatially homogeneous solutions
  (:data:`~bifpy.auto.IPS_PARABOLIC_WAVES`, ``ips=11``) - a
  bifurcation analysis of the associated algebraic system, using a
  related ODE that also detects bifurcations to travelling-wave
  solutions of a given wave speed, as Hopf bifurcations of that
  related system.
- Trace families of periodic travelling waves emanating from such a
  Hopf bifurcation, at fixed wave speed
  (:data:`~bifpy.auto.IPS_PARABOLIC_WAVE_TRAIN`, ``ips=12``); as the
  wave length grows, the wave tends to a solitary-wave solution.
- Trace families of fixed-wave-length waves in two parameters
  (potentially including the wave speed itself), giving approximate
  solitary waves when the wave length is large.
- Perform time-evolution calculations given periodic initial data
  (:data:`~bifpy.auto.IPS_PARABOLIC_TIME_EVOLUTION_PERIODIC`,
  ``ips=14``) or user-specified boundary conditions
  (:data:`~bifpy.auto.IPS_PARABOLIC_TIME_EVOLUTION`, ``ips=16``) -
  adaptive in space and time, though only first-order accurate
  (implicit Euler) in time; included as a convenience, not for
  high-accuracy integration.
- Compute curves of stationary solutions subject to user-specified
  boundary conditions
  (:data:`~bifpy.auto.IPS_PARABOLIC_STATIONARY_STATE`, ``ips=17``),
  starting from an analytic guess, a previous stationary computation,
  or a time-evolution result.

Discretization
------------------

Every boundary-value-shaped problem type above (periodic orbits,
general BVPs, HomCont, the mesh-based parabolic sub-modes) is
discretized by **orthogonal collocation** using piecewise polynomials
with 2-7 collocation points per mesh interval, with the mesh
automatically adapted to equidistribute the local discretization
error - see :doc:`../tutorial/periodic_orbits` for the tutorial-level
explanation, and ``ntst``/``ncol``/``iad`` in :doc:`auto_constants`
for the settings that control it. Auto-07p's own particular choice of
local polynomial basis and linear-algebra strategy for the resulting
collocation systems was designed specifically for numerical
bifurcation analysis, not adapted from a general-purpose BVP solver.

What bifpy does not (yet) expose
--------------------------------------

bifpy's own ``settings["ips"]`` accepts every value above; a handful
of narrower Auto-07p capabilities from the same manual chapters this
guide adapts have no bifpy-side keyword argument yet (for example,
Auto-07p's own Unix/CLUI-level ``@r``/``@p`` shell commands and its
Tcl/Tk GUI have no bifpy equivalent at all, by design - bifpy's own
entry points are :func:`~bifpy.auto.run`/:func:`~bifpy.auto.restart`
directly, not a wrapped command shell). Any such gap that is a genuine
Auto-07p feature bifpy still lacks is a gap to close, not a permanent
limitation - see ``AGENTS.md`` at the repository root for bifpy's own
standing feature-parity goal.
