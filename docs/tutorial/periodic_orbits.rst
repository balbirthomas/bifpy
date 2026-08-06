Periodic Orbits
================

Every example so far has continued **equilibria** - states that do not
change with time. This chapter extends continuation to
:math:`u(t)` that instead repeats forever: a **periodic orbit**,
:math:`u(t + T) = u(t)` for some period :math:`T > 0`. Periodic orbits
are how sustained oscillation - a heartbeat, an oscillating chemical
reaction, an AC circuit - is represented mathematically, and they
arise naturally at exactly the kind of bifurcation :doc:`special_points`
already introduced: a Hopf bifurcation.

From equilibrium to oscillation: the Hopf normal form
-----------------------------------------------------------

The simplest possible model of a Hopf bifurcation, in polar-coordinate
form, is :math:`\dot r = r(p - r^2)`, :math:`\dot\theta = 1` - a state
that spirals outward or inward depending on the sign of
:math:`p - r^2`, with constant angular speed. Written in Cartesian
coordinates :math:`(u_1, u_2) = (r\cos\theta, r\sin\theta)`, it becomes
an ordinary two-dimensional ODE, no different in kind from any other
bifpy model:

.. math::

   \dot u_1 = -u_2 + u_1\bigl(p - u_1^2 - u_2^2\bigr), \qquad
   \dot u_2 =  u_1 + u_2\bigl(p - u_1^2 - u_2^2\bigr).

The origin :math:`(u_1, u_2) = (0, 0)` is an equilibrium for every
:math:`p`. Linearizing about it gives Jacobian eigenvalues
:math:`\lambda = p \pm i`: purely imaginary exactly at :math:`p = 0`,
negative real part (stable) for :math:`p < 0`, positive real part
(unstable) for :math:`p > 0` - precisely the eigenvalue crossing that
defines a Hopf bifurcation (:doc:`special_points`). For :math:`p > 0`,
solving the radial equation directly shows every trajectory spirals
onto the circle :math:`r = \sqrt p` - an exact, closed-form periodic
orbit, with amplitude :math:`\sqrt p` and, since
:math:`\dot\theta \equiv 1`, period exactly :math:`2\pi` for *every*
:math:`p > 0`. Because the exact answer is known, this model makes an
unusually good first example of periodic-orbit continuation: bifpy's
own computed answer can be checked directly against it.

Why a periodic orbit needs a boundary value problem
--------------------------------------------------------

An equilibrium is a single point, found from :math:`n` algebraic
equations in :math:`n` unknowns. A periodic orbit is an entire
function :math:`u(t)` for :math:`t \in [0, T]`, satisfying the ODE at
every instant *and* the periodicity condition
:math:`u(0) = u(T)` - infinitely many unknowns, not a finite vector.
Auto-07p makes this finite the same way any numerical ODE boundary
value solver does: **orthogonal collocation**. Rescale time to
:math:`t \in [0, 1]` (so the unknown period :math:`T` becomes an
explicit unknown, appearing as a multiplicative factor in the
rescaled equation :math:`\dot u = T f(u, p)`), divide :math:`[0, 1]`
into ``ntst`` mesh intervals, and represent :math:`u` on each interval
by a degree-``ncol`` piecewise polynomial, matching the ODE exactly at
``ncol`` collocation points per interval. The result is once again a
*finite* system of algebraic equations - in the polynomial
coefficients, the period :math:`T`, and the free parameters together -
that fits the exact same pseudo-arclength continuation machinery from
:doc:`following_a_branch` without any change to the underlying
algorithm. This is why ``ntst``/``ncol``/``iad`` appeared, unused, in
every ``settings`` dict since :doc:`first_run`: they only matter once
the state being continued is a whole orbit, not a point.

One more equation is needed beyond the ODE and periodicity conditions
above: periodicity alone does not pin down *which* point of the orbit
corresponds to :math:`t = 0` (any time-shift of a periodic solution is
itself a periodic solution, with the same period) - without fixing
this, Newton's method for the collocation system would be singular in
exactly the same way as an unaugmented continuation step was in
:doc:`following_a_branch`. Auto-07p resolves it with an integral
**phase condition**, chosen so that the new orbit stays as close as
possible, in an integral sense, to the previous one; this happens
automatically and needs no attention from a bifpy user.

Branch-switching from the Hopf point
-----------------------------------------

Putting this together: first continue the equilibrium family to find
the Hopf bifurcation, exactly as in earlier chapters, then restart
onto the periodic-orbit family it gives birth to, using
:data:`~bifpy.auto.ISW_HOPF_TO_PERIODIC_ORBIT` (already previewed at
the end of :doc:`branch_switching`):

.. code-block:: python

   from bifpy import auto
   from bifpy.auto import restart

   def equation(state, parameters):
       u1, u2 = state[0], state[1]
       p = parameters[0]
       r2 = u1**2 + u2**2
       return [-u2 + u1 * (p - r2), u1 + u2 * (p - r2)]

   def starting_point(state, parameters, normalized_time):
       state[0] = 0.0
       state[1] = 0.0
       parameters[0] = -1.0   # start where the origin is still stable

   settings = dict(
       ips=auto.IPS_EQUILIBRIUM,
       ndim=2, npar=1,
       nmx=100, ntst=20, ncol=4, iad=3,
       ilp=1, isp=2, iads=1, itmx=9, itnw=5, nwtn=3, jac=0,
       ds=0.02, dsmin=0.001, dsmax=0.05,
       rl0=-2.0, rl1=2.0, a0=-1e300, a1=1e300,
       epsl=1e-7, epsu=1e-7, epss=1e-5,
   )
   equilibria = auto.run(equation, starting_point, settings, icu=[1])
   hopf = next(
       point for point in equilibria.branches[0].points
       if point.point_type == auto.PointType.HOPF_BIFURCATION
   )

   periodic_settings = dict(settings, ips=auto.IPS_PERIODIC_ORBIT)
   orbits = restart(
       equation, periodic_settings, icu=[1, auto.PERIOD_INDEX],
       restart_point=hopf, isw=auto.ISW_HOPF_TO_PERIODIC_ORBIT,
   )

Two details here are specific to periodic orbits, both already
introduced abstractly in :doc:`first_run` and :doc:`branch_switching`:

- ``icu`` must include :data:`~bifpy.auto.PERIOD_INDEX` (Auto-07p's
  reserved slot, ``PAR(11)``, for the orbit's own period) - leaving it
  out holds the period fixed at whatever the starting orbit's own was,
  rather than letting it vary, which is almost never what you want for
  a family born at a Hopf point (a family with the period held fixed
  is still meaningful in its own right - see :mod:`bifpy.auto.run`'s
  own docstring for when that is actually useful).
- ``settings["ips"]`` for *this* restart is
  :data:`~bifpy.auto.IPS_PERIODIC_ORBIT`, deliberately different from
  ``hopf``'s own :data:`~bifpy.auto.IPS_EQUILIBRIUM` - Auto-07p
  recognises this specific combination (restarting at a Hopf point
  while targeting a periodic-orbit continuation) and synthesizes the
  bifurcating orbit's initial shape automatically, directly from the
  equilibrium's own Jacobian at that point.

Reading back a periodic orbit
----------------------------------

Every labeled point of a periodic-orbit continuation carries its
computed orbit as
:attr:`SolutionPoint.periodic_orbit <bifpy.results.SolutionPoint.periodic_orbit>`
- a :class:`~bifpy.results.PeriodicOrbit` holding the full,
discretized :math:`u(t)` (one entry per mesh/collocation point, each
an :math:`n`-vector, alongside the corresponding
:attr:`~bifpy.results.PeriodicOrbit.normalized_time` in :math:`[0,
1]`). Sampling the orbit's own amplitude and period confirms the
closed-form answer above exactly:

.. code-block:: python

   >>> import math
   >>> for point in orbits.branches[0].points:
   ...     if point.is_labeled:
   ...         p = point.parameters[0]
   ...         period = point.all_parameters[auto.PERIOD_INDEX - 1]
   ...         amplitude = max(math.hypot(*state[:2]) for state in point.periodic_orbit.state)
   ...         print(f"p={p:.2f}  period={period:.4f}  amplitude={amplitude:.4f}  sqrt(p)={math.sqrt(p):.4f}")
   p=0.20  period=6.2832  amplitude=0.4472  sqrt(p)=0.4472
   p=1.00  period=6.2832  amplitude=1.0000  sqrt(p)=1.0000
   p=2.00  period=6.2832  amplitude=1.4142  sqrt(p)=1.4142

.. tip::

   The period is read from
   :attr:`~bifpy.results.SolutionPoint.all_parameters`, not
   :attr:`~bifpy.results.SolutionPoint.parameters` -
   ``all_parameters`` is the full Auto-07p ``PAR`` array (long enough
   to include Auto-07p's own reserved slots like ``PAR(11)``, however
   large ``npar`` itself was set), while ``parameters`` is only the
   first ``npar`` entries the model itself actually uses. See
   :attr:`SolutionPoint.all_parameters <bifpy.results.SolutionPoint.all_parameters>`'s
   own docstring for the full distinction.

.. figure:: /_static/images/tutorial/hopf_periodic_orbits.svg
   :alt: Left: amplitude vs p bifurcation diagram showing periodic orbits growing from the Hopf point. Right: the periodic orbits themselves as growing circles in the phase plane.
   :width: 100%
   :align: center

   Left: the bifurcation diagram - the equilibrium (grey, unstable for
   :math:`p > 0`) and the periodic-orbit family branching off from
   the Hopf point (blue), amplitude :math:`\sqrt p` exactly as
   predicted. Right: several of the actual computed orbits, growing
   circles in the :math:`(u_1, u_2)` phase plane.

Stability: Floquet multipliers
-----------------------------------

Just as an equilibrium's stability is read from the eigenvalues of its
Jacobian (:doc:`special_points`), a periodic orbit's stability is read
from its **Floquet multipliers** - the eigenvalues of the linearized
Poincaré return map (the linear map describing how a small
perturbation to the orbit evolves after exactly one period). An orbit
is stable when every multiplier lies strictly inside the unit circle
in the complex plane; one multiplier is always exactly :math:`1`
(perturbing *along* the orbit itself neither grows nor decays - a
useful accuracy check in its own right). bifpy reports these directly
as :attr:`SolutionPoint.floquet_multipliers
<bifpy.results.SolutionPoint.floquet_multipliers>` whenever
``settings["iid"]`` is at least 1 (its default). A real multiplier
crossing :math:`-1`, or a complex-conjugate pair crossing the unit
circle elsewhere, are exactly the period-doubling and torus
bifurcations already named in :doc:`special_points`.

Continue to :doc:`two_parameter_continuation` to trace a Hopf, fold,
or period-doubling locus - and the codimension-two points where two
such loci meet - in more depth.
