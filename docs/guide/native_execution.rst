The Native-Execution Fast Path (``transpile=True``)
========================================================

By default, :func:`~bifpy.auto.run` and :func:`~bifpy.auto.restart`
drive Auto-07p through :mod:`ctypes`: your ``func``/``stpnt``/...
callbacks are ordinary Python functions, called once per residual
evaluation from inside Auto-07p's own Newton corrector. That path has
no restrictions at all on what a callback may do (:doc:`defining_a_model`),
but it pays the cost of the Python interpreter on every single one of
those calls - for a model whose own equations dominate a run's total
time, that overhead can be substantial.

``transpile=True`` is a different way to run the *same* callbacks:
instead of interpreting them, bifpy translates them into real Fortran
source, compiles it, and links it directly into a standalone Auto-07p
executable - the same real front end (``PROGRAM AUTO``) a real Auto-07p
demo's own ``.f90``/``c.<name>`` pair runs through, not a bifpy-invented
mechanism. There is no Python interpreter left in the loop at all once
the executable starts, and no ``ctypes`` boundary of any kind involved.

.. code-block:: python

   result = run(func, stpnt, settings, icu=[1], transpile=True)
   locus = restart(func, settings, icu=[1, 2], restart_point=fold, transpile=True)

Both accept exactly the same arguments either way - ``transpile`` only
changes *how* the same call is executed, never what a valid call looks
like. ``transpile=False`` (the default) is unchanged from before this
feature existed.

How it works, briefly
--------------------------

Each callback you pass is called exactly **once**, with placeholder
symbols (via `sympy <https://www.sympy.org/>`_) standing in for the
numbers a real call would use, instead of real ``numpy`` arrays. Whatever
expression tree it builds - the same arithmetic a real call would
perform, just performed symbolically - is printed directly as Fortran
source text: real ``SUBROUTINE FUNC``/``STPNT``/``BCND``/``ICND``/``FOPT``
subroutines, with Auto-07p's own real argument lists, exactly the shape
a human-written Auto-07p demo file already has. That file is compiled
with ``gfortran`` and linked directly against the same compiled Fortran
engine the interpreted path calls into via ``ctypes`` - so both paths
run the *identical* numerical algorithm; only how your model's own
equations get evaluated differs.

This is why ``transpile=True`` has real limits on what a callback may
do (below): it only works for a callback that always performs the
*same sequence of arithmetic operations* regardless of the actual
numbers involved - tracing it once, symbolically, has to be equivalent
to calling it any number of times with real numbers.

When to use it
-------------------

- **Performance.** A run whose own residual evaluation - not Auto-07p's
  own linear algebra - dominates total time (a model with an expensive
  ``func``, a large ``ndim``, or many continuation steps) can be
  substantially faster: routing every single evaluation through the
  Python interpreter is the dominant cost in that regime, and this path
  removes it entirely. There is no bifpy-side benchmark number to quote
  in general - it depends entirely on how expensive your own model's
  equations are relative to Auto-07p's own solver overhead - so measure
  on your own model before committing to it for a long production run.
- **An exact analytic Jacobian with no derivative callback of your
  own to write** - see :ref:`auto-jacobian` below. This is available
  *only* on this path.

When not to use it
------------------------

- Your callbacks use Python control flow whose *outcome* depends on the
  runtime value of a state variable or parameter (an ``if``/``while``
  condition, a ``min``/``max``/``round`` call on one, anything that
  needs a concrete number rather than a symbolic expression). Tracing
  such a callback fails - see :ref:`what-can-be-traced` below for
  exactly where the line is and what happens when it is crossed.
- Your model uses ``pvls`` at all. ``pvls`` inherently needs to read
  Auto-07p's own *live* solution state mid-run (via ``extras.getp`` -
  :doc:`defining_a_model`) - not a pure function of ``(state,
  parameters)`` with a fixed symbolic expression, so there is nothing
  for this path to trace at all. Combining the two raises ``ValueError``
  immediately:

  .. code-block:: pycon

     >>> run(func, stpnt, settings, icu=[1], pvls=my_pvls, transpile=True)
     ValueError: pvls cannot be used together with transpile=True - ...

- ``gfortran`` is not on your ``PATH``. This project already requires
  it, unconditionally, to build bifpy itself (see the project's own
  README for how to install it on each platform) - ``transpile=True``
  simply requires it again, at call time, to compile the equation file
  it generates. Deliberately not configurable (no argument to point at
  a different compiler or path) - checked immediately, before any
  tracing work starts, raising ``RuntimeError`` with instructions if it
  is missing, rather than failing confusingly partway through.
- The run is short, cheap, or a one-off exploratory call, where the
  fixed overhead of generating, compiling, and linking a fresh
  executable is not worth paying - the interpreted default has no such
  startup cost.
- You need to iterate quickly on a model that might not be traceable
  yet (see below) - the interpreted path never rejects a callback for
  what it *does*, only ``transpile=True`` does.

.. _what-can-be-traced:

What can and cannot be traced
-----------------------------------

A traceable callback is built entirely from:

- Ordinary arithmetic: ``+``, ``-``, ``*``, ``/``, ``**``, unary ``-``,
  ``abs()``.
- Comparisons (``<``, ``<=``, ``>``, ``>=``, ``==``, ``!=``) *only* if
  their result is never itself turned into a plain ``bool`` (never fed
  to ``if``/``while``, ``and``/``or``/``not``) - see below for what
  happens when one is.
- Any of the following functions, from either ``numpy`` or the standard
  library ``math`` module (both spellings trace identically):

  .. list-table::
     :header-rows: 1
     :widths: 50 50

     * - One argument
       - Two arguments
     * - ``exp``, ``log`` (one or two arguments - a base, matching
         ``math.log``'s own convention), ``log2``, ``log10``, ``sqrt``,
         ``sin``, ``cos``, ``tan``, ``sinh``, ``cosh``, ``tanh``,
         ``arcsin``/``asin``, ``arccos``/``acos``, ``arctan``/``atan``,
         ``arcsinh``/``asinh``, ``arccosh``/``acosh``,
         ``arctanh``/``atanh``, ``fabs``/``absolute``
       - ``arctan2``/``atan2``, ``power``/``pow``, ``maximum``,
         ``minimum``

  ``math`` functions are supported deliberately, not just ``numpy``
  ones: a plain Python object has no general way to intercept a
  ``math`` module function at all (unlike a ``numpy`` ufunc, which
  dispatches through ``__array_ufunc__``) - bifpy works around this
  itself, transparently, so a callback written with ``math.exp``/
  ``math.sin``/... traces exactly like one written with ``np.exp``/
  ``np.sin``/....

Anything else - a callback that branches on a state/parameter value's
own runtime magnitude, mutates state outside its own arguments, calls
``cmath`` (Auto-07p's own continuation state is always real-valued;
returning a complex value from any of these callbacks is never valid,
traced or not), or calls a ``numpy``/``math`` function not in the list
above - raises ``bifpy.auto.TranspileError``, naming the callback and
the specific reason, **before anything is compiled or run**:

.. code-block:: pycon

   >>> def func(state, parameters):
   ...     if state[0] > 0:
   ...         return [1.0]
   ...     return [-1.0]
   >>> run(func, stpnt, settings, icu=[1], transpile=True)
   TranspileError: could not transpile func: cannot transpile a callback
   whose control flow (an if/while condition, or a boolean test on a
   state/parameter value or an expression built from one) depends on
   the runtime value of a state variable or parameter - transpile=True
   only supports a callback that always performs the same sequence of
   arithmetic operations regardless of the numbers involved

``transpile=True`` never silently falls back to the interpreted path -
either every callback you supplied traces successfully and the whole
run proceeds natively, or none of it does and you get
``TranspileError`` immediately, with nothing compiled or run at all.

.. _auto-jacobian:

Automatic analytic Jacobians: ``AUTO_JACOBIAN``
-----------------------------------------------------

:doc:`defining_a_model` covers ``jac``/``bcnd_jac``/``icnd_jac``/
``fopt_jac``, the callbacks that supply an analytic derivative instead
of Auto-07p's own default finite differencing (``settings["jac"] =
1``). On the interpreted path, one of these is always a callback *you*
write and are responsible for keeping correct. On ``transpile=True``,
you can instead pass :data:`bifpy.auto.AUTO_JACOBIAN` in place of any
of the four, and bifpy derives that exact derivative for you, directly
from the already-traced expression of the callback it pairs with
(``func`` for ``jac``, ``bcnd`` for ``bcnd_jac``, and so on) - via
`sympy.diff <https://docs.sympy.org/latest/modules/core.html#sympy.core.function.diff>`_,
symbolic (exact) differentiation, not a numerical approximation:

.. code-block:: python

   from bifpy import auto

   def func(state, parameters):
       x, y = state[0], state[1]
       mu = parameters[0]
       return [y, mu*x - x**2]

   def stpnt(state, parameters, normalized_time):
       state[0] = 0.0
       state[1] = 0.0
       parameters[0] = 0.0

   settings = dict(
       ips=auto.IPS_EQUILIBRIUM, ndim=2, npar=1, jac=1,   # JAC=1: analytic derivative required
       ntst=20, ncol=4, iad=3, ilp=1, isp=2, iads=1,
       nmx=100, itmx=9, itnw=5, nwtn=3,
       ds=0.01, dsmin=0.001, dsmax=0.1,
       rl0=-10.0, rl1=10.0, epsl=1e-7, epsu=1e-7, epss=1e-5,
   )

   result = auto.run(
       func, stpnt, settings, icu=[1],
       jac=auto.AUTO_JACOBIAN,     # instead of writing your own jac(state, parameters) -> (...)
       transpile=True,
   )

Why this matters, beyond convenience: a hand-written ``jac`` is a
second, independent piece of code that has to stay in exact agreement
with ``func`` - a classic source of silent bugs whenever one is edited
and the other is not. ``AUTO_JACOBIAN`` cannot drift this way, since it
is recomputed fresh from whatever ``func`` (or ``bcnd``/``icnd``/
``fopt``) actually says every time. It also gives an *exact* answer,
whereas ``settings["jac"] = 0``'s own default finite differencing is
only an approximation - relevant to Auto-07p's own manual recommendation
to prefer an analytic Jacobian for sensitive problems and for
computations where Auto-07p builds an extended system internally (a
locus continuation, :doc:`../tutorial/branch_switching`).

Only some of the four need to be ``AUTO_JACOBIAN`` - mix and match
freely with a real callable for the others, or with problem types that
do not need all four at all (``bcnd_jac``/``icnd_jac`` only matter for
a general BVP; ``fopt_jac`` only for
:data:`~bifpy.auto.IPS_OPTIMIZATION`). Whichever ones the problem type
actually needs are still checked the same way as before -
``settings["jac"] = 1`` requires every one the problem type uses,
``AUTO_JACOBIAN`` or a real callable both count.

This capability is genuinely specific to ``transpile=True``: on the
interpreted path there is no symbolic representation of your model to
differentiate at all, so ``jac``/``bcnd_jac``/``icnd_jac``/``fopt_jac``
must always be a real callable there - passing ``AUTO_JACOBIAN`` with
``transpile=False`` is meaningless and rejected.

Requirements and interaction with other settings
-------------------------------------------------------

- **gfortran on PATH** - see above.
- **No ``pvls``** - see above.
- ``keep_output=True`` preserves the generated equation file and the
  compiled executable alongside ``fort.7``/``8``/``9``, in
  :attr:`ContinuationResult.output_directory
  <bifpy.results.ContinuationResult.output_directory>` - the same
  single flag that already preserves the interpreted path's own raw
  output, now covering the native path's own intermediate files too.
- A failed compile, link, or run all raise :exc:`~bifpy.auto.AutoError`
  - the same exception type, and the same "raw output preserved
  regardless of ``keep_output``" contract, the interpreted path already
  uses, so code that catches ``AutoError`` around a ``run``/``restart``
  call does not need to know or care which path actually executed.
- Every other argument - ``icu``, ``uzr``, ``stop``, ``parnames``, ...
  - works exactly as documented in :doc:`running_continuations`,
  including a ``str`` name anywhere an index is accepted (resolved
  automatically before tracing starts).

Current coverage
---------------------

``transpile=True`` has been verified, digit-for-digit against the
interpreted path (and, independently, against closed-form answers)
across every major problem-type family: algebraic systems and
equilibria, maps, periodic orbits, general boundary value problems
(with ``bcnd``/``icnd`` and their analytic derivatives), optimization
(plain and of periodic solutions, restart-only), HomCont, time
integration, and the parabolic-stationary-state PDE sub-mode - a
two-parameter fold-locus restart and a restart-only, two-stage
optimization run are both covered too, not just a single cold start.
The remaining parabolic-PDE sub-modes (they share the same underlying
mechanism the verified one already exercises) and
:data:`~bifpy.auto.IPS_GENERAL_BVP_WITH_FLOQUET_MULTIPLIERS` have not
yet been separately verified through this path - as with any bifpy
gap, this is something to close, not a permanent limitation, if it
turns out to matter for your own model.

Continue to :doc:`running_continuations` for the complete ``run``/
``restart`` argument reference, or :doc:`../reference/native_execution_architecture`
for how this path is actually built, if you are contributing to bifpy
itself rather than just using it.
