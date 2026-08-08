Testing Conventions
======================

What a test may touch
--------------------------

Tests and examples must only use the public ``bifpy``/``bifpy.auto``
API - never import :mod:`bifpy.auto._capi`, :mod:`bifpy.auto._process`,
:mod:`bifpy.auto._worker`, or :mod:`bifpy.auto._parsing` directly (see
:doc:`worker_architecture` for why these stay private). Three test
files are an intentional, documented exception - each explains why in
its own docstring:

- ``tests/test_import.py`` - a packaging/build sanity check with no
  public-facing behavior to speak of.
- ``tests/test_multiprocessing_context.py`` - fork vs. spawn
  (:doc:`worker_architecture`) is genuinely unobservable through the
  public API alone, so forcing the untaken branch requires
  monkeypatching the private selection function directly.
- ``tests/test_vendor_code_consistency.py`` - compares a private
  module's hand-transcribed copy of a small vendored Fortran table
  against that table's own current source text, to catch it silently
  going stale after a future :doc:`vendoring` sync; there is no
  public-facing behavior these copies exist to guard except indirectly.

Any new test needing a similar exception should be documented in that
file's own docstring, not silently added.

What deserves a new test file
------------------------------------

``tests/`` generally has one file per problem-type-and-feature
combination, each with its own from-scratch closed-form model or a
real-Auto-07p-cross-checked one - not a thin wrapper. **No dedicated
test file for a small, additive, low-risk change** (a new optional
keyword argument guarding an already-tested code path): extend an
existing, closely related test instead, or skip new coverage entirely
if existing tests already exercise the underlying mechanism. This is
specifically about incidental Python-level plumbing - anything that
touches Auto-07p's own numerics still gets full verification.

Verifying correctness
--------------------------

Verify new problem-type or numerical work against a closed form where
one exists (several tutorial chapters use exactly this technique - the
Hopf normal form in :doc:`../tutorial/periodic_orbits`, the cusp
normal form in :doc:`../tutorial/two_parameter_continuation`), or
against a real, separately installed Auto-07p, digit-for-digit where
possible - not just "does it run." See
:doc:`package_layout`'s own "Cross-checking against real Auto-07p"
section for how to invoke a real installation directly.

Debugging crashes and surprising results
-------------------------------------------------

Before writing any fix - to vendored Fortran especially, but to
bifpy's own wrapping layer too - for a crash or a result that looks
wrong, incomplete, or surprising compared to real Auto-07p: see
``AGENTS.md``'s own "Design Principle: Fidelity to Real Auto-07p" at
the repository root first. Its central point bears repeating here
because it is easy to reach for a Fortran-side patch before checking
it: a "missing" feature very often already exists in real Auto-07p,
reached through a different top-level dispatch path than bifpy
currently calls into, and *that* real ``main.f90`` dispatch (or the
equivalent driver-selection logic for the problem type in question)
should be traced directly before assuming a vendored file needs new
code - a documented, previously-confirmed case cost real, avoidable
work by skipping straight to writing new Fortran instead. Cross-check
against a real, separately installed Auto-07p (:doc:`package_layout`'s
own "Cross-checking against real Auto-07p") whenever a result is
surprising enough to be worth this level of care.

Auto-07p's own compiled code, and the ctypes callback trampolines
bifpy builds to call into it, are the two places a genuine crash
(rather than an ordinary Python exception) can occur:

- Use ``gdb`` for an initial backtrace, but do not trust a
  delayed-crash location literally. A backtrace shows where a crash
  was *detected*, not necessarily where the underlying bug is - silent
  memory corruption (an out-of-bounds write that does not immediately
  fault) can crash much later, in innocent, unrelated code. If the
  backtrace's own location does not causally connect to the code that
  was actually running, suspect a delayed symptom and re-run the same
  reproduction under ``valgrind --track-origins=yes`` instead - slower,
  but it pinpoints the actual corrupting write directly. For a
  reproduction spanning several subprocess stages, isolate the
  specific stage under suspicion first before running it under
  valgrind, since instrumentation overhead makes a multi-subprocess
  reproduction impractically slow otherwise. A debug rebuild of the
  vendored engine (``gfortran -fcheck=all -fbacktrace -g``, in place of
  ``auto/Makefile``'s own ordinary flags) makes ``gdb``'s own backtrace
  substantially more precise for a crash inside Auto-07p's own code -
  worth reaching for directly on a crash through a Fortran call site,
  rather than only after a first plain-build attempt proves
  inconclusive.

- :mod:`bifpy.auto._worker`'s own ``run()``/``restart()`` disable the
  Python garbage collector for the whole lifetime of the subprocess -
  this fixes a real CPython GC-reentrancy crash that occurs when a
  ctypes callback executes many Fortran stack frames deep, very
  densely, and is safe specifically because both functions only ever
  run inside a short-lived subprocess dedicated to one Auto-07p run.
  Do not remove this.

.. warning::

   Never build a numpy view (or any other ctypes derived-type
   instance) from a ctypes callback's own pointer argument via
   ``ctypes.cast(pointer, derived_type).contents`` (what
   :func:`numpy.ctypeslib.as_array` does internally when given a
   :class:`~ctypes.POINTER` instance). Dereferencing a pointer
   *received as a callback argument* this way sets up a
   ctypes-internal keep-alive reference cycle between the new derived
   object and the source pointer on every single call - with the
   garbage collector disabled for the whole subprocess (above), such a
   cycle is never reclaimed until the subprocess exits. Invisible for
   a model needing only thousands of calls, but a genuine, unbounded
   memory leak for one needing tens or hundreds of millions (a dense
   mesh, finite-differenced Jacobians, many continuation steps).

   Every ``FUNC_C``/``STPNT_C``/``PVLS_C``/``BCND_C``/``ICND_C``/
   ``FOPT_C`` pointer argument (:mod:`bifpy.auto._capi`) is declared
   ``ctypes.c_void_p`` specifically so ctypes hands the trampoline a
   plain integer address rather than a ``POINTER`` instance;
   :mod:`bifpy.auto._worker`'s own array-building helpers construct
   the numpy view from that raw address via
   :meth:`ctypes.Array.from_address` instead - the same zero-copy,
   writes-visible-to-Fortran semantics, with nothing for a cycle to
   form around. Any new trampoline, or any other code that touches a
   callback's own pointer argument, must follow this same pattern.
   This is specific to pointers *received* as callback arguments -
   casting a raw address to build an *outgoing* call argument does not
   create this cycle and is fine.

This concludes the Developer Reference. See :doc:`../index` for the
manual's own top level, or ``AGENTS.md`` at the repository root for
further durable project conventions (coding style, commit conventions,
the recipe for adding a new AUTO-constant) not repeated here.
