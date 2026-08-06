Subprocess and Worker Architecture
=====================================

This chapter traces one :func:`bifpy.auto.run` call end to end, through
every layer between a caller's plain Python callbacks and Auto-07p's
own compiled Fortran engine - the internals :doc:`../api/auto`
documents module by module; this chapter explains how they fit
together and, in particular, *why* the architecture looks the way it
does.

Why a subprocess at all
----------------------------

Auto-07p can terminate its whole host process outright on certain
unrecoverable internal errors. Loading the compiled engine directly
into a user's own interactive Python session would make one mistake
in a model definition capable of silently ending that session, with
no Python exception to catch. bifpy avoids this entirely: every
continuation runs in a short-lived child process instead. If Auto-07p
aborts, only that child dies, and the caller gets an ordinary,
catchable :exc:`~bifpy.auto.AutoError` - this is why ``run``/
``restart`` are plain, ordinary-looking functions returning a result
or raising an exception, never anything that could take the calling
process down with it.

.. important::

   Nothing in :mod:`bifpy.auto._capi` or :mod:`bifpy.auto._worker`
   should ever be used in the process a :mod:`bifpy.auto` caller is
   running in - only inside the dedicated subprocess
   :mod:`bifpy.auto._process` starts. Both modules keep their leading
   underscore for exactly this reason, not merely as a naming
   convention.

fork vs. spawn
------------------

How the child process is started differs by platform - the one place
bifpy's own behavior genuinely differs across Linux, macOS, and
Windows:

- **Linux** uses ``multiprocessing.get_context("fork")``: the child
  gets a copy-on-write duplicate of the parent's entire memory at the
  moment of the call, including whatever ``func``/``stpnt``/``pvls``/
  ``bcnd``/``icnd``/``fopt`` already are in memory - no serialization
  happens at all. Any Python callable works identically as a result: a
  plain function, a lambda, a closure, or a function defined
  interactively in a Jupyter notebook cell.

- **macOS and Windows** use ``multiprocessing.get_context("spawn")``:
  the child is a genuinely new interpreter process that never shared
  memory with the parent, so the parent must *pickle* everything the
  child needs, including those same six callbacks, and the child
  unpickles it. Plain pickle can only serialize a function *by
  reference* ("the function named X in module Y"), not by value, so
  under spawn each callback must be a plain, top-level function
  defined in an importable module - not a lambda, closure, or a
  function defined directly in a notebook cell (whose own ``__main__``
  is not backed by a re-importable file). Windows has no ``fork()`` at
  the operating-system level at all; macOS still has one, but Python's
  own default has been ``spawn`` there since 3.8, for reasons upstream
  Python and Apple both document, and bifpy follows that default
  rather than overriding it.

The ctypes boundary
------------------------

:class:`bifpy.auto._capi.BifpySettings` is a :class:`ctypes.Structure`
mirroring the ``bind(c)`` derived type ``bifpy_settings`` in
``auto/capi/bifpy_capi.f90`` field for field - every scalar
AUTO-constant (:doc:`../guide/auto_constants`) becomes a struct field
here. Anything variable-length or dict-shaped instead (``icu``,
``uzr``, ``uzstop``, ``thl``, ``thu``, ``stop``, ``parnames``,
``unames``, and HomCont's ``ifixed``/``ipsi``/``irev``) gets its own
count-plus-array marshaling, since a ctypes struct cannot hold a
variable-length array; a callback (``func``, ``stpnt``, ``bcnd``,
``icnd``, ``fopt``, ``pvls``, and the ``*_jac`` analytic-derivative
variants) becomes a ctypes function-pointer trampoline, since a struct
cannot hold a Python function either. :mod:`bifpy.auto._worker` builds
each trampoline for the current run and points
:class:`~bifpy.auto._capi.UserFunctionList`'s own fields at them.

Every trampoline follows the same shape: it receives raw memory
addresses from Fortran, wraps each one as a numpy array backed by that
same memory (no copy, via :meth:`ctypes.Array.from_address` rather
than :func:`numpy.ctypeslib.as_array` on a :class:`~ctypes.POINTER`
instance - the latter sets up a ctypes-internal keep-alive reference
cycle that a repeated, high-frequency callback like this cannot afford
to accumulate), calls the caller's own plain Python callback with
those arrays, and writes any returned values back into the buffer
Fortran expects. Because these calls cross the Fortran/ctypes
boundary, an exception a callback raises cannot always propagate back
to Python as an ordinary exception would - see
:mod:`bifpy.auto._worker`'s own module docstring for the exact failure
modes this produces and how they are guarded against.

Orchestration: ``_process.py``
------------------------------------

:mod:`bifpy.auto._process` is where :func:`~bifpy.auto.run` and
:func:`~bifpy.auto.restart` themselves are defined (and re-exported
through :mod:`bifpy.auto`'s own facade). One call does, in order:

1. Merge the caller's ``settings`` dict with Auto-07p's own real
   defaults (:doc:`../guide/auto_constants`).
2. Validate everything checkable ahead of time without starting a
   subprocess at all - an unsupported ``settings["ips"]``, a missing
   required ``*_jac`` callback, a malformed ``stop`` entry, an
   unresolvable ``icu``/``uzr``/... name - so a programming error is
   reported immediately and clearly, not as a confusing failure deep
   inside a subprocess.
3. Create a fresh temporary directory, start the child process (fork
   or spawn, above), and wait for it.
4. If Auto-07p failed, raise :exc:`~bifpy.auto.AutoError` with its
   captured output and the (always preserved) output directory
   attached.
5. If it succeeded, parse ``fort.7``/``fort.8``/``fort.9`` from that
   directory (:mod:`bifpy.auto._parsing`) into a
   :class:`~bifpy.results.ContinuationResult`, clean the directory up
   (unless ``keep_output=True``), and return the result.

Inside the child, :mod:`bifpy.auto._worker` builds the callback
trampolines, constructs a :class:`~bifpy.auto._capi.BifpySettings`,
and calls into the compiled engine via :mod:`bifpy.auto._capi`'s
ctypes bindings - Auto-07p then runs exactly as it would from its own
native Fortran/C front end, writing its own raw output files, which
the parent process parses back in step 5 above.

This is not the only way bifpy drives Auto-07p - see
:doc:`native_execution_architecture` for the ``transpile=True``
native-execution fast path, a second, independent architecture
bypassing everything on this page (the subprocess model above, the
``ctypes`` boundary, ``bifpy_capi.f90`` itself) in favor of compiling a
generated model directly into a standalone Auto-07p executable.

Continue to :doc:`testing_conventions` for how this architecture is
verified.
