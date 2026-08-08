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

:mod:`ctypes` is the standard library's own foreign-function interface:
it lets Python call into a compiled shared library (a ``.so``/
``.dylib``/``.dll``) without writing a C extension module.
:class:`ctypes.CDLL` loads such a library and hands back callable
wrappers for its exported symbols; a :class:`ctypes.Structure` subclass
declares a byte-for-byte-matching Python mirror of a C ``struct`` (or,
here, a Fortran derived type - see below), so passing one across the
boundary is a raw memory copy, not a translation step; a
:class:`ctypes.CFUNCTYPE` builds a C function pointer *from* a Python
callable - the mechanism that lets a model's own ``func``/``stpnt``/...
be called *by* the compiled Fortran engine, not just call into it.
Everything below builds on these three primitives.

Fortran cannot be called from ctypes directly - a compiled Fortran
procedure's real calling convention (argument passing, symbol name
mangling) is compiler- and platform-specific in general, unlike C's,
which ctypes assumes. Fortran's ``bind(c)`` attribute closes this gap:
it asks the compiler to expose the given procedure or derived type
using the platform's standard C ABI instead of its own, so ctypes'
assumptions (a known symbol name, arguments passed exactly as
declared) hold. ``auto/capi/bifpy_capi.f90`` is bifpy's own ``bind(c)``
shim for exactly this reason: a small number of ``bind(c)``-declared
entry points wrapping the vendored engine's own real, non-``bind(c)``
Fortran interface, so ctypes has something it can actually call.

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

Settings: struct fields vs. keyword arguments
---------------------------------------------------

Every scalar AUTO-constant (an ``int``/``float`` Auto-07p's own manual
documents as a single value - ``ntst``, ``epsl``, ``jac``, and so on)
is a plain :class:`~bifpy.auto._capi.BifpySettings` field, defaulting
to the literal value in the manual's own "Default AUTO Constants file"
listing (``doc/auto.tex``, "The AUTO-Constants File" section) - never
a bifpy-chosen "sensible" value. This matters because
:class:`ctypes.Structure` construction silently zero-fills any field a
caller's own ``settings`` dict omits; matching the manual's own
default for *every* field, not a curated subset, means an omitted
:func:`~bifpy.auto.run`/:func:`~bifpy.auto.restart` keyword argument
behaves exactly like an omitted entry in a real ``c.*`` constants file
would - a real feature-parity requirement (see ``AGENTS.md``'s own
"Design Principle: Fidelity to Real Auto-07p" at the repository root),
not just a convenience. ``run``/``restart`` merge the caller's
``settings`` dict over :data:`~bifpy.auto._capi._SETTINGS_DEFAULTS`
once, at the very top of each function, before any other code reads
``settings[...]``.

Anything else belongs in its own keyword argument instead, never a
struct field, because a ``ctypes.Structure`` field is a fixed-size,
fixed-type memory slot that cannot hold it: variable-length or
dict-shaped data (``icu``, ``uzr``, ``uzstop``, ``thl``, ``thu``,
``stop``, ``sp``, ``parnames``, ``unames``, HomCont's ``ifixed``/
``ipsi``/``irev``), a callback (``func``, ``stpnt``, ...), or a
bifpy-only invention with no Auto-07p equivalent at all
(``keep_output``, ``transpile``). Adding a new AUTO-constant means
picking whichever of these two shapes it genuinely has, not whichever
is more convenient to implement.

``icu`` and every reserved-parameter-index constant below stay
1-based, matching Auto-07p's own ``PAR``/``ICP`` numbering, rather
than following bifpy's own otherwise-0-based Python convention
(``parameters``, ``state``, ...) - deliberately, for two reasons.
First, there is only one array, Auto-07p's own ``PAR`` - bifpy's
``parameters``/``all_parameters`` mirror it positionally, not an
independent client-relative list, and Auto-07p reserves slots wherever
its own algorithms need them, not necessarily contiguous with a
model's own parameters, so a 0-based "index relative to the model's
own parameters" would not even have a consistent meaning. Second,
Auto-07p's own manual and its own runtime diagnostics (a raised
:exc:`~bifpy.auto.AutoError`'s message, a kept run's own
``stdout.txt``) always use this same 1-based numbering, so keeping
bifpy's own numbers 1-based means they match Auto-07p's own numbers
directly, with nothing to mentally translate.

Reserved parameter slots
------------------------------

Several problem types reserve specific ``PAR`` indices for Auto-07p's
own internal bookkeeping - a periodic orbit's period at ``PAR(11)``,
an optimization run's objective value at ``PAR(10)``, a set of
diffusion coefficients starting at ``PAR(15)`` for a parabolic-PDE
wave, and so on. Auto-07p's own manual (``doc/auto.tex``,
"Restrictions on the Use of PAR" section) is the authoritative list;
:mod:`bifpy.auto`'s own ``*_INDEX`` constants (e.g.
:data:`~bifpy.auto.PERIOD_INDEX`) name every one bifpy exposes. A real
Auto-07p user is expected to have read that section and declared
``NPAR`` large enough themselves in their own ``c.*`` file; bifpy's
own API only ever asks for a model's own real parameter count
(``npar=``), so ``build_autoparameters`` (``auto/capi/bifpy_capi.f90``)
takes over that responsibility silently, flooring ``ap%npar`` to the
largest reserved index the active problem type needs.

This is not a mere convenience - Auto-07p's own vendored code never
bounds-checks a write into ``PAR``, so an unfloored ``npar`` is a
genuine out-of-bounds write, not just a wrong answer. ``build_autoparameters``'s
own comments cite the manual section-by-section for the exact
reasoning and value behind every current floor - the authoritative,
current list, kept there (not duplicated here) since it changes
exactly when a new problem type or reserved range is added. Adding a
new problem type means checking the manual's own "Restrictions on the
Use of PAR" entry for it, and adding a matching floor here unless
Auto-07p's own ``INIT2`` (``auto/src/support.f90``, already floors
``NPAR`` to 11 for *some*, not all, problem types) already covers
it - confirmed by reading ``INIT2`` directly for the specific ``IPS``
value in question, not assumed from a neighboring problem type's own
coverage.

A related, easy-to-miss asymmetry: for some problem types, ``stpnt``
is called with a *longer* state array than ``func``/``fopt`` receive
for the same run - optimization's own extra Lagrange-multiplier slot,
a parabolic-PDE wave's own doubled ``(u, du/dxi)`` state. The extra
slot(s) are either overwritten by Auto-07p immediately after
``stpnt`` returns (optimization - a model's own callback does not
need to set it deliberately) or must be genuinely, meaningfully filled
by the model's own ``stpnt`` (a parabolic wave's own second half is a
real initial guess for the state's spatial derivative, not a
placeholder). Check which is true for a new problem type by reading
its own ``STPN*`` driver directly, rather than assuming ``stpnt``'s
array length always equals a model's own ``ndim``.

Not every piece of Fortran-side setup bifpy's shim owns shows up as an
array-bounds risk. Some of Auto-07p's own vendored code reads
module-scope global state that a real front end (reading a ``c.*``
file, calling Auto-07p's own C/Python API) would normally have
populated before ever calling into the numerical core - and a
subtly wrong or entirely unset value there can produce a crash with no
obvious connection to anything ``bifpy_capi.f90`` itself does (for
example, a segfault deep inside ``libgfortran``'s own string handling,
reached only because ``AUTO_CONSTANTS``'s *textual* ``ICU`` list -
distinct from the plain integer array bifpy's own algorithms use -
was left unallocated). ``bifpy_capi.f90``'s own ``sync_constants_scalars``
and similar helpers exist specifically to perform this setup
explicitly, mirroring what a real front end's own initialization does.
When wiring up a new Auto-07p entry point, check whether it reads
anything from ``AUTO_CONSTANTS`` or another vendored module's own
global state beyond what the ``AUTOPARAMETERS`` struct already
carries, rather than assuming everything flows through it.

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

Continue to :doc:`file_formats` for how step 5 above actually reads
``fort.7``/``fort.8``/``fort.9``, and the gotchas in doing so
correctly, or skip ahead to :doc:`testing_conventions` for how this
architecture is verified.
