Native-Execution Architecture (``transpile=True``)
========================================================

This chapter is the contributor-level counterpart to
:doc:`../guide/native_execution` - that chapter explains how to *use*
``transpile=True``; this one explains how it is *built*, and why it
looks the way it does. It assumes :doc:`worker_architecture`'s own
account of the interpreted/``ctypes`` path as background - the native
path is a second, independent way to drive the same compiled Fortran
engine, not a variant of that one.

A real front end, not ``bifpy_capi.f90``
----------------------------------------------

The interpreted path's own entry point, ``auto/capi/bifpy_capi.f90``,
is bifpy's own ``bind(c)`` shim - a reimplementation of Auto-07p's real
front end, shaped for the ``ctypes`` boundary. The native path instead
vendors Auto-07p's own *original* command-line driver,
``auto/native/main.f90`` (``PROGRAM AUTO`` - kept in sync by
``auto/update``, like every other vendored file), and runs a generated
model through *that*, unmodified - literally the same front end a real
Auto-07p demo's own compiled executable runs through, not a bifpy
reimplementation of it. ``bifpy_capi.f90`` is untouched by any of this;
the two paths do not share a Fortran-side entry point at all.

``main.f90`` deliberately lives outside ``auto/src/``/``auto/capi/``,
not because it needs to be treated differently in principle, but
because the ``Makefile``'s own ``AUTOBJ``/``MODOBJ`` wildcard globs
(feeding the ``shared``/``static`` targets) only look inside those two
directories - keeping it out means it is never accidentally linked
into ``libbifpy.so``/``.a`` (which would plant a stray ``main``/
``MAIN__`` symbol inside something ``ctypes.CDLL`` loads). Real
Auto-07p's own demo build (``cmds.make``) confirms this same separation
independently: it never bundles ``main.o`` into any shared/static
library either, only ever linking it directly per demo executable -
exactly what ``auto/Makefile``'s own ``native`` target does here too
(``main.o`` plus ``static``'s own ``libbifpy.a``).

A generated equation file is a real demo file
----------------------------------------------------

Auto-07p's own ``interfaces.f90`` calls ``FUNC``/``BCND``/``ICND``/
``FOPT`` as plain external Fortran procedures, resolved at link time -
confirmed directly, not assumed, by reading both ``interfaces.f90``
itself and a real demo's own source. A generated equation file is
therefore a bare ``SUBROUTINE FUNC(NDIM,U,ICP,PAR,IJAC,F,DFDU,DFDP)``
and siblings, Auto-07p's own real (non-``bind(c)``) argument list -
unrelated to ``auto/src/user_c.f90``'s own ``func_c``/``stpnt_c``/...
abstract interfaces, which exist specifically for the ``ctypes``
boundary the interpreted path uses. All six subroutines
(``FUNC``/``STPNT``/``BCND``/``ICND``/``FOPT``/``PVLS``) are always
generated, even when empty - Auto-07p's own real demo files define all
six unconditionally too, since ``interfaces.f90`` references every one
by name regardless of problem type.

Symbolic tracing, not source translation
----------------------------------------------

:mod:`bifpy.auto._transpile` turns a callback into Fortran by tracing,
not by parsing and translating its Python source (an AST-based
transpiler). Each callback is called exactly once with
``sympy.Symbol`` placeholders (wrapped in ``_Symbolic``, which
implements ``__array_ufunc__`` so ``np.exp``/``np.sqrt``/... trace
correctly - a bare ``sympy.Symbol`` has no ``.exp()`` method and fails
outright otherwise) standing in for a real numeric call's own
``numpy`` arrays, and the resulting expression tree is printed directly
via a small ``sympy.printing.fortran.FCodePrinter`` subclass
(``_FortranArrayPrinter``).

This was a deliberate choice over an AST-based transpiler: symbolic
tracing gives one sharp, mechanical failure signal (a trace either
succeeds or raises) instead of an AST-based approach's fuzzier "which
Python constructs have we handled" surface, and - the deciding factor
- a real ``sympy`` expression tree is what makes
:data:`~bifpy.auto.AUTO_JACOBIAN` possible at all: ``sympy.diff`` on an
already-traced expression, not a numerical or AST-level
approximation. The real cost of this choice is a narrower expressible
subset (no runtime control flow, no side effects) - an intentional
trade, not an oversight; see the module's own docstring for the full
reasoning.

Two ``math``/``numpy``-interaction details worth knowing before
touching this module:

- ``math.exp``/``math.sin``/... needed their own fix, for a different
  reason than ``numpy``'s own functions did: a plain Python object has
  *no* way to intercept a ``math`` module function at all (it is a
  thin C wrapper around ``PyFloat_AsDouble``, trying only
  ``__float__``) - ``_patched_math`` works around this with a scoped
  monkeypatch of the ``math`` module, active only for the duration of
  one traced callback call.
- A bare Python complex literal (``1j``) sympifies through with no
  error at all, and would otherwise print as a Fortran ``CMPLX(...)``
  silently mixed into a ``DOUBLE PRECISION`` assignment -
  ``_fortran_assignment`` checks ``expr.is_real is False`` explicitly
  (every symbol this module ever traces with is declared
  ``real=True``, so ``sympy`` can always decide this) and raises
  ``TranspileError`` instead.
- ``sympy``'s own Fortran printer has no ``_print_asinh``/
  ``_print_acosh``/``_print_atanh`` at all (confirmed directly - not a
  Fortran-standard gating issue, ``gfortran`` supports all three
  unconditionally with no special flag), and its own ``_print_Float``
  rounds to ~15 significant digits by default, not enough to round-trip
  an arbitrary ``IEEE-754`` double exactly - ``_FortranArrayPrinter``
  overrides both.

Correctness details easy to get subtly wrong
-----------------------------------------------------------

Three correctness details that are easy to get subtly wrong if
extending this module - all three already caused real problems once,
so all three are called out explicitly here:

- **The IJAC==0/1/2 guard.** A generated subroutine's own
  derivative section (``DFDU``/``DFDP``, ``DBC``, ``DINT``) is wrapped
  in exactly Auto-07p's own real guard (``_derivative_block``): return
  before touching *any* derivative buffer when ``IJAC==0``; return
  before touching the *parameter*-derivative columns when ``IJAC==1``.
  This is not just correctness - ``AGENTS.md``'s own "Never build a
  numpy view..." note documents a real, previously-confirmed SIGSEGV
  from writing to a parameter-derivative buffer Auto-07p only ever
  allocates as a one-element placeholder for an ``IJAC==1`` call
  (``periodic.f90``'s own torus-continuation ``FNTR``) - the exact same
  buffer-size assumption a generated subroutine must never violate,
  just enforced in Fortran directly here instead of the ``ctypes``
  trampoline. Verified directly, not just argued: a deliberately
  one-element ``DFDP`` placeholder buffer, passed to a generated
  ``FUNC`` with ``IJAC==1``, is left completely untouched.
- **stpnt's own state-array length is not always ndim.** The
  ``ctypes`` path's own trampoline sizes ``stpnt``'s array from
  whatever real ``NDIM`` value Auto-07p's own ``STPNT_C`` call happens
  to pass at runtime - already correctly adjusted by Auto-07p's own
  dispatch by that point. This module has no such runtime signal: it
  must decide the array size in Python, before generating (let alone
  running) any Fortran at all. Two real, confirmed exceptions
  (``bifpy.auto._process._stpnt_state_length`` computes the right
  value from ``settings["ips"]``/``settings["ndim"]``, threaded through
  as ``generate_equation_file``'s own ``stpnt_state_length``):
  ``IPS_OPTIMIZATION`` calls ``STPNT`` with one entry more than
  ``func``/``fopt``'s own; every parabolic-PDE sub-mode
  (confirmed directly by reading ``auto/src/parabolic.f90``'s own
  ``AUTOPE`` - ``"NDIM = 2*NDIM"``, unconditional for all five, before
  its own per-problem-type dispatch even begins) doubles it. Tracing
  with the wrong length fails cleanly (an ordinary ``IndexError``,
  wrapped into ``TranspileError``) rather than corrupting anything -
  this is a pure Python-level bookkeeping concern, resolved entirely
  before any Fortran exists - but it is exactly the kind of gap that
  stays latent until a specific model happens to touch the extra
  slot(s), so watch for it when adding a new problem type's own
  coverage.
- **A parameter-derivative column is indexed by the literal ``PAR``
  index, never by a runtime ``ICP(k)`` lookup.** ``DFDP``/``DBC``/
  ``DINT``'s own parameter-derivative columns (``_auto_derive_jac``
  and its ``bcnd``/``icnd``/``fopt`` counterparts) write to
  ``icu[k]`` - the literal, real ``PAR`` index, already known in
  Python at Fortran-generation time, since ``icu`` is fully resolved
  before tracing ever starts - not ``ICP(k)``, an index read back from
  Auto-07p's own array at runtime. The two coincide for ordinary
  continuation and Hopf-to-periodic-orbit branch-switching (Auto-07p
  always calls a generated subroutine with its own ``ICP`` dummy
  argument equal to ``icu`` itself, in the same order), which is why
  this is easy to get wrong without it showing up immediately - it
  only diverges during a special-point-locus restart (``ISW=2``/``3``),
  where a driver like ``FNPLF``/``FFPL`` (``auto/src/periodic.f90``)
  folds a raw ``DFDP`` column straight into the *extended system's own
  residual*, not just its Jacobian, so a wrong column there degrades
  Newton's own iteration from quadratic convergence to none at all -
  silently, freezing at the same point every step rather than raising
  any error. ``ICP(k)`` is Auto-07p's own internal, self-consistent
  scratch-buffer convention for its *finite-difference* fallback
  (``auto/src/interfaces.f90``'s ``FUNI``, reached only when
  ``jac=0``) - never what a real, hand-written analytic (``jac=1``)
  ``FUNC``/``BCND``/``ICND``/``FOPT`` is supposed to do, confirmed
  directly against real demo Fortran source (e.g.
  ``demos/abcb/abcb.f90``'s own ``FUNC``, which writes every
  parameter's own literal ``DFDP`` index, not just the currently-free
  ones, and never through ``ICP``). Bake in the literal index for any
  new derivative column this module generates, and verify against a
  special-point-locus restart specifically, not just an ordinary run -
  the ordinary case cannot distinguish the two conventions at all.

Orchestration: ``_run_native``
------------------------------------

``bifpy.auto._process._run_native`` slots into the *same* seam
``run``/``restart`` already have between "drive Auto-07p" and "parse
``fort.7``/``8``/``9``" - both already funnel every artifact into one
``output_dir`` regardless of path, so generating the equation file,
writing ``c.<name>`` (as ``fort.2`` -
:func:`bifpy.auto._parsing.write_constants_file`), compiling, linking,
and running there too means every step downstream (parsing,
``keep_output``, even a failed run's own "leave output in place for
inspection" contract) works completely unchanged, with no new code, no
matter which path produced the files. ``restart``'s own existing
restart-file-writing code (``fort.3``, dispatched on
``restart_point``'s own shape) was already exactly this kind of shared,
file-based groundwork, useful to the native path with no change at all
- confirmed by reading it, not assumed, when this path was built.

One file the native path writes that is easy to miss:
``bifpy_resolved_icu.txt`` (``bifpy.auto._worker.RESOLVED_ICU_FILENAME``)
- written by the ``ctypes`` path's own subprocess, read back by
``_process._apply_names`` regardless of path. ``_run_native`` writes it
too, in the same format, in the same place, since it already has the
resolved ``icu`` in hand for :data:`~bifpy.auto.AUTO_JACOBIAN`'s own
purposes anyway (see ``_process._resolve_icu`` - mirrors
``bifpy_capi.f90``'s own ``resolve_icu``/``NAMEIDX`` exactly, including
the built-in ``"PERIOD"`` name).

``gfortran`` requirement
------------------------------

Checked explicitly (``shutil.which("gfortran")``,
``_process._check_gfortran_available``) the moment ``transpile=True``
is requested, before any tracing work starts - deliberately not
configurable (no argument for a different compiler or path), matching
this project's own already-unconfigurable ``gfortran`` requirement for
its ordinary build (:doc:`package_layout`).

Packaging
--------------

An *installed* copy of bifpy (not just a repository checkout) needs
``native/main.o``/``lib/libbifpy.a``/``include/*.h`` bundled the same
way ``libbifpy.so`` already is, since ``bifpy.auto._process._native_build_paths``
resolves them relative to the installed package directory, mirroring
:func:`bifpy.auto._capi._library_path`'s own pattern. ``setup.py``'s
own ``BuildFortranLibrary`` runs ``make native`` (which already depends
on ``static``, so one invocation covers both new artifacts) alongside
the existing ``make shared``, and copies all three into ``_lib/``;
``pyproject.toml``'s own package-data table lists the matching globs.

Continue to :doc:`visualization_architecture` for how bifpy's own
plotting packages consume the results either execution path produces,
or skip ahead to :doc:`testing_conventions` for how both this
architecture and the interpreted one are verified.
