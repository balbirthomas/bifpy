# AGENTS.md

Durable, standing instructions for any agent (or contributor) working
in this repository. This file does not change from session to
session - for current status, the active roadmap, in-flight tasks and
known issues, see `docs/TODO.md` (a gitignored, session-local
notepad - read it too, but do not expect it to be present in a fresh
clone).

## Project

bifpy is a from-scratch Python interface to
[Auto-07p](https://github.com/auto-07p/auto-07p), continuation and
bifurcation analysis software for algebraic systems and ordinary
differential equations, implemented in Fortran. Auto-07p normally
requires a model to be written in Fortran or C; bifpy instead lets a
model be written as ordinary Python functions, using the same argument
conventions as Scipy, with results visualised via Matplotlib. bifpy
talks to Auto-07p's compiled Fortran routines directly through
Python's built-in `ctypes` module - no `f2py`, no `swig`, no other
third-party binding tool.

The project's documentation and API are meant to serve two audiences
at once: a student encountering numerical continuation and bifurcation
analysis for the first time (at the level of Strogatz's "Nonlinear
Dynamics and Chaos"), and a professional mathematician or research
scientist who already knows Auto-07p and wants full, unabridged access
to it. Design discussions should proceed one question at a time, with
plain, example-driven explanations - do not batch several open design
questions together.

## Design Principle: Fidelity to Real Auto-07p

`bifpy.auto` (the namespace, not necessarily any other part of bifpy -
a future higher-level Pythonic API, if one is ever built, is free to
make different tradeoffs) has two explicit, standing goals:

1. **Feature parity** - every capability real Auto-07p has should be
   reachable through `bifpy.auto`. A problem type, AUTO-constant, or
   restart mode Auto-07p supports but `bifpy.auto` does not yet expose
   is a gap to close, not a permanent limitation to design around.
2. **Compatibility** - wherever real Auto-07p and `bifpy.auto` both do
   something, they should do the *same* thing, including producing the
   same results (byte-for-byte behavioral fidelity, not a from-scratch
   reinterpretation) and following the same AUTO-constant conventions,
   so an existing Auto-07p user's own mental model and the manual
   itself transfer directly.

These two goals do not genuinely conflict - Auto-07p itself is one
coherent, non-contradictory system, so fully achieving both at once
(replicate every capability, exactly the way Auto-07p itself behaves)
is always the correct target, and is always at least in principle
possible. What looks like a conflict in a specific case is almost
always one goal being incompletely implemented, not evidence the two
are actually opposed - e.g. `bifpy.auto` requiring every HomCont
setting explicitly, with no equivalent to Auto-07p's own implicit
default for an omitted `c.*` file entry, is a feature-parity gap (a
real front-end feature Auto-07p's own `c.*`-file reader has that
bifpy's own settings-dict front end does not yet), whose fix would
improve compatibility too, not trade one goal for the other. When a
gap like this is found, look for the fix that advances both goals
together, rather than treating it as a choice between them.
Concretely:

- **Never modify Auto-07p's own vendored algorithms** (`auto/src/*.f90`).
  Only bifpy's own wrapping layer (`auto/capi/bifpy_capi.f90`,
  `src/bifpy/**/*.py`) is bifpy's to change.
- bifpy does not need to fix bugs in Auto-07p, and does not need to add
  features Auto-07p itself does not support. If real, installed
  Auto-07p produces a surprising, wrong-looking, or numerically
  delicate result, that is Auto-07p's own behavior to reproduce
  faithfully, not a defect for bifpy to work around or improve on.
- When something bifpy produces looks wrong, surprising, or incomplete
  compared to real Auto-07p, the default assumption should be "Auto-07p
  already does this, reached through a different code path than bifpy
  currently calls into" - trace Auto-07p's own real top-level dispatch
  (`auto/src/main.f90`'s `SELECT CASE(IPS)`, or the equivalent
  driver-selection logic for the problem type in question) before
  assuming a vendored file is missing code. A "missing" feature that
  already exists in real Auto-07p, reached differently, is a far more
  common root cause here than an actual gap in Auto-07p itself.
- **Cross-check surprising or hard-to-close-form-verify results
  against the real installed Auto-07p directly**, not just by reading
  source (see "Resources" below for how to invoke it). Building a
  minimal real demo and running it independently of bifpy has
  repeatedly settled "bifpy bug vs. genuine Auto-07p behavior"
  questions faster than continued source-reading, and has caught real
  bifpy-side bugs by showing the real installed Auto-07p does *not*
  reproduce a given crash/discrepancy.
- Every file under `examples/` meant to replicate a real Auto-07p demo
  is expected to produce the *same result* as that demo running under
  the actual installed Auto-07p - a concrete, checkable acceptance bar.
  **Matching the result is necessary but not sufficient: a faithful
  port also uses the same settings the real demo's own `c.*` file
  does**, not just settings that happen to converge to a numerically
  close answer. Concretely, if the real demo's own `c.*` file sets
  `JAC=1` (an analytic Jacobian), the ported example must supply one
  via `jac=`/`bcnd_jac=`/`icnd_jac=`/`fopt_jac=` too, transcribed from
  the real demo's own Fortran `DFDU`/`DFDP` - not substitute `jac=0`
  (finite differencing) for convenience, even where the two happen to
  agree to several significant figures. The same standard applies to
  every other `c.*` setting a port might otherwise be tempted to
  simplify or approximate rather than transcribe as-is. A deviation is
  only acceptable when the real setting genuinely cannot be
  replicated at all (not merely inconvenient to transcribe) - and even
  then must be disclosed explicitly and prominently in the ported
  example's own docstring, stating exactly what differs and why.
- **Verify claimed implementation difficulty against the actual code,
  not architectural intuition alone.** Before describing something as
  hard (a plumbing constraint, a design limitation, a missing
  capability), check what the relevant code already does - obstacles
  that seem architectural from intuition alone often turn out to be
  one real constraint and several non-issues once verified directly.
  The same discipline applies to bifpy's own architecture, not just to
  Auto-07p's.
- For the concrete rule deciding whether an AUTO-constant becomes a
  `bifpy.auto._capi.BifpySettings` struct field or its own separate
  `run`/`restart` keyword argument (and each field's own Auto-07p-
  matching default), see `BifpySettings`'s own class docstring - the
  policy's committed, permanent home.
- A named, first-class, separately-documented Auto-07p AUTO-constant
  should get its own same-named `bifpy.auto` parameter, even when it is
  mechanically redundant with an existing one (e.g. `UZSTOP` got its
  own `uzstop=` parameter even though it flattens into the exact same
  underlying arrays as `uzr`'s own negative-index convention). bifpy's
  goal is compatibility, not just feature parity - an existing Auto-07p
  user's own mental model, and the manual itself, should transfer
  directly, with no sign-convention or trick required. Implement the
  overlap in the implementation (concatenating flattened entries before
  a shared ctypes/Fortran boundary), not by omitting the parameter from
  the public API.
- **"Literal port compatibility" means matching AUTO-constant *values*,
  not the `run`/`restart` *call signature*.** Real Auto-07p's own
  Python front end (`python/auto/AUTOCommands.py`) is a generic,
  file-and-`**kw`-driven pair (`load`/`run`, the latter aliased
  `r`/`rn`) with no separate `restart` at all (restarting is just
  calling `run` again with a previous solution and `ISW`/`IRS` set) and
  no concept of an in-memory Python equation callable - `FUNC`/`STPNT`
  are always a compiled `.f90`/`.f`/`.c` file, never a Python function.
  bifpy's `run`/`restart` signature, and `func`/`stpnt`/`bcnd`/`icnd`/
  `fopt` as first-class Python callables, are bifpy's own deliberately
  different design - there is no equivalent to port from, and no
  requirement that a real Auto-07p Python call translate verbatim.
  What *should* translate near-verbatim is the value of an individual
  AUTO-constant: `uzr={1: 2.5, 4: [0.0, 1.0]}`, `stop=['HB3']`, and
  most `settings` keys are already written to accept the same value a
  real `c.*` file would (`c.*` files are themselves Python dict-literal
  syntax). Within that constraint, still design `bifpy.auto`'s own API
  to stay as close to Auto-07p as the differing calling convention
  allows, and use a concrete, checkable test of this while designing
  or reviewing any part of the API: can a real Auto-07p demo's own
  `c.*` settings be translated into a `bifpy.auto` call with minimal
  effort (see `examples/auto/`'s own "direct port" examples, each
  cross-checked digit-for-digit against the real demo)? A real gap
  remains here worth being aware of: real Auto-07p demos often address
  parameters/state by name (`unames`/`parnames` in `c.*`, e.g.
  `ICP=['beta']`), which bifpy cannot do at all yet - see `docs/TODO.md`
  Task #98.

## Repository Layout

- `src/bifpy/` - the Python package.
  - `results.py` - the public, backend-agnostic result dataclasses
    (`SolutionPoint`, `SolutionBranch`, `PointType`, ...) - the
    dynamical-systems-theory vocabulary this project uses, kept at the
    package root rather than under `auto/` since it is not intrinsically
    Auto-07p-specific.
  - `auto/` - `bifpy.auto`: the full-access, Auto-07p-flavoured public
    API (`__init__.py`, a deliberately thin, curated re-export facade),
    plus its own private implementation modules: `_capi.py` (low-level
    ctypes struct/callback bindings, mirroring the C/Fortran boundary
    field-for-field), `_worker.py` (the code that actually drives
    Auto-07p inside a subprocess), `_process.py` (subprocess
    orchestration/dispatch - the two public entry points,
    `run`/`restart`, are defined here and
    re-exported through `__init__.py`), `_parsing.py` (Auto-07p's own
    file formats - `fort.7`/`fort.8`/`fort.9` parsing, restart-file
    writing), and `_lib/` (the compiled shared library, gitignored -
    see "Building" below). These four modules keep their leading
    underscore deliberately: they are not meant to be imported directly
    by a model author, only through `bifpy.auto`'s own facade.
- `auto/` (repository root) - the vendored Auto-07p Fortran engine
  (`src/`, `include/`, `depends/` - never modify), plus `capi/`, the
  `bind(c)` shim written for this project (`bifpy_capi.f90`) that gives
  bifpy's ctypes layer a C-ABI-safe entry point into it. `auto/update`
  refreshes the vendored code from an upstream auto-07p clone (see
  `auto/README.md` for the full mechanism, and
  `docs/reference/vendoring.rst` for the Sphinx-rendered version). A
  Makefile builds the shared library (`make -C auto shared`). A few
  private symbols a vendored file keeps out of its own module's
  `PUBLIC` list (or exposes only through an internal `SELECT CASE`
  rather than one named table) had to be hand-transcribed into bifpy's
  own code instead of imported - `tests/test_vendor_code_consistency.py`
  compares each such copy against the vendored file's own current
  source text, so a future `auto/update` that changes one is caught
  immediately rather than silently going stale.
  `tests/test_vendor_update_mechanism.py` separately checks the
  vendoring mechanism itself (every manifest entry exists, every
  vendored directory's tracked files are all covered by the manifest,
  every local patch is currently applied), entirely offline.
- `tests/` - the regression suite. Generally one file per problem-type-
  and-feature combination, each with its own from-scratch closed-form
  model or a real-Auto-07p-cross-checked one, not a thin wrapper.
- `examples/` - one Python file per ported real Auto-07p demo (see
  `examples/auto/README.md` for the demo-correspondence table).
- `docs/` - documentation sources. `docs/TODO.md` (gitignored) is the
  session hand-off notepad - current status, roadmap, standing
  practices duplicated for quick local reference, and pending
  tasks/known issues - read it at the start of a session for what is
  currently in flight.

## Building

```
pip install -e .
```

compiles the vendored Fortran engine (via `auto/Makefile`) and installs
bifpy in editable mode. Requires `gfortran` and **GNU Make**
specifically on every platform - `auto/Makefile` relies on several
GNU-only extensions, so a POSIX/BSD `make` will not work. This is not
an extra install in practice: it is Linux's own default `make`, what
Xcode's Command Line Tools install on macOS, and what a MinGW/MSYS2
install provides on Windows alongside `gfortran` itself.

**After any change to Fortran source under `auto/`, always run**
`make -C auto shared && cp auto/lib/libbifpy.so src/bifpy/auto/_lib/libbifpy.so`
**before testing.** The Python side loads `src/bifpy/auto/_lib/libbifpy.so`,
a separate copy of `auto/lib/libbifpy.so`, not a symlink -
`make -C auto shared` alone silently leaves Python running against a
stale library. This has caused real, hours-long debugging detours
before (chasing a phantom Fortran bug that was actually just a stale
`.so`) - check this first whenever a Fortran-side change doesn't seem
to take effect.

## Resources for Cross-Checking

- The upstream Auto-07p GitHub repository, cloned locally, is the
  reference for what features/behavior exist and how to use them (its
  LaTeX manual source, `doc/auto.tex`, and real demo Fortran source,
  `demos/<name>/<name>.f90`) - prefer these over PDF-extracting the
  manual, which has at least once silently dropped a minus sign. This
  clone must never be modified.
- The real, upstream Auto-07p is *also* installed on a Debian
  development system via the `auto-07p` Debian package, independent of
  the git clone above - invoke it as
  `AUTO_DIR=/usr/lib/auto-07p /usr/bin/auto some_script.auto` from a
  directory with the model's own `<name>.f90` and a `c.<name>`
  constants file (see `/usr/lib/auto-07p/demos/*/` for real examples).
  This installed package is the reference for *whether bifpy
  reproduces* real Auto-07p's behavior - the primary tool for
  cross-checking any bifpy result that looks surprising or has no
  tractable closed form.
- A `.venv` normally exists at the project root
  (`source .venv/bin/activate`) with Python, Numpy, Scipy and
  Matplotlib installed.

## API Requirements

- Interface with the compiled Fortran engine using only Python's own
  standard library (`ctypes`) - no `f2py`, `swig`, or other third-party
  binding tool.
- It should be possible to use `bifpy.auto` to run any type of
  simulation Auto-07p itself can run, and obtain the same results - not
  just every top-level problem type (`IPS` value), but every mode and
  setting Auto-07p supports within each (`ISW`/`ISP`/`ISTART`, restart
  vs. fresh runs, locus continuation, branch-switching, `dat`-file
  starting data, and so on, in every combination Auto-07p itself
  allows). Coverage of the top-level `IPS` values alone is a useful
  checkpoint, not the actual bar - a problem type with a working basic
  dispatch can still be missing features a real Auto-07p user would
  expect, and gaps here are consistently found by attempting a specific
  real demo or feature, not by a-priori enumeration - see
  `docs/TODO.md` for what remains unverified.
- Models are ordinary Python functions using Scipy-compatible argument
  conventions, not Fortran/C source.
- Every function should always return the same type - avoid a function
  that sometimes returns `None` and sometimes a list; use an empty list
  instead of `None` for a "nothing here" result, and apply the
  equivalent convention elsewhere.
- Regression tests should only exercise the public, documented
  `bifpy`/`bifpy.auto` API and its documented behaviour, not internal
  implementation details (see "Testing Conventions" below for the
  narrow, explicitly-documented exceptions).
- A Sphinx/reStructuredText user manual, catering to both a learning
  student and an expert already familiar with Auto-07p, is a project
  goal (not yet built) - see `docs/TODO.md`'s Roadmap for status.
- Debian packaging (a `debian/` folder, targeting Trixie, building both
  a Python package and a documentation package) is a project goal (not
  yet built).

## Coding Style

- Public-facing Python code should be highly readable: rich explanatory
  docstrings and comments, and meaningful, spelled-out names rather
  than cryptic abbreviations (e.g. `continuation_parameter_index` over
  `icp`, `solution_branch` over `sb`).
- **Exception, by design:** the low-level ctypes layer
  (`bifpy.auto._capi`, `bifpy.auto._worker`) deliberately mirrors
  Fortran's own short names (`ndim`, `icp`, `par`, ...) field-for-field
  against `auto/capi/bifpy_capi.f90` and `auto/src/user_c.f90`, for
  direct traceability against the C/Fortran boundary. That mirroring is
  intentional and should stay as-is, but should be well-commented
  explaining why the short names match Fortran rather than following
  the readable-naming convention.
- Python type annotations may be used where they genuinely help (e.g.
  dataclass field declarations) - use judgement rather than annotating
  everything by default.
- Ground naming for any Dynamical-Systems-Theory/continuation/
  bifurcation-analysis concept in the wider field's own literature (a
  Strogatz-level dynamical-systems-theory text, and a bridging
  reference such as Kuznetsov's "Elements of Applied Bifurcation
  Theory"), not just whatever short-hand Auto-07p's own Fortran code
  happens to use. Where a concept has multiple names in different parts
  of the field (a "fold" in the numerical-continuation tradition is a
  "saddle-node" in the dynamical-systems-theory tradition;
  "period-doubling" is also "flip"; "torus" is also, and more commonly
  in papers, "Neimark-Sacker"; "generalized Hopf" is also "Bautin";
  "zero-Hopf" is also "fold-Hopf"), cross-reference the alternate
  name(s) in the docstring rather than silently picking one.
- bifpy's own file-format parsers and similar low-level code are
  written from scratch, not adapted from Auto-07p's own Python front-end
  (`python/auto/parseB.py`, `parseS.py`, etc.) - both because that code
  uses cryptic names and old Python-2/3-compatibility-shim style not in
  keeping with this project's own style, and because it is
  GPL-licensed, while the core Fortran engine bifpy binds against is
  BSD-3-clause licensed (confirmed from the installed `auto-07p` Debian
  package's own `debian/copyright`) - a second, independent reason to
  keep bifpy's own implementation of that logic separate.

## Documentation Guidelines

bifpy's docstrings are used to build Sphinx reference documentation and
must follow Sphinx's own native reStructuredText conventions - **not**
NumPy-style or Google-style docstrings common elsewhere in the
scientific Python ecosystem.

- Both public and private API surface should be completely and
  extensively documented with docstrings and code comments.
- Every module docstring should explain the module's purpose, its
  classes/objects, and how to use them, with simple Python examples
  where useful.
- Every class docstring should explain the class's functionality, give
  an overview of its public API, and show simple usage examples.
- Every function or method, public or private, should have a complete
  docstring: the computation it performs, the meaning/constraints of
  each argument, the structure and guarantees of its return value, and
  how to use it - followed by a `:param:`/`:type:`/`:return:`/`:rtype:`/
  `:raises:` field list as a quick reference.
- Code comments should explain what a maintainer needs to know that
  isn't obvious from the code itself.
- **Docstrings and comments must not be a historical narrative, and
  must not cite the tool, method, or process used to arrive at a fact**
  (gdb, valgrind, cross-checking against a reference implementation, a
  code review, task numbers, dates) - state the resulting fact
  directly, describing the code as it exists, not how it came to be
  that way. If historical context matters, rephrase it as a
  consequence for the current reader (why it matters, what would go
  wrong otherwise), not as a discovery narrative. For example: not "the
  code was changed after a valgrind session found a leak," but "this
  line prevents a memory leak that would occur because ...".
- Docstrings and code must not reference `docs/TODO.md` or other
  temporary working documents - copy any genuinely useful information
  from those documents into the actual docstring or comment instead.
- All docstrings and comments must be kept consistent with the current
  state of the code and API at all times.
- Docstrings should help build the right mental model of the API.
  Where useful, reference authoritative third-party sources (Wikipedia,
  journal articles, textbooks) for domain concepts, and include LaTeX
  equations or figures (preferably SVG) - keeping in mind these only
  render in the Sphinx-built HTML, so the plain-text docstring must
  still stand on its own without them. Any generated image/figure
  files belong in their own dedicated folder (e.g. `images/` or
  `figures/`), not scattered alongside source files - any tool already
  available on the development system may be used to generate them.
- Since `bifpy.auto` is a Python API for Auto-07p, parts of the
  Auto-07p manual may be reused in its docstrings where appropriate
  (reference documentation, not a user manual). `doc/auto.tex` is
  BSD-3-clause licensed (confirmed from the installed `auto-07p` Debian
  package's own `debian/copyright`, the authoritative source since the
  upstream git clone has no separate `LICENSE` file) - compatible with
  this reuse, though bifpy's own eventual `debian/copyright` will need
  its own entry crediting it.

## Testing Conventions

- **Tests and examples must only use the public `bifpy`/`bifpy.auto`
  API** - never import `bifpy.auto._capi`, `bifpy.auto._process`,
  `bifpy.auto._worker` or `bifpy.auto._parsing` directly. Exactly three
  test files are an intentional, documented exception (see each file's
  own docstring for why): `tests/test_import.py` (a packaging/build
  sanity check with no public-facing behaviour to speak of),
  `tests/test_multiprocessing_context.py` (fork vs. spawn is genuinely
  unobservable through the public API alone, so forcing the untaken
  branch requires monkeypatching the private selection function
  directly), and `tests/test_vendor_code_consistency.py` (compares a
  private module's hand-transcribed copy of a vendored Fortran table
  against that table's own current source text - see "Repository
  Layout" above and `docs/reference/vendoring.rst` for why such copies
  exist at all). Any new test needing a similar exception should be
  documented in that file's own docstring, not silently added.
- **No dedicated test file for a small, additive, low-risk change**
  (e.g. a new optional keyword argument guarding an already-tested code
  path) - extend an existing, closely-related test instead, or skip new
  coverage entirely if existing tests already exercise the underlying
  mechanism. This is specifically about incidental Python-level
  plumbing; anything that touches Auto-07p's own numerics still gets
  full verification.
- Verify new problem-type or numerical work against a closed form, or
  against the real installed Auto-07p, digit-for-digit where possible -
  not just "does it run."

## Debugging Crashes

- For crashes inside vendored Auto-07p code or ctypes callbacks, use
  gdb for an initial backtrace, but don't trust a delayed-crash
  location literally. A gdb backtrace shows where a crash was
  *detected*, not necessarily where the bug is - silent memory
  corruption (an out-of-bounds write that doesn't immediately fault)
  can crash much later, in innocent, unrelated code (e.g. CPython's own
  shutdown-time garbage collection). If the backtrace's location
  doesn't causally connect to the code just run, suspect a delayed
  symptom and re-run the same reproduction under
  `valgrind --track-origins=yes` instead - slower, but pinpoints the
  actual corrupting write directly. For a reproduction spanning several
  `multiprocessing`/`ctx.Process` stages, isolate the specific stage
  under suspicion first (e.g. call `bifpy.auto._worker.restart` directly
  against an already-written `fort.3`, bypassing earlier, unsuspected
  stages) before running under valgrind, since instrumentation overhead
  makes a multi-subprocess reproduction impractically slow otherwise.
- `gc.disable()` is called at the start of both `bifpy.auto._worker.run()`
  and `restart()` - fixes a real CPython GC-reentrancy crash when a
  ctypes callback executes many Fortran stack frames deep, very
  densely. Safe: both functions only ever run inside a short-lived
  subprocess dedicated to one Auto-07p run. Don't remove this.
- **Never build a numpy view (or any other ctypes derived-type
  instance) from a ctypes callback's own pointer argument via
  `ctypes.cast(pointer, derived_type).contents`** - this is exactly
  what `np.ctypeslib.as_array(pointer, shape=...)` does internally
  when given a `ctypes.POINTER` instance. Dereferencing a pointer
  *received as a callback argument* this way sets up a ctypes-internal
  keep-alive reference cycle between the new derived object and the
  source pointer, on every single call. With `gc.disable()` above
  active for the whole subprocess, that cycle is never reclaimed until
  the subprocess exits - invisible for a demo needing thousands to low
  millions of calls (a few tens of MB at most), but a real, confirmed
  ~1KB-per-call leak that exhausted memory and swap for
  `examples/auto/plant_bursting_nerve_cell_continuation.py`'s own
  ~100 million calls (`ntst=150`, thousands of continuation steps,
  finite-differenced Jacobians). Every `FUNC_C`/`STPNT_C`/`PVLS_C`/
  `BCND_C`/`ICND_C`/`FOPT_C` pointer argument (`bifpy.auto._capi`) is
  declared `ctypes.c_void_p` specifically so ctypes hands the
  trampoline a plain `int` address rather than a `POINTER` instance;
  `bifpy.auto._worker`'s own `_as_array`/`_as_fortran_matrix` build the
  numpy view from that raw address via `ctypes.Array.from_address`
  instead - the same zero-copy, writes-visible-to-Fortran semantics,
  with nothing for a cycle to form around. Any new trampoline, or any
  other code that touches a callback's own pointer argument, must
  follow this same pattern - never reintroduce
  `np.ctypeslib.as_array(pointer, shape=...)` (or an equivalent
  `ctypes.cast(...).contents`) on a pointer that came from inside a
  callback. This is specific to pointers *received* as callback
  arguments: casting a raw address to build an *outgoing* call
  argument (for example `bifpy.auto._worker.PvlsExtras.getp`'s own
  `ctypes.cast(address, ctypes.POINTER(ctypes.c_double))` before
  calling `getp_c`) does not create this cycle and is fine.

## Git Commits

- No personal references to the user in commit messages.
- No `Co-Authored-By: Claude` trailer on any commit.

## Recipe: Adding a New AUTO-constant/Setting to `bifpy.auto`

**First, decide where the new setting lives: a `settings` dict key, or
its own dedicated keyword argument on `run`/`restart`?** The answer
depends only on the shape of the value being added - never on whether
it happens to have a convenient default - checked against every field
that exists today and followed with zero exceptions:

- **A single, fixed-size scalar** (an int or a double, e.g. `npar`,
  `nmx`, `mxbf`) is *always* a `settings` dict key - step 1 below.
- **Variable-length data** (a dict or list of unknown size, e.g. `uzr`,
  `stop`, `uzstop`, `thl`, `thu`, `ifixed`, `ipsi`, `icu`) or **an
  actual Python callable** (`func`, `stpnt`, `bcnd`, `icnd`, `fopt`,
  `pvls`, the `*_jac` callbacks) is *always* its own dedicated
  parameter - it cannot physically be a fixed-size struct field at all.

Do not pull a plain scalar out of `settings` into its own parameter
just because it happens to have a sensible default (a real, rejected
proposal for `mxbf`) - that parameter would not actually live inside
the `settings` dict a caller passes, which is a caller-visible
inconsistency, not a convenience. If the ergonomics of a large
`settings` dict (many fields, no enforced validation of missing ones)
ever need improving, that is a separate, deliberate API-design
decision to make explicitly (see `docs/TODO.md`'s open task on this),
not something to solve ad hoc by exempting one field at a time.

1. Add the field to `bifpy_settings` (the Fortran `bind(c)` type,
   `auto/capi/bifpy_capi.f90`) and the matching `BifpySettings` ctypes
   struct (`src/bifpy/auto/_capi.py`) - same name, same order, ints
   before doubles (matching the existing struct's own convention).
2. Wire the Fortran side: read the new field in `bifpy_run`/
   `bifpy_restart` and set whatever `AUTO_CONSTANTS`/`AUTOPARAMETERS`
   field it actually controls, *after* `init_constants_module`/
   `build_autoparameters` (so any auto-widening those already do has
   already happened) but before the driver dispatch.
3. Rebuild and copy the shared library (see "Building" above).
4. Thread a matching Python parameter through `bifpy.auto._worker.run`/
   `restart` and `bifpy.auto._process.run`/
   `restart`, with a docstring explaining the
   AUTO-constant's own real meaning (cite the manual section and, where
   relevant, the exact vendored subroutine that reads it).
5. Verify against a real Auto-07p demo that actually exercises the new
   setting (search demo constants files directly, e.g.
   `grep -rn 'SETTING=' /usr/lib/auto-07p/demos/*/c.*`) or a closed form
   if the setting's effect is exact/analytic - cross-check bifpy's own
   output digit-for-digit against the real installed Auto-07p wherever
   possible, not just "does it run."
6. Watch for circular auto-widening: if the new setting interacts with
   something bifpy already auto-widens (e.g. `npar`, widened to
   `max(maxval(icu), settings["npar"])` in `build_autoparameters`) and
   Auto-07p's own internal index arithmetic for the new feature depends
   on that same field, a caller-computed index can silently go stale
   once bifpy's own widening runs - this exact bug pattern has already
   bitten this project once (`ISW=3`'s own auto-appended "b" parameter
   for a generic branch-point-of-BVP locus) and cost a `valgrind`
   session to find.
7. Before assuming the new setting's effect is confined to one problem
   type (e.g. by which vendored source file reads the underlying
   `AUTO_CONSTANTS`/`AUTOPARAMETERS` field), check every call site of
   the driver that reads it, not just the manual's own prose
   description - `MXBF`'s own "effective for algebraic problems only"
   phrasing turned out to also cover maps, time integration,
   optimization, and parabolic waves, since all of them call the same
   shared `AUTOAE` driver that reads it. A settings-dict field change
   scoped too narrowly (e.g. only updating some existing settings-dict-
   building test/example files) can pass its own targeted tests while
   still failing others - run the full test suite, not just the files
   believed relevant, before concluding the scope is right.
