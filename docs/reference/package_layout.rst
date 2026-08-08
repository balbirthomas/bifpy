Package Layout
================

.. code-block:: text

   bifpy/
   ├── src/bifpy/            The Python package.
   │   ├── results.py        Backend-agnostic result dataclasses.
   │   ├── auto/              bifpy.auto - the Auto-07p-flavoured API.
   │   │   ├── __init__.py    Thin, curated public re-export facade.
   │   │   ├── _capi.py       ctypes struct/callback bindings.
   │   │   ├── _worker.py     Drives Auto-07p inside a subprocess.
   │   │   ├── _process.py    Subprocess orchestration; run/restart.
   │   │   ├── _parsing.py    fort.7/8/9 parsing, restart-file writing.
   │   │   └── _lib/          Compiled shared library (gitignored).
   │   ├── diagrams/           bifpy.diagrams - static matplotlib plots.
   │   └── views/               bifpy.views - interactive PyVista viewer.
   ├── auto/                  Vendored Auto-07p Fortran engine.
   │   ├── src/, include/, depends/    Upstream sources - never modify.
   │   ├── capi/bifpy_capi.f90         bind(c) shim bifpy calls into.
   │   └── update                       Refreshes vendored code.
   ├── tests/                 Regression suite.
   ├── examples/auto/         One script per ported real Auto-07p demo.
   └── docs/                  This manual's own sources.

``src/bifpy``
------------------

:mod:`bifpy.results` holds the public, backend-agnostic result
dataclasses (:class:`~bifpy.results.SolutionPoint`,
:class:`~bifpy.results.SolutionBranch`,
:class:`~bifpy.results.PointType`, ...) - kept at the package root
rather than under :mod:`bifpy.auto`, since this vocabulary (a point, a
branch, a bifurcation) is dynamical-systems-theory terminology, not
intrinsically Auto-07p-specific, even though today Auto-07p is the
only backend that produces it.

:mod:`bifpy.auto` is the full-access, Auto-07p-flavoured public API:
``__init__.py`` is a deliberately thin, curated re-export facade (see
:doc:`../api/auto` for its complete contents), backed by four private
implementation modules that keep their leading underscore
deliberately - they are not meant to be imported directly by a model
author, only through :mod:`bifpy.auto`'s own facade (see
:doc:`testing_conventions` for how this is enforced). See
:doc:`worker_architecture` for how these four fit together:

- ``_capi.py`` - low-level ctypes struct/callback bindings, mirroring
  the C/Fortran boundary field-for-field.
- ``_worker.py`` - the code that actually drives Auto-07p, run only
  inside the dedicated subprocess ``_process.py`` starts.
- ``_process.py`` - subprocess orchestration and dispatch; defines
  :func:`~bifpy.auto.run`/:func:`~bifpy.auto.restart` themselves.
- ``_parsing.py`` - Auto-07p's own file formats (``fort.7``/``fort.8``/
  ``fort.9`` parsing, restart-file writing), written from scratch
  rather than adapted from Auto-07p's own Python front-end (which is
  GPL-licensed, unlike the BSD-3-Clause core Fortran engine bifpy
  binds against - see :doc:`../preface`).
- ``_lib/`` holds the compiled shared library itself (``.so``/
  ``.dylib``/``.dll`` depending on platform) - gitignored, rebuilt by
  the build step below.

:mod:`bifpy.diagrams` and :mod:`bifpy.views` are bifpy's two
visualization packages (:doc:`../guide/visualization`) - independent
of each other and of :mod:`bifpy.auto`'s own internals, consuming only
the public :mod:`bifpy.results` data model.

``auto/`` (repository root)
--------------------------------

The vendored Auto-07p Fortran engine itself (``src/``, ``include/``,
``depends/``) - never modified directly; ``auto/update`` refreshes it
from an upstream Auto-07p clone. ``auto/capi/bifpy_capi.f90`` is the
one piece of Fortran this project itself owns: a ``bind(c)`` shim
giving bifpy's ctypes layer a C-ABI-safe entry point into the vendored
engine, without modifying that engine's own source. A ``Makefile``
builds the shared library (``make -C auto shared``).

Building
------------

.. code-block:: console

   $ pip install -e .

compiles the vendored Fortran engine (via ``auto/Makefile``) and
installs bifpy in editable mode. Requires ``gfortran`` and **GNU
Make** specifically, on every platform - ``auto/Makefile`` relies on
several GNU-only extensions.

.. warning::

   After any change to Fortran source under ``auto/``, always run

   .. code-block:: console

      $ make -C auto shared && cp auto/lib/libbifpy.so src/bifpy/auto/_lib/libbifpy.so

   before testing. The Python side loads ``src/bifpy/auto/_lib/libbifpy.so``,
   a separate copy of ``auto/lib/libbifpy.so``, *not* a symlink -
   running ``make -C auto shared`` alone silently leaves Python
   running against a stale library, which can look exactly like a
   Fortran-side bug that was never actually fixed.

``tests/`` and ``examples/``
----------------------------------

``tests/`` is the regression suite - generally one file per
problem-type-and-feature combination, each with its own from-scratch
closed-form model or a real-Auto-07p-cross-checked one, not a thin
wrapper (:doc:`testing_conventions`). ``examples/auto/`` has one
Python file per ported real Auto-07p demo - see
``examples/auto/README.md`` for the complete demo-correspondence
table, and :doc:`../guide/demos` for a topic-organized map into it.

Cross-checking against real Auto-07p
------------------------------------------

Two independent copies of real Auto-07p are useful while developing:

- An upstream Auto-07p GitHub clone (never modified) - the reference
  for what features/behavior exist and how to use them: its LaTeX
  manual source (``doc/auto.tex``, this manual's own source for much
  of :doc:`../guide/index`) and real demo Fortran source
  (``demos/<name>/<name>.f90``).
- A real, separately installed Auto-07p (for example, the Debian
  ``auto-07p`` package) - the reference for *whether bifpy reproduces*
  real Auto-07p's own behavior, the primary tool for cross-checking
  any result that looks surprising or has no tractable closed form.
  Invoke it directly (``auto some_script.auto``) from a directory with
  the model's own ``<name>.f90`` and a ``c.<name>`` constants file.

.. warning::

   When porting a value out of a real demo's own Fortran source into a
   Python model (:doc:`../guide/demos`, ``examples/auto/``), an
   unsuffixed decimal literal (``PAR(3) = 1.55``, no ``D0`` suffix) is
   evaluated by ``gfortran`` as 32-bit ``REAL`` *before* ever being
   stored in a ``DOUBLE PRECISION`` array - regardless of how many
   digits are written, silently rounding any value not exactly
   representable in binary (``1.55``, ``0.04``, ...) to single-
   precision accuracy first. A plain Python float literal at the same
   value is genuine double precision, and the resulting port will
   quietly diverge from the real demo starting around the 7th-8th
   significant digit - large enough to fail a close cross-check, small
   enough to look like ordinary numerical noise rather than a wrong
   transcription. Reproduce the real literal's own rounding explicitly
   with ``float(numpy.float32(x))`` at every such value, not a bare
   Python literal.

Continue to :doc:`vendoring` for how the Auto-07p engine under
``auto/`` gets there in the first place, or skip ahead to
:doc:`worker_architecture` for how :mod:`bifpy.auto`'s own internal
modules actually drive it.
