<img src="docs/_static/images/logo.svg" alt="bifpy" width="200">

# bifpy

bifpy is a Python interface to [Auto-07p](https://github.com/auto-07p/auto-07p),
continuation and bifurcation software for ordinary differential
equations. Given an algebraic system f(u, p) = 0, or a system of
ordinary differential equations u'(t) = f(u(t), p), subject to one or
more free parameters p, Auto-07p follows ("continues") families of
solutions as a parameter is varied, and locates and classifies the
bifurcation points encountered along the way (folds, branch points,
Hopf bifurcations, period doublings, and so on). The same boundary
value algorithms used for ODEs also let Auto-07p analyse periodic and
connecting (homoclinic/heteroclinic) orbits, and certain stationary
and travelling wave solutions of parabolic partial differential
equations.

Auto-07p itself is implemented in Fortran and normally expects models
to be written in Fortran or C. bifpy instead lets a model be written
as ordinary Python functions, using the same argument conventions as
Scipy, and visualised with Matplotlib. bifpy talks to Auto-07p's
Fortran routines directly through Python's built-in `ctypes` module,
with no generated wrapper code and no third party binding tool.

This project is under active development and not yet ready for use.

## Repository layout

- `src/bifpy/` - the Python package.
- `auto/` - the vendored Auto-07p Fortran engine (`src/`, `include/`,
  `depends/`), plus `capi/`, the `bind(c)` shim written for this
  project that gives bifpy's `ctypes` layer a C-ABI-safe entry point
  into it. `update` refreshes the vendored code from an upstream
  auto-07p clone.
- `tests/` - the regression test suite.
- `docs/` - documentation sources.

## Building

```
pip install -e .
```

compiles the vendored Fortran engine (via `auto/Makefile`) and
installs bifpy in editable mode. Building requires `gfortran` (GNU
Fortran) and **GNU Make** specifically on every platform -
`auto/Makefile` relies on several GNU-only extensions (see its own
header comment), so a POSIX/BSD `make` will not work. This is not an
extra install in practice: it is Linux's own default `make`, it is
what Xcode's Command Line Tools install as `/usr/bin/make` on macOS,
and it is what a MinGW/MSYS2 install provides on Windows alongside
`gfortran` itself (MSVC cannot compile Fortran, so a MinGW-family
toolchain is required there regardless).

## Platform support

bifpy runs every Auto-07p continuation in a dedicated subprocess (see
`bifpy.auto._process`'s own module docstring for why, and for the full
platform rationale summarised here). How that subprocess is started
differs by platform:

- **Linux** (bifpy's primary development platform): a model's
  callbacks (`func`, `stpnt`, `pvls`, `bcnd`, `icnd`, `fopt`) may be
  any Python callable - a plain function, a lambda, a closure, or a
  function defined directly in a Jupyter notebook cell.
- **macOS and Windows**: each callback must instead be a plain,
  top-level function defined in an importable module - not a lambda,
  not a closure, and not a function defined directly in a notebook
  cell (define it in a separate `.py` module and import it instead).
  Windows has no alternative here (there is no `fork()` on Windows at
  all); macOS could use `fork()` too, but doesn't, matching Python's
  own default start method there since 3.8.

The macOS and Windows code paths have not yet been exercised on real
macOS/Windows machines - only on Linux, by forcing the same
"spawn"-based mechanism those platforms use (see
`tests/test_multiprocessing_context.py`). Testing on those platforms
directly is deferred.
