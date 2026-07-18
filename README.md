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
- `fortran/` - the vendored Auto-07p Fortran engine (`src/`, `include/`,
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

compiles the vendored Fortran engine (via `fortran/Makefile`) and
installs bifpy in editable mode.
