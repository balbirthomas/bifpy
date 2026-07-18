# capi

This directory holds Fortran source written for this project, as
opposed to `../src`, `../include` and `../depends`, which are vendored
unmodified from the upstream [auto-07p](https://github.com/auto-07p/auto-07p)
project and refreshed by `../update`.

`../update` only ever writes to files listed in `../vendor-manifest.txt`,
which never includes anything under `capi/`, so nothing here is ever
at risk of being overwritten by an upstream sync. See `../README.md`
for the full vendoring mechanism.

This directory holds the `bind(c)` shim that builds an
`AUTOPARAMETERS` structure from plain C-compatible arguments and
dispatches to Auto-07p's driver routines, giving the Python `ctypes`
layer (in `bifpy`) a clean, C-ABI-safe entry point into the Fortran
continuation and bifurcation analysis code.
