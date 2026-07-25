"""Regression tests confirming the project skeleton is wired up
correctly: the bifpy package imports, and the vendored Auto-07p engine
was compiled and bundled as package data where bifpy expects it.

Deliberately imports bifpy.auto._capi directly, not bifpy.auto - this
project's tests otherwise use only the public bifpy/bifpy.auto API.
This test is a packaging/build sanity check (did the compiled Fortran
library actually get bundled where bifpy expects it, before anything
tries to load it), not a check of any documented model-analysis
behaviour - bifpy.auto has no reason to expose the library's own file
path or its raw ctypes symbol table, since no model author ever needs
either directly.
"""

import ctypes

from bifpy.auto import _capi
import bifpy


def test_package_imports():
    assert bifpy.__doc__


def test_fortran_library_is_bundled_and_loadable():
    library_path = _capi._library_path()
    assert library_path.exists()

    library = ctypes.CDLL(str(library_path))
    # "user" is the bind(c) struct (defined in auto/src/user_c.f90)
    # holding the model callback function pointers. bifpy sets its
    # fields to register Python functions as an Auto-07p model.
    # Looking it up here confirms this hook survived the build.
    ctypes.c_void_p.in_dll(library, "user")


def test_bifpysettings_fields_are_all_plain_scalars():
    """Enforces the struct half of BifpySettings's own struct-vs-
    keyword-argument policy (see its own class docstring): every field
    of this struct must be a plain ctypes scalar (c_int/c_double), never
    an array or pointer type - anything variable-length belongs on
    bifpy.auto.run/restart as its own keyword argument instead, not as
    a BifpySettings field. Catches a future accidental violation
    mechanically, the same way the rest of this file catches a broken
    build mechanically rather than relying on someone remembering to
    check.
    """
    for name, ctype in _capi.BifpySettings._fields_:
        assert ctype in (ctypes.c_int, ctypes.c_double), (
            f"BifpySettings.{name} is {ctype!r}, not a plain scalar - "
            "variable-length AUTO-constants belong on run()/restart() "
            "as their own keyword argument, not as a struct field."
        )
