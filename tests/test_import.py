"""Regression tests confirming the project skeleton is wired up
correctly: the bifpy package imports, and the vendored Auto-07p engine
was compiled and bundled as package data where bifpy expects it.

Deliberately imports bifpy._capi directly, not bifpy.auto - one of two
intentional exceptions to this project's own standing practice that
tests use only the public bifpy/bifpy.auto API (see docs/TODO.md's
Guidelines section). This test is a packaging/build sanity check (did
the compiled Fortran library actually get bundled where bifpy expects
it, before anything tries to load it), not a check of any documented
model-analysis behaviour - bifpy.auto has no reason to expose the
library's own file path or its raw ctypes symbol table, since no
model author ever needs either directly.
"""

import ctypes

from bifpy import _capi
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
