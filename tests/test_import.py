"""Regression tests confirming the project skeleton is wired up
correctly: the bifpy package imports, and the vendored Auto-07p engine
was compiled and bundled as package data where bifpy expects it.
"""

import ctypes
import pathlib

import bifpy


def test_package_imports():
    assert bifpy.__doc__


def test_fortran_library_is_bundled_and_loadable():
    library_path = pathlib.Path(bifpy.__file__).parent / "_lib" / "libbifpy.so"
    assert library_path.exists()

    library = ctypes.CDLL(str(library_path))
    # "user" is the bind(c) struct (defined in fortran/src/user_c.f90)
    # holding the model callback function pointers. bifpy sets its
    # fields to register Python functions as an Auto-07p model.
    # Looking it up here confirms this hook survived the build.
    ctypes.c_void_p.in_dll(library, "user")
