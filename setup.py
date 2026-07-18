"""Custom build step for bifpy.

bifpy talks to Auto-07p through ctypes rather than through a compiled
Python extension module, so there is no ``Extension`` for setuptools to
build in the usual way. Instead, this file adds one custom build step,
``BuildFortranLibrary``, which compiles the vendored Fortran engine in
fortran/ into a shared library and copies it into the bifpy package
before the normal setuptools build runs, so that it is picked up as
package data (see the ``[tool.setuptools.package-data]`` table in
pyproject.toml).

All other project metadata (name, version, dependencies, ...) is
declared in pyproject.toml; this file exists only for this one piece
of custom build logic, which pyproject.toml alone cannot express.
"""

import pathlib
import shutil
import subprocess

import setuptools
from setuptools.command.build_py import build_py

PROJECT_ROOT = pathlib.Path(__file__).parent.resolve()
FORTRAN_DIR = PROJECT_ROOT / "fortran"
BUILT_LIBRARY = FORTRAN_DIR / "lib" / "libbifpy.so"
PACKAGE_LIBRARY_DIR = PROJECT_ROOT / "src" / "bifpy" / "_lib"


class BuildFortranLibrary(build_py):
    """Compiles fortran/ into libbifpy.so before the normal Python build.

    This reuses fortran/Makefile, the same Makefile a contributor
    would run by hand while working on the Fortran side of the
    project, so there is only one place that knows how to build
    libbifpy.so.
    """

    def run(self):
        subprocess.run(["make", "shared"], cwd=FORTRAN_DIR, check=True)
        PACKAGE_LIBRARY_DIR.mkdir(exist_ok=True)
        shutil.copy2(BUILT_LIBRARY, PACKAGE_LIBRARY_DIR / BUILT_LIBRARY.name)
        super().run()


setuptools.setup(cmdclass={"build_py": BuildFortranLibrary})
