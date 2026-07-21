"""Custom build step for bifpy.

bifpy talks to Auto-07p through ctypes rather than through a compiled
Python extension module, so there is no ``Extension`` for setuptools to
build in the usual way. Instead, this file adds one custom build step,
``BuildFortranLibrary``, which compiles the vendored Fortran engine in
auto/ into a shared library and copies it into the bifpy package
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
import sys

import setuptools
from setuptools.command.build_py import build_py

PROJECT_ROOT = pathlib.Path(__file__).parent.resolve()
AUTO_DIR = PROJECT_ROOT / "auto"

# Matches auto/Makefile's own SOEXT selection - see its comment for
# why each platform gets a different shared-library extension, and
# why a plain (non-MinGW) Windows shell can be assumed to want .dll
# without needing to probe anything further.
if sys.platform == "darwin":
    _LIBRARY_NAME = "libbifpy.dylib"
elif sys.platform == "win32":
    _LIBRARY_NAME = "libbifpy.dll"
else:
    _LIBRARY_NAME = "libbifpy.so"

BUILT_LIBRARY = AUTO_DIR / "lib" / _LIBRARY_NAME
PACKAGE_LIBRARY_DIR = PROJECT_ROOT / "src" / "bifpy" / "auto" / "_lib"


class BuildFortranLibrary(build_py):
    """Compiles auto/ into libbifpy.so before the normal Python build.

    This reuses auto/Makefile, the same Makefile a contributor
    would run by hand while working on the Fortran side of the
    project, so there is only one place that knows how to build
    libbifpy.so.
    """

    def run(self):
        # Whatever "make" resolves to on PATH must be GNU Make - see
        # auto/Makefile's own header comment for why (it uses several
        # GNU-only extensions a POSIX/BSD make cannot parse). Not an
        # extra requirement in practice on any of bifpy's three target
        # platforms - see README.md's "Building" section.
        subprocess.run(["make", "shared"], cwd=AUTO_DIR, check=True)
        PACKAGE_LIBRARY_DIR.mkdir(exist_ok=True)
        shutil.copy2(BUILT_LIBRARY, PACKAGE_LIBRARY_DIR / BUILT_LIBRARY.name)
        super().run()


setuptools.setup(cmdclass={"build_py": BuildFortranLibrary})
