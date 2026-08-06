"""Custom build step for bifpy.

bifpy talks to Auto-07p through ctypes rather than through a compiled
Python extension module, so there is no ``Extension`` for setuptools to
build in the usual way. Instead, this file adds one custom build step,
``BuildFortranLibrary``, which compiles the vendored Fortran engine in
auto/ - both as a shared library (the ctypes/interpreted path) and as
the static library/object file bifpy.auto's own transpile=True
native-execution fast path needs (see bifpy.auto._process's own
native-path plumbing) - and copies the results into the bifpy package
before the normal setuptools build runs, so that they are picked up as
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

BUILT_SHARED_LIBRARY = AUTO_DIR / "lib" / _LIBRARY_NAME
BUILT_STATIC_LIBRARY = AUTO_DIR / "lib" / "libbifpy.a"
BUILT_MAIN_OBJECT = AUTO_DIR / "native" / "main.o"
BUILT_INCLUDE_DIR = AUTO_DIR / "include"
PACKAGE_LIBRARY_DIR = PROJECT_ROOT / "src" / "bifpy" / "auto" / "_lib"


class BuildFortranLibrary(build_py):
    """Compiles auto/ into libbifpy.so/.a and native/main.o before the
    normal Python build.

    This reuses auto/Makefile, the same Makefile a contributor
    would run by hand while working on the Fortran side of the
    project, so there is only one place that knows how to build any
    of these.
    """

    def run(self):
        # Whatever "make" resolves to on PATH must be GNU Make - see
        # auto/Makefile's own header comment for why (it uses several
        # GNU-only extensions a POSIX/BSD make cannot parse). Not an
        # extra requirement in practice on any of bifpy's three target
        # platforms - see README.md's "Building" section. "native"
        # already depends on "static" (see auto/Makefile's own native
        # target) so this one invocation builds everything this step
        # needs to copy below - libbifpy.so is the one artifact
        # "native" does not also build, hence the separate "shared"
        # invocation.
        subprocess.run(["make", "shared"], cwd=AUTO_DIR, check=True)
        subprocess.run(["make", "native"], cwd=AUTO_DIR, check=True)

        PACKAGE_LIBRARY_DIR.mkdir(exist_ok=True)
        shutil.copy2(BUILT_SHARED_LIBRARY, PACKAGE_LIBRARY_DIR / BUILT_SHARED_LIBRARY.name)
        shutil.copy2(BUILT_STATIC_LIBRARY, PACKAGE_LIBRARY_DIR / BUILT_STATIC_LIBRARY.name)
        shutil.copy2(BUILT_MAIN_OBJECT, PACKAGE_LIBRARY_DIR / BUILT_MAIN_OBJECT.name)
        # auto/include holds the headers a generated equation file's
        # own compile step passes on its -I search path (matching
        # real Auto-07p's own demo build convention - see
        # bifpy.auto._transpile's own module docstring) - copied
        # wholesale (dirs_exist_ok=True: a rebuild finds this
        # directory already present from a previous build) rather
        # than enumerating individual headers, so a new one added to
        # auto/include later is automatically picked up here too.
        shutil.copytree(BUILT_INCLUDE_DIR, PACKAGE_LIBRARY_DIR / "include", dirs_exist_ok=True)

        super().run()


setuptools.setup(cmdclass={"build_py": BuildFortranLibrary})
