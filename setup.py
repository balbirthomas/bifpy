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


# bifpy has no setuptools.Extension (see this file's own module
# docstring: it talks to the compiled Fortran engine through ctypes,
# never through the CPython C API), so setuptools/wheel would
# otherwise assume the package is pure Python and platform-
# independent, and tag the wheel "py3-none-any" - wrong, since it
# embeds a compiled, platform-specific libbifpy.so/.a/main.o
# (BuildFortranLibrary above). This override forces the wheel to be
# tagged for the current platform instead ("py3-none-<platform>"),
# while still not tying it to a specific CPython ABI or version -
# nothing here depends on either, only ctypes' own version-
# independent dlopen() mechanism. Guarded by an ImportError: `wheel`
# is only needed to build a wheel at all (bifpy's own release process
# is sdist-only - see docs/TODO.md - but `pip install .`/`python -m
# build --sdist` must keep working even where `wheel` is not
# installed, and `pip install .` itself builds a wheel internally in
# its own isolated build environment where wheel is always present).
try:
    from wheel.bdist_wheel import bdist_wheel as _bdist_wheel

    class bdist_wheel(_bdist_wheel):
        def finalize_options(self):
            _bdist_wheel.finalize_options(self)
            self.root_is_pure = False

        def get_tag(self):
            _python_tag, _abi_tag, platform_tag = super().get_tag()
            return "py3", "none", platform_tag

    _CMDCLASS = {"build_py": BuildFortranLibrary, "bdist_wheel": bdist_wheel}
except ImportError:
    _CMDCLASS = {"build_py": BuildFortranLibrary}

setuptools.setup(cmdclass=_CMDCLASS)
