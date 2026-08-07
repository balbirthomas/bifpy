Vendoring Auto-07p
=====================

bifpy does not maintain its own fork of Auto-07p. Instead, a curated
subset of files is copied from the `upstream auto-07p repository
<https://github.com/auto-07p/auto-07p>`_ into ``auto/src/``,
``auto/include/`` and ``auto/depends/`` (:doc:`package_layout`), and
that copy is refreshed from time to time by running ``auto/update``
(equivalently, ``make -C auto update``). This chapter explains why the
mechanism is built the way it is, and the one durable risk it
deliberately cannot eliminate on its own (see "Vendor drift in bifpy's
own code" below). For the exact commands - syncing to a new commit,
adding a local patch, recovering when a patch stops applying - see
``auto/README.md``, kept next to the code it describes so it never
drifts out of sync with a renamed file or option; this chapter gives
the reasoning behind each step rather than duplicating them.

Why pin a commit rather than track a release
-------------------------------------------------

``auto/UPSTREAM_COMMIT`` holds a single git commit SHA - not a branch,
not a release tag. ``auto/update`` always copies from exactly this
commit, so running it twice in a row does nothing, and moving to newer
upstream code is a deliberate one-line edit rather than something that
happens silently on a routine sync.

A commit, specifically, because the feature bifpy depends on most -
the ``bind(c)`` callback interface in ``auto/src/user_c.f90``, which is
what lets a bifpy model be an ordinary Python function instead of a
compiled Fortran/C file - was added to upstream after its most recent
tagged release (``v0.9.3``, also what the Debian ``auto-07p`` package
ships). There is currently no tagged release with it, so tracking a
release is not an option at all, only a moving target between releases
would be.

Why a manifest rather than the whole upstream tree
--------------------------------------------------------

Upstream's own repository also contains a GUI, a 3D plotting program
(``plaut04``), a full demo catalog, and its own file-based, subprocess-
driven Python front end - none of which bifpy needs, since bifpy talks
to the compiled Fortran directly through :mod:`ctypes`
(:doc:`worker_architecture`) rather than shelling out the way that
front end does. ``auto/vendor-manifest.txt`` is a plain
``<upstream path>  <local path>`` list, one pair per line; ``update``
copies exactly those files and nothing else, so the numerical core
stays isolated from everything else in the upstream tree.

Why local patches, not local edits
-----------------------------------------

Vendored files are meant to be copied verbatim - see ``AGENTS.md`` (at
the repository root) for the "Never modify Auto-07p's own vendored
algorithms" principle - but Auto-07p's code was written to be compiled
into a standalone command-line program, and a couple of spots need a small,
deliberate change to behave correctly when driven from Python instead.
The one example in the codebase today, ``auto/patches/support.f90.patch``,
changes a bare ``STOP`` in ``AUTOSTOP`` (Auto-07p's own routine for an
unrecoverable error) to ``STOP 1``: a bare ``STOP`` exits with status 0
under ``gfortran``, indistinguishable from success, which would leave
bifpy's subprocess wrapper with no way to tell a fatal Auto-07p error
apart from a normal, successful exit.

Editing ``auto/src/support.f90`` directly would work exactly once - the
next ``auto/update`` would silently overwrite it with a fresh,
unpatched copy, since ``update`` treats every vendored file as
disposable and rebuilds it from the pinned commit every time. Saving
the change as a ``.patch`` file instead means ``update`` can reapply it
automatically after copying the fresh file, so the change survives a
sync instead of quietly disappearing - and if upstream ever changes the
exact lines a patch touches in a conflicting way, ``git apply --check``
makes ``update`` stop with an error rather than silently dropping the
change or applying it somewhere wrong.

Vendor drift in bifpy's own code
---------------------------------------

The mechanism above keeps every *vendored* file - anything under
``auto/src/``, ``auto/include/``, ``auto/depends/`` - synchronized with
upstream automatically. It does not, and cannot, do anything for
bifpy's *own* code (``auto/capi/bifpy_capi.f90``,
``src/bifpy/auto/*.py``): those files are never in the manifest, so
``update`` never touches them, by design (see :doc:`package_layout`'s
"Never modify Auto-07p's own vendored algorithms" boundary, which cuts
both ways).

That boundary creates one specific, narrow risk. A handful of vendored
Fortran files define a small table or fixed keyword set that bifpy's
own code needs but cannot import directly, because the vendored
module either keeps it out of its own ``PUBLIC`` list (``support.f90``'s
own ``ATYPES`` array, ``io.f90``'s own ``ICONSTANTS``/``RCONSTANTS``
arrays) or exposes it only through an internal ``SELECT CASE`` rather
than one named, importable table at all (``support.f90``'s own
``GETP`` function, ``homcont.f90``'s own ``INSTRHO`` keyword dispatch).
In every one of these cases, bifpy's own code hand-transcribes the same
values - ``bifpy_capi.f90``'s own ``atypes_mirror``,
:data:`bifpy.auto._capi.STOP_TYPE_INDICES`,
:data:`bifpy.auto._capi.GETP_CODES`, and
:data:`bifpy.auto._parsing._INTEGER_CONSTANT_KEYS`/
:data:`~bifpy.auto._parsing._REAL_CONSTANT_KEYS`/
:data:`~bifpy.auto._parsing._HOMCONT_INTEGER_CONSTANT_KEYS` are all
examples. If a future upstream sync ever reorders, renames, or extends
one of these, the vendored file changes the moment ``auto/update``
runs - but a hand-transcribed copy sitting in bifpy's own code would
not, and would go stale silently: nothing in ``update`` itself can
notice, since noticing would require understanding what each copy
means, not just diffing file contents.

``tests/test_vendor_code_consistency.py`` closes this gap the only way
it can be closed: not by preventing the drift (a hand-transcribed copy
cannot be avoided when the source value is genuinely private, and
``AGENTS.md`` forbids editing the vendored file to export it instead),
but by detecting it immediately. Each test in that file reads
a vendored file's own *current* source text directly (with a small,
deliberately narrow regular-expression parser, not a general Fortran
parser - see the module's own docstring), reconstructs the table or
keyword set it defines, and compares that directly against the current
Python- or Fortran-side hand-transcribed copy. A drift between the two
fails an ordinary test, the next time the test suite runs - in
particular, the "rebuild and test" step ``auto/README.md``'s own
sync procedure already ends with, so a maintainer syncing to newer
upstream code sees the mismatch immediately rather than only
discovering it later, if some model happens to exercise the exact
now-mismatched entry. Fixing a reported mismatch is always a manual
step - re-reading the vendored file's new source and re-transcribing
the copy by hand - never something to automate away, since the whole
reason a copy exists is that the value cannot be read back
programmatically at runtime.

If a future upstream sync introduces a new case of this same pattern
(another table a vendored module keeps private that bifpy's own code
needs), extend ``tests/test_vendor_code_consistency.py`` with a
matching test rather than leaving the new copy unguarded.

Continue to :doc:`worker_architecture` for how :mod:`bifpy.auto`'s own
internal modules drive the vendored engine this chapter describes, or
skip ahead to :doc:`testing_conventions` for this project's broader
testing conventions, including why ``test_vendor_code_consistency.py``
is one of only three test files allowed to import a private
:mod:`bifpy.auto` module directly.
