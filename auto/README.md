# auto/

This directory contains the Fortran engine bifpy talks to: the
numerical continuation and bifurcation analysis code from
[Auto-07p](https://github.com/auto-07p/auto-07p), plus a small amount
of code written specifically for this project.

## What's here

- `src/`, `include/`, `depends/` - vendored Auto-07p source code.
  Everything in these three directories is copied unmodified from
  upstream (see "How vendoring works" below) - if you need to change
  anything here, see "Making a local change to vendored code" instead
  of editing the file directly.
- `capi/` - Fortran source written for this project (the `bind(c)`
  shim that gives bifpy's Python `ctypes` layer a C-ABI-safe entry
  point into the vendored code above). Never touched by `update`.
- `Makefile` - builds `lib/libbifpy.so` from the above.
- `update`, `UPSTREAM_COMMIT`, `vendor-manifest.txt`, `patches/` - the
  vendoring mechanism described below.

## How vendoring works

bifpy does not maintain its own fork of Auto-07p. Instead, a handful
of files are copied from the upstream repository into this one, and
that copy is refreshed from time to time by running:

```
auto/update
```

(equivalently: `make -C auto update`)

Three things make this reliable and reviewable rather than "run a
script and hope":

**1. A pinned commit ( `UPSTREAM_COMMIT` ).**
This file contains a single git commit SHA - the exact upstream
commit our vendored files are copied from. `update` always copies
from this commit, never from "whatever is on GitHub right now", so
running it twice in a row does nothing, and syncing to newer upstream
code is a deliberate, one-line edit (see "Syncing to a newer upstream
commit" below) rather than something that happens silently.

We pin to a commit rather than a release tag because the feature
bifpy depends on most - the `bind(c)` callback interface in
`src/user_c.f90` - was added to upstream after its most recent tagged
release (`v0.9.3`, also what Debian packages), so there is currently
no tagged release that has it.

**2. A manifest ( `vendor-manifest.txt` ).**
A plain text list of `<path in upstream repo>  <path in this repo>`
pairs, one per line. `update` reads this file and copies exactly
those files, nothing more. Upstream's repository also contains a GUI,
a 3D plotting program, demos, and its own (file-based, subprocess
driven) Python interface - none of that is relevant to bifpy, so the
manifest is how we keep only the numerical core.

**3. Local patches ( `patches/` ).**
Vendored files are meant to be copied verbatim - but occasionally
Auto-07p's code needs a small change to work well when driven from
Python instead of run as a standalone program (see "Making a local
change to vendored code" below). Each such change is saved as a
`.patch` file here, named after the file it changes (e.g.
`patches/support.f90.patch`). `update` copies the fresh vendored file
first, *then* reapplies every patch on top, so these changes survive
a sync instead of being silently overwritten - and if a patch no
longer applies (because upstream changed that code in a conflicting
way), `update` stops with an error instead of silently dropping the
change.

## Syncing to a newer upstream commit

1. Decide which upstream commit to sync to (browse
   https://github.com/auto-07p/auto-07p/commits/master, or check out
   a local clone and look at `git log`).
2. Replace the contents of `auto/UPSTREAM_COMMIT` with that
   commit's full SHA.
3. Run `auto/update`.
4. Read the diff: `git diff auto/`. Check in particular
   whether any patch in `auto/patches/` failed to apply - `update`
   will stop and tell you if so (see "If a patch stops applying"
   below).
5. Rebuild and test:
   ```
   make -C auto shared
   pytest tests/
   ```
6. If everything looks right, commit the result. Use a commit message
   that names the old and new commit SHAs, so the project history
   records exactly what changed and why.

## Making a local change to vendored code

Sometimes a vendored file needs a small, deliberate change to work
correctly when Auto-07p is driven from Python rather than run as a
standalone program - for example, `patches/support.f90.patch` changes
a bare `STOP` (which exits with status 0, indistinguishable from
success) to `STOP 1`, so bifpy's subprocess wrapper can reliably
detect that Auto-07p hit a fatal error.

To make a change like this:

1. Edit the vendored file directly (e.g. `auto/src/support.f90`)
   and make your change. Add a comment at the change explaining what
   it does and why, and mentioning the patch file it lives in (see
   the existing `support.f90.patch` change for the pattern to follow).
2. Save it as a patch:
   ```
   git diff -- auto/src/support.f90 > auto/patches/support.f90.patch
   ```
   (if you are adding a patch for a file that doesn't have one yet,
   use a new filename following the `<filename>.patch` convention.)
3. Commit both the modified file and the new/updated patch file
   together.

From then on, `auto/update` reapplies this patch automatically
every time it copies a fresh version of that file from upstream.

## If a patch stops applying

This means upstream changed the exact lines the patch touches, in a
way that conflicts with our change. `update` will refuse to overwrite
anything when this happens - you need to reconcile it by hand:

1. Look at what the patch was trying to do:
   `cat auto/patches/<name>.patch`.
2. Look at how the file has changed upstream, e.g.
   `git -C auto/.upstream-cache diff <old commit> <new commit> -- <upstream path>`
   (or browse the file on GitHub at both commits).
3. Re-apply the same *intent* by hand to the freshly vendored file.
4. Regenerate the patch as in step 2 of "Making a local change to
   vendored code" above, overwriting the old patch file.

## What the test suite checks automatically

The "Rebuild and test" step above (`pytest tests/`) runs two files that
check this vendoring mechanism itself, offline, on every ordinary test
run - not just after a deliberate sync:

- `tests/test_vendor_update_mechanism.py` - every `vendor-manifest.txt`
  entry actually exists on disk; every git-tracked file under the
  directories the manifest ever points into is actually listed in it
  (catching a file added directly, bypassing this whole mechanism);
  every patch in `patches/` is currently applied (catching a vendored
  file hand-edited around a patch instead of through it - see "Making a
  local change to vendored code" above); `UPSTREAM_COMMIT` holds a full
  40-character commit SHA.
- `tests/test_vendor_code_consistency.py` - a small number of vendored
  Fortran tables are private to their own module (kept out of its
  `PUBLIC` list, or scattered across an internal `SELECT CASE` rather
  than collected into one importable array), so bifpy's own code has to
  hand-transcribe them instead of importing them directly (see e.g.
  `support.f90`'s own `ATYPES` array, mirrored in
  `auto/capi/bifpy_capi.f90`). Since `update` never touches bifpy's own
  code, a future upstream change to one of these could update the
  vendored file automatically while leaving the hand-transcribed copy
  silently stale - this file catches that by comparing the copy against
  the vendored file's own current source text every time the test suite
  runs. See `docs/reference/vendoring.rst` for the full picture.

If either of these ever fails right after running `update`, that is
the whole point: something about this sync needs a human to look at it
before it is safe to rely on, not something to work around by skipping
the check.

## Updating from a local clone instead of GitHub

By default, `update` fetches from `https://github.com/auto-07p/auto-07p.git`
into a local cache (`auto/.upstream-cache/`, not tracked in git).
If you'd rather use a local clone of auto-07p instead - for example to
work offline, or to try syncing against an unreleased branch - set
`AUTO07P_SOURCE` to point at it:

```
AUTO07P_SOURCE=/path/to/your/auto-07p/clone auto/update
```

`update` only ever *reads* from this clone (via `git show`, which
reads a file's content at a specific commit without touching that
repository's working tree, branch, or `HEAD` in any way) - it is never
fetched into, checked out, or otherwise modified. This makes it safe
to point `AUTO07P_SOURCE` at a clone you use for other purposes, such
as browsing the current Auto-07p manual or demos, without any risk of
`update` changing it.

If the commit named in `UPSTREAM_COMMIT` isn't present in your local
clone yet, `update` will tell you so; fetch it into your clone
yourself (e.g. `git -C /path/to/clone fetch`) and run `update` again.
