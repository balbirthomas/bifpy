"""Structural checks on the vendoring mechanism itself (``auto/update``,
``auto/vendor-manifest.txt``, ``auto/patches/``, ``auto/UPSTREAM_COMMIT``
- see ``docs/reference/vendoring.rst`` for the full account of how these
fit together), independent of any of Auto-07p's own numerical
behavior. These do not touch bifpy's own Python or Fortran API at all
(public or private) - they inspect the repository's own files and git
metadata directly, to catch the vendoring mechanism itself silently
falling out of sync with the checkout it is meant to describe:

- a file present on disk that ``auto/vendor-manifest.txt`` no longer
  lists (accidentally deleted from the manifest, or added by hand
  without an entry);
- a vendored file that ``git`` tracks but the manifest does not mention
  at all (added directly, bypassing ``auto/update``);
- a patch in ``auto/patches/`` whose own change is no longer actually
  present in the vendored file it targets (edited around by hand,
  bypassing the patch, silently breaking the guarantee that the change
  survives the next sync - see ``docs/reference/vendoring.rst``'s "Why
  local patches, not local edits").

All of this runs entirely offline, against the current git checkout -
it never fetches from upstream (that would need network access and a
pinned commit's own full history, unsuitable for an ordinary
regression-test run) and never invokes ``auto/update`` itself.
Confirming the *currently pinned* commit still actually vendors what
this repository currently contains is a separate, deliberately manual
step already documented in ``auto/README.md``'s own "Syncing to a newer
upstream commit" procedure (run ``auto/update`` and read the diff), not
something a fast, offline test suite can safely automate.
"""

import re
import subprocess
from pathlib import Path

import pytest

_REPO_ROOT = Path(__file__).resolve().parent.parent
_AUTO_DIR = _REPO_ROOT / "auto"

# The same four directories auto/vendor-manifest.txt's own entries ever
# point into - see vendor-manifest.txt's own header comment. auto/capi/
# (bifpy's own bind(c) shim, never vendored) is deliberately excluded.
_VENDORED_DIRECTORIES = ("auto/src", "auto/include", "auto/depends", "auto/native")


def _run_git(*args):
    """Runs a git command from the repository root and returns its
    stdout, stripped. Skips the calling test (rather than failing it)
    if this checkout has no ``.git`` directory at all - these checks
    are meaningless outside a git checkout, and this project's build
    does not require one (an sdist/wheel install has no ``.git``).

    :param args: the git subcommand and its own arguments, e.g.
        ``("ls-files", "auto/src")``.
    :type args: str
    :return: the command's stdout, trailing whitespace stripped.
    :rtype: str
    """
    if not (_REPO_ROOT / ".git").exists():
        pytest.skip("not a git checkout - vendoring mechanism checks need git")
    result = subprocess.run(
        ["git", *args], cwd=_REPO_ROOT, capture_output=True, text=True, check=True
    )
    return result.stdout.strip()


def _parse_vendor_manifest():
    """Parses ``auto/vendor-manifest.txt`` exactly the way ``auto/update``
    itself does (strip a trailing ``#`` comment, skip blank lines, read
    the first two whitespace-separated tokens as the upstream and local
    paths) - re-implemented here rather than shelling out to ``update``
    itself, since these tests want to inspect the manifest's own
    content, not actually run a sync.

    :return: ``(upstream_path, local_path)`` pairs, in file order, both
        as repository-root-relative strings.
    :rtype: list[tuple[str, str]]
    """
    manifest_text = (_AUTO_DIR / "vendor-manifest.txt").read_text()
    entries = []
    for raw_line in manifest_text.splitlines():
        line = raw_line.split("#", 1)[0].strip()
        if not line:
            continue
        upstream_path, local_path = line.split()
        entries.append((upstream_path, local_path))
    return entries


def test_every_manifest_entry_exists_on_disk():
    """Every local_path auto/vendor-manifest.txt lists must actually be
    present - a missing one means auto/update was never run after an
    entry was added, or the file was deleted by mistake afterwards.
    """
    for upstream_path, local_path in _parse_vendor_manifest():
        assert (_REPO_ROOT / local_path).is_file(), (
            f"{local_path} (vendored from upstream's {upstream_path}) is listed in "
            "auto/vendor-manifest.txt but does not exist - run auto/update, or "
            "remove the stale entry if the file is genuinely no longer needed."
        )


def test_manifest_covers_every_tracked_file_in_vendored_directories():
    """Every git-tracked file under the four directories
    auto/vendor-manifest.txt's own entries ever point into must be
    listed in the manifest - anything else there was added directly,
    bypassing auto/update, and would not survive a fresh vendoring sync
    (which only ever copies exactly what the manifest lists).
    """
    manifest_locals = {local_path for _, local_path in _parse_vendor_manifest()}

    tracked_output = _run_git("ls-files", "--", *_VENDORED_DIRECTORIES)
    tracked_files = set(tracked_output.splitlines()) if tracked_output else set()

    untracked_by_manifest = tracked_files - manifest_locals
    assert not untracked_by_manifest, (
        f"{sorted(untracked_by_manifest)} are tracked in git under one of "
        f"{_VENDORED_DIRECTORIES} but not listed in auto/vendor-manifest.txt - "
        "add a manifest entry (see auto/README.md) or move the file elsewhere "
        "if it isn't actually vendored Auto-07p source."
    )


def test_every_patch_is_currently_applied():
    """Every ``auto/patches/*.patch`` file's own change must currently
    be present in the vendored file it targets - checked with
    ``git apply --reverse --check``, which succeeds only if reversing
    the patch would cleanly undo a change that is actually there. A
    failure here means the vendored file was edited by hand around the
    patch (rather than by editing the patch itself, see
    ``docs/reference/vendoring.rst``'s "Why local patches, not local
    edits"), so the next ``auto/update`` would silently reapply a patch
    that no longer matches what is really needed.
    """
    patch_dir = _AUTO_DIR / "patches"
    patches = sorted(patch_dir.glob("*.patch"))
    for patch in patches:
        result = subprocess.run(
            ["git", "apply", "--reverse", "--check", str(patch.relative_to(_REPO_ROOT))],
            cwd=_REPO_ROOT,
            capture_output=True,
            text=True,
        )
        assert result.returncode == 0, (
            f"{patch.name} does not currently apply in reverse (git says: "
            f"{result.stderr.strip()}) - the vendored file it targets no longer "
            "contains exactly this patch's own change. See this file's own "
            "docstring for what that means."
        )


def test_upstream_commit_is_a_full_git_sha():
    """auto/UPSTREAM_COMMIT must hold exactly one full 40-character
    git commit SHA, not a branch name, tag, or abbreviated hash -
    auto/update relies on this being unambiguous and immune to the
    pinned commit silently moving (see docs/reference/vendoring.rst's
    "Why pin a commit rather than track a release").
    """
    commit = (_AUTO_DIR / "UPSTREAM_COMMIT").read_text().strip()
    assert re.fullmatch(r"[0-9a-f]{40}", commit), (
        f"auto/UPSTREAM_COMMIT contains {commit!r}, not a full 40-character "
        "lowercase hex git commit SHA."
    )
