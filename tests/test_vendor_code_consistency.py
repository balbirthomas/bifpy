"""Structural regression tests guarding against vendor drift: cases
where bifpy has hand-transcribed a small table or keyword set out of a
*vendored* Auto-07p Fortran file (``auto/src/*.f90``) because the
original is private to its own module (not in that module's own
``PUBLIC`` list, or scattered across an internal ``SELECT CASE`` rather
than collected in one importable array) and so cannot be referenced
directly. ``auto/update`` refreshes every vendored file verbatim from
whatever commit ``auto/UPSTREAM_COMMIT`` pins, but it never touches
bifpy's own code (``auto/capi/bifpy_capi.f90``, ``src/bifpy/auto/*.py``)
- so if a future upstream sync ever reorders, renames, or extends one
of these tables, the vendored file changes automatically but a
hand-transcribed copy sitting in bifpy's own code would not, and would
silently go stale. Every test below reads the *current* vendored file's
own source text directly and compares it against the current
hand-transcribed copy, so any such drift fails loudly the next time the
test suite runs (including right after any ``auto/update``), rather
than only being caught by chance if a demo happens to exercise the
now-mismatched entry.

Deliberately imports ``bifpy.auto._capi`` and ``bifpy.auto._parsing``
directly, not just ``bifpy.auto`` - this project's tests otherwise use
only the public ``bifpy``/``bifpy.auto`` API. There is no other way to
reach the Python-side half of these hand-transcribed copies, which by
design are private implementation details never meant to be part of
bifpy's own public surface (see ``docs/reference/testing_conventions.rst``
for this project's general policy on private-module imports in tests).

These tests parse Fortran source text with plain regular expressions,
not a real Fortran parser - deliberately: they exist to catch a
*specific*, already-identified family of hand-copied tables (found by
grepping bifpy's own code for comments admitting to a copy), not to
generally validate arbitrary Fortran syntax. Each parses only the exact
declaration shape the table it targets is already known to use.
"""

import re
from pathlib import Path

from bifpy.auto import _capi, _parsing

_REPO_ROOT = Path(__file__).resolve().parent.parent


def _read_vendored_source(relative_path):
    """Returns the full text of a file under the repository root (a
    plain string, not a compiled artifact) - used here to read a
    vendored Auto-07p Fortran file's own current source, exactly as
    ``auto/update`` last wrote it.

    :param relative_path: path relative to the repository root, e.g.
        ``"auto/src/support.f90"``.
    :type relative_path: str
    :return: the file's full text.
    :rtype: str
    """
    return (_REPO_ROOT / relative_path).read_text()


def _extract_quoted_array(text, declaration_pattern):
    """Extracts the ordered list of quoted string elements from a
    Fortran ``CHARACTER ... PARAMETER`` array literal.

    Locates declaration_pattern (a regex matching the declaring
    statement, e.g. ``r"PARAMETER\\s*::\\s*ATYPES\\(-9:14\\)"``), then
    the array literal's own ``(/ ... /)`` delimiters starting after it
    - which may span several lines joined with Fortran's ``&``
    continuation - and returns every single- or double-quoted token
    inside, in array order, with trailing ``CHARACTER(LEN=n)`` padding
    spaces stripped. Handles both quote styles since real Auto-07p
    source uses single quotes in some files (``support.f90``'s own
    ATYPES) and double quotes in others (``io.f90``'s own ICONSTANTS/
    RCONSTANTS).

    :param text: the Fortran source text to search.
    :type text: str
    :param declaration_pattern: regex matching the declaring statement.
    :type declaration_pattern: str
    :return: the array's elements, in order, padding stripped.
    :rtype: list[str]
    """
    declaration = re.search(declaration_pattern, text, re.IGNORECASE)
    assert declaration, f"declaration not found (pattern: {declaration_pattern!r})"
    start = text.index("(/", declaration.end())
    end = text.index("/)", start)
    literal = text[start:end]
    return [token.strip() for token in re.findall(r"['\"]([^'\"]*)['\"]", literal)]


def _extract_case_labels(text, start_pattern, end_pattern):
    """Extracts every distinct quoted ``CASE`` label used inside one
    Fortran subprogram, case-normalized to upper case.

    Bounds the search to the text between start_pattern (typically the
    subprogram's own ``SUBROUTINE``/``FUNCTION`` declaration) and
    end_pattern (typically its matching ``END``), then finds every
    ``CASE(...)`` clause in between and collects each comma-separated,
    quoted label inside it - so ``CASE('NRM','nrm')`` contributes one
    label, ``"NRM"``, not two. A real Auto-07p ``SELECT CASE`` often
    lists both an upper- and lower-case spelling of the same code this
    way, since ``CODE`` is read from a case-sensitive AUTO-Constants
    file value but Auto-07p accepts either case; this collapses both
    back to the single logical code bifpy's own tables key on.
    ``CASE DEFAULT`` and any other non-string-literal clause are
    ignored automatically, since they have no quoted tokens to match.

    :param text: the Fortran source text to search.
    :type text: str
    :param start_pattern: regex marking the start of the search region.
    :type start_pattern: str
    :param end_pattern: regex marking the end of the search region.
    :type end_pattern: str
    :return: the distinct upper-cased labels found, unordered.
    :rtype: set[str]
    """
    start = re.search(start_pattern, text, re.IGNORECASE)
    end = re.search(end_pattern, text, re.IGNORECASE)
    assert start and end and start.end() < end.start(), (
        f"could not bound region (start: {start_pattern!r}, end: {end_pattern!r})"
    )
    body = text[start.end():end.start()]
    labels = set()
    for case_clause in re.finditer(r"CASE\s*\(([^)]*)\)", body, re.IGNORECASE):
        for token in case_clause.group(1).split(","):
            token = token.strip()
            if token[:1] in ("'", '"'):
                labels.add(token.strip("'\"").upper())
    return labels


def test_atypes_mirror_matches_support_f90():
    """auto/capi/bifpy_capi.f90's own atypes_mirror is a hand-copy of
    support.f90's own private ATYPES(-9:14) PARAMETER array (support.f90
    keeps it out of its own PUBLIC list, so bifpy_capi.f90 cannot USE it
    directly) - see populate_ac_stop/populate_ac_sp's own docstrings in
    bifpy_capi.f90 for what it is used for. The two arrays must stay
    element-for-element identical.
    """
    support_f90 = _read_vendored_source("auto/src/support.f90")
    bifpy_capi_f90 = _read_vendored_source("auto/capi/bifpy_capi.f90")

    atypes = _extract_quoted_array(support_f90, r"PARAMETER\s*::\s*ATYPES\(-9:14\)")
    atypes_mirror = _extract_quoted_array(
        bifpy_capi_f90, r"PARAMETER\s*::\s*atypes_mirror\(-9:14\)"
    )

    assert atypes_mirror == atypes


def test_stop_type_indices_matches_support_f90_atypes():
    """bifpy.auto._capi.STOP_TYPE_INDICES is the Python-side equivalent
    of the same support.f90 ATYPES(-9:14) array atypes_mirror above
    copies on the Fortran side - a code -> index-tuple mapping built by
    hand rather than parsed from Fortran at runtime. Reconstructing that
    same mapping directly from ATYPES's own current text (index 0 and 4
    are blank - REGULAR and USER_SPECIFIED_OUTPUT have no STOP/SP code
    - and are skipped) and comparing it against STOP_TYPE_INDICES
    catches the same drift test_atypes_mirror_matches_support_f90 does,
    for the Python copy instead of the Fortran one.
    """
    support_f90 = _read_vendored_source("auto/src/support.f90")
    atypes = _extract_quoted_array(support_f90, r"PARAMETER\s*::\s*ATYPES\(-9:14\)")

    expected = {}
    for offset, code in enumerate(atypes):
        if not code:  # blank entries (REGULAR, USER_SPECIFIED_OUTPUT) have no code
            continue
        index = offset - 9  # ATYPES is declared ATYPES(-9:14): offset 0 is index -9
        expected.setdefault(code, []).append(index)
    expected = {code: tuple(indices) for code, indices in expected.items()}

    assert _capi.STOP_TYPE_INDICES == expected


def test_getp_codes_matches_support_f90():
    """bifpy.auto._capi.GETP_CODES lists every code Auto-07p's own GETP
    function (support.f90) recognizes in its own CODE argument - GETP
    has no single named table listing these the way ATYPES does, only
    a sequence of SELECT CASE constructs, so this reconstructs the same
    set directly from GETP's own current source text instead.
    """
    support_f90 = _read_vendored_source("auto/src/support.f90")
    getp_codes = _extract_case_labels(
        support_f90,
        r"DOUBLE PRECISION FUNCTION GETP\(CODE,IC,UPS\)",
        r"END FUNCTION GETP",
    )

    assert getp_codes == set(_capi.GETP_CODES)


def test_integer_and_real_constant_keys_match_io_f90():
    """bifpy.auto._parsing._INTEGER_CONSTANT_KEYS/_REAL_CONSTANT_KEYS
    give, for each BifpySettings scalar field, the exact keyword
    io.f90's own READC uses for it in a real AUTO-Constants file -
    transcribed from io.f90's own private ICONSTANTS(24)/RCONSTANTS(10)
    PARAMETER arrays (io.f90 does not export either). "ISW" is
    io.f90's own 9th integer keyword but is deliberately absent from
    _INTEGER_CONSTANT_KEYS - isw is a run()/restart() keyword argument,
    never a BifpySettings field (see write_constants_file's own
    docstring) - so it is checked for separately below rather than
    folded into the main set comparison.
    """
    io_f90 = _read_vendored_source("auto/src/io.f90")
    iconstants = _extract_quoted_array(io_f90, r"PARAMETER\s*::\s*ICONSTANTS\(24\)")
    rconstants = _extract_quoted_array(io_f90, r"PARAMETER\s*::\s*RCONSTANTS\(10\)")

    assert "ISW" in iconstants
    assert set(iconstants) - {"ISW"} == {name for _, name in _parsing._INTEGER_CONSTANT_KEYS}
    assert set(rconstants) == {name for _, name in _parsing._REAL_CONSTANT_KEYS}


def test_homcont_integer_constant_keys_match_homcont_f90():
    """bifpy.auto._parsing._HOMCONT_INTEGER_CONSTANT_KEYS gives the
    real AUTO-Constants keyword for each BifpySettings HomCont-only
    scalar field, transcribed from homcont.f90's own INSTRHO
    subroutine, which dispatches on KEYSTR through a SELECT CASE
    rather than a single named table. INSTRHO also recognizes "IREV",
    "IFIXED" and "IPSI" - each variable-length, so each is its own
    dedicated bifpy.auto.run/restart keyword argument rather than a
    BifpySettings field (see AGENTS.md's "Recipe: Adding a New
    AUTO-constant/Setting to bifpy.auto") - and is excluded here for
    that reason, not because it is unsupported.
    """
    homcont_f90 = _read_vendored_source("auto/src/homcont.f90")
    keywords = _extract_case_labels(
        homcont_f90,
        r"SUBROUTINE INSTRHO\(KEYSTR,VALSTR,LISTLEN,IERR\)",
        r"END SUBROUTINE INSTRHO",
    )

    variable_length_keywords = {"IREV", "IFIXED", "IPSI"}
    scalar_keywords = keywords - variable_length_keywords

    assert scalar_keywords == {name for _, name in _parsing._HOMCONT_INTEGER_CONSTANT_KEYS}
