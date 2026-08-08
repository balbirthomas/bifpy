"""Parses Auto-07p's fort.7 and fort.8 output files into bifpy's own
result objects (see bifpy.results), and writes the one file format
bifpy needs to hand back to Auto-07p rather than just read: a restart
record, used to resume a continuation from a point a previous run
already found (see bifpy.auto._process.restart).

fort.7 is the text file Auto-07p writes describing the bifurcation
diagram of a continuation run: one line per computed point, plus a
block of lines at the top recording the settings the run used.
parse_fort7 reads this into a bifpy.results.ContinuationResult.

fort.8 is a second text file, holding extra data for labeled points
only, that Auto-07p itself writes in one of two unrelated formats,
depending on the kind of problem being continued:

- For a periodic orbit (IPS_PERIODIC_ORBIT), it holds the full
  computed shape of the orbit (see bifpy.results.PeriodicOrbit for why
  only labeled points get this), the orbit's own PeriodicOrbitTangent
  (one direction vector per mesh point, not a single one - see that
  class), and every one of the model's parameter values, not just the
  ones being continued (see bifpy.results.SolutionPoint.all_parameters).
  parse_fort8_periodic_orbits reads this into two mappings from a
  point's label to its PeriodicOrbit and a _PointMetadata capturing
  every other field the record's header carries (all_parameters, plus
  the rest of what bifpy.results.SolutionPoint exposes from a fort.8
  record - see _PointMetadata's own docstring); attach_periodic_orbits
  then merges both into a ContinuationResult already built by
  parse_fort7.
- For an algebraic system or an equilibrium (IPS_ALGEBRAIC_SYSTEM,
  IPS_EQUILIBRIUM), it instead holds the point's Tangent - the
  direction the solution curve was heading in at that point (see
  bifpy.results.Tangent) - and, likewise, every other field a record of
  this family carries. parse_fort8_algebraic_data/attach_algebraic_data
  are the equivalent pair for this format.

Every one of a fort.8 record's own fields - not just the ones a
restart strictly needs - is read, stored on SolutionPoint, and written
back out: see _Fort8MeshRecord/_Fort8AlgebraicRecord (the direct,
complete transcription of one record's header and body) and
_PointMetadata (the subset promoted onto SolutionPoint itself).

write_restart_record and write_periodic_orbit_restart_record are the
reverse operation for these two formats respectively: given a labeled
SolutionPoint (with its tangent, or its periodic_orbit.tangent,
already populated), each writes a file Auto-07p's own restart
mechanism (its "IRS" AUTO-constant) can read back in, to resume a
continuation from exactly that point rather than starting cold - see
bifpy.auto._process.restart, the only caller that needs this.

Nothing outside this module (and bifpy.auto._process, which calls it)
needs to know anything about these files' text formats.

Example:

    result = parse_fort7("fort.7")
    orbits_by_label, metadata_by_label = parse_fort8_periodic_orbits("fort.8")
    result = attach_periodic_orbits(result, orbits_by_label, metadata_by_label)
    print(result.branches[0].points[0])
"""

import dataclasses
import os
import re

from bifpy import results
from bifpy.auto import _capi


def _parse_fortran_float(token):
    """Parses token as a floating point value, handling one quirk
    plain float() cannot: Auto-07p's own fixed-width ESw.d output
    format drops the "E" before a 3-digit exponent when a value is
    extremely small (denormalized, near the smallest representable
    double, ~1e-308) and the field has no room for both - producing
    text like "2.22507-308" instead of "2.22507E-308". A real case, not
    a hypothetical one: an eigenvalue's own imaginary part can be
    reported this way, as an essentially-zero denormalized value
    rather than a clean 0.0, after a restart re-linearized a point.
    Used everywhere this module parses a floating point value out of
    Auto-07p's own text output (fort.7, fort.8 and fort.9 alike), since
    all three share the same underlying fixed-width Fortran formatting
    and so share the same risk.
    """
    try:
        return float(token)
    except ValueError:
        for i in range(len(token) - 1, 0, -1):
            if token[i] in "+-" and token[i - 1] not in "eEdD":
                return float(token[:i] + "E" + token[i:])
        raise


# Every line of fort.7 that is metadata (recording the settings the
# run used) rather than a computed point begins with this exact
# prefix - see Auto-07p's manual, "Output Files" chapter.
_METADATA_LINE_PREFIX = "   0"

# The Auto-07p problem types (its IPS constant) for which Auto-07p
# evaluates stability at all - traced directly from the source: the
# equilibria family (ae.f90's STPLAE: ABS(IPS)==1 .OR. IPS==11) and
# the periodic-orbit/general-BVP family (bvp.f90's STPLBV: IPS==2
# .OR. IPS==7 .OR. IPS==12). Every other problem type - including
# algebraic systems, IPS=0 - has no associated notion of stability at
# all (see bifpy.results.Stability.NOT_EVALUATED). bifpy currently
# only implements IPS 0, 1 and 2, but this set is written to match
# Auto-07p's own rule in full, not just the subset bifpy supports
# today, so it does not need revisiting as more problem types are
# added.
_STABILITY_AWARE_IPS_VALUES = frozenset({-1, 1, 2, 7, 11, 12})

# Auto-07p's own function LBTYPE (auto/src/support.f90) maps a raw
# numeric point-type code onto one of a small set of short labels
# (e.g. "BP", "LP"). This dictionary is bifpy's equivalent, mapping
# each such code directly to a bifpy.results.PointType - see Auto-07p's
# manual (its own "Output Files" chapter) for what each raw code means.
# Multiple raw codes can map to the same PointType, since Auto-07p
# reuses a code for the same underlying idea across different kinds of
# problems (for example, code 2 and code 5 both mean FOLD - a fold in
# an algebraic system and a fold in a system of ODEs, respectively).
_POINT_TYPE_BY_CODE = {
    0: results.PointType.REGULAR,
    1: results.PointType.BRANCH_POINT,
    2: results.PointType.FOLD,
    3: results.PointType.HOPF_BIFURCATION,
    4: results.PointType.USER_SPECIFIED_OUTPUT,
    5: results.PointType.FOLD,
    6: results.PointType.BRANCH_POINT,
    7: results.PointType.PERIOD_DOUBLING,
    8: results.PointType.TORUS,
    9: results.PointType.END_POINT,
    10: results.PointType.GENERALIZED_HOPF,
    11: results.PointType.FOLD_FLIP,
    12: results.PointType.FOLD_TORUS,
    13: results.PointType.FLIP_TORUS,
    14: results.PointType.TORUS_TORUS,
    -1: results.PointType.BOGDANOV_TAKENS,
    -2: results.PointType.CUSP,
    -3: results.PointType.ZERO_HOPF,
    -4: results.PointType.USER_SPECIFIED_VALUE,
    -5: results.PointType.RESONANCE_1_1,
    -6: results.PointType.RESONANCE_1_2,
    -7: results.PointType.RESONANCE_1_3,
    -8: results.PointType.RESONANCE_1_4,
    -9: results.PointType.ABNORMAL_TERMINATION,
    -13: results.PointType.ZERO_HOPF,
    -21: results.PointType.BOGDANOV_TAKENS,
    -22: results.PointType.CUSP,
    -23: results.PointType.ZERO_HOPF,
    -25: results.PointType.RESONANCE_1_1,
    -31: results.PointType.BOGDANOV_TAKENS,
    -32: results.PointType.GENERALIZED_HOPF,
    -33: results.PointType.ZERO_HOPF,
    -55: results.PointType.RESONANCE_1_1,
    -76: results.PointType.RESONANCE_1_2,
    -85: results.PointType.RESONANCE_1_1,
    -86: results.PointType.RESONANCE_1_2,
    -87: results.PointType.RESONANCE_1_3,
    -88: results.PointType.RESONANCE_1_4,
    23: results.PointType.FOLD_TORUS,
    28: results.PointType.FOLD_FLIP,
    77: results.PointType.FLIP_TORUS,
    78: results.PointType.FOLD_FLIP,
    83: results.PointType.FOLD_TORUS,
    87: results.PointType.FLIP_TORUS,
    88: results.PointType.TORUS_TORUS,
}


def _point_type_for_code(type_code: int) -> results.PointType:
    """Returns the PointType matching Auto-07p's raw numeric point
    type code, exactly as Auto-07p's own LBTYPE function
    (auto/src/support.f90) would classify it.

    type_code is the integer to look up - Auto-07p's fort.7 "TY"
    column value for one computed point.

    LBTYPE recognises every code in _POINT_TYPE_BY_CODE directly, but
    also a further family of codes it does not enumerate explicitly:
    continuing the *locus* of a special point (for example, a curve of
    folds in two parameters - see bifpy.auto._process.restart)
    tracks its own point types offset by a multiple of ten from the
    codes above - an END_POINT on such a locus is reported as code 29,
    not the ordinary 9, for instance. LBTYPE handles this by reducing
    any code not one of a small fixed list of exceptions (already
    present as their own entries in _POINT_TYPE_BY_CODE - for example
    23 and 83, both FOLD_TORUS) via Fortran's MOD(type_code, 10) -
    which, unlike Python's % operator, keeps the sign of type_code
    itself, not of 10 - before looking it up. This function replicates
    that fallback rather than trying to enumerate every possible
    offset as its own table entry, since there is no fixed bound on
    how many times a locus-of-a-locus can be continued.

    Raises ValueError if type_code is not one bifpy recognises, even
    after this reduction. Every code LBTYPE can currently produce
    should be reachable this way, so this signals either a bug here or
    a new point type introduced by a newer version of Auto-07p that
    bifpy does not know about yet - either way, it is treated as an
    error rather than silently misclassifying the point.
    """
    try:
        return _POINT_TYPE_BY_CODE[type_code]
    except KeyError:
        pass

    reduced_code = type_code - 10 * int(type_code / 10)  # Fortran's MOD(type_code, 10)
    if reduced_code != type_code:
        try:
            return _POINT_TYPE_BY_CODE[reduced_code]
        except KeyError:
            pass

    raise ValueError(
        f"Unrecognised Auto-07p point type code: {type_code} (reduced "
        f"form: {reduced_code}). This may mean a newer version of "
        "Auto-07p added a point type bifpy's parser does not know "
        "about yet."
    )


_IPS_METADATA_PATTERN = re.compile(r"IPS\s*=\s*(-?\d+)")

# The problem types whose own dispatch (AUTOPE, auto/src/parabolic.f90)
# unconditionally doubles AP%NDIM to build an internal travelling-wave/
# mesh ODE (state, and its own derivative with respect to the model's
# own travelling coordinate) before ever writing fort.7 - see
# bifpy.auto._worker's own module docstring for the same doubling,
# documented from the Python-callback side. Matches
# bifpy.auto._capi.IPS_PARABOLIC_WAVES/WAVE_TRAIN/
# TIME_EVOLUTION_PERIODIC/TIME_EVOLUTION/STATIONARY_STATE exactly
# (duplicated here as plain ints, not imported, to keep _parsing.py
# free of a dependency on _capi.py - the same convention every other
# raw numeric code in this module already follows).
_STATE_DOUBLING_IPS_VALUES = frozenset((11, 12, 14, 16, 17))


_USER_SPECIFIED_PARAMETER_PATTERN = re.compile(r"User-specified parameters?:\s*(.*)")


def _user_specified_parameter_count(lines: list[str]) -> int:
    """Returns NICP as Auto-07p's own WRLINE (auto/src/io.f90) actually
    uses it when writing a data line - not necessarily len(icu) itself
    - by counting the *non-negative* entries on the fort.7 metadata
    line Auto-07p always writes listing every icu entry, unconditionally,
    for every run: "User-specified parameter(s):" followed by one token
    per icu entry (a plain index, possibly negative, or a quoted name
    whenever a caller's own parnames names that slot - never negative).

    AP%NICP starts out as len(icu) (SIZE(ICU) in Auto-07p's own real
    driver), but auto/src/optimization.f90's own AUTOOP overrides it
    for IPS_OPTIMIZATION_OF_PERIODIC_SOLUTIONS with a plain restart or
    branch-switch (IPS==15, ABS(ISW)==1): AP%NICP there ends up exactly
    the count of icu's own *positive* entries (a negative entry there
    selects one of the extra optimality integrals INTGPO generates
    internally instead of being a genuine continuation parameter - see
    tests/test_optimization_branch_switching.py's own docstring for a
    concrete example, icu=[3, 2, PERIOD_INDEX, 22, -22, -23, -31], four
    positive entries out of seven). Counting only non-negative entries
    here matches both cases at once: it equals len(icu) whenever icu
    has no negative entries at all (every problem type other than this
    one, and IPS_OPTIMIZATION_OF_PERIODIC_SOLUTIONS's own locus
    continuation, ISW=2/3, which never overrides AP%NICP either), and
    matches AUTOOP's own reduced count exactly when it does. This is
    the only override of AP%NICP found anywhere in Auto-07p's own
    vendored source (``auto/src/*.f90``) - confirmed by checking every
    other assignment to it - so there is no evidence of a broader rule
    this narrower one might still be missing, but that absence of
    counter-evidence is not the same as a proof there is none.

    lines is the full list of lines of a fort.7 file (metadata lines
    included).

    Raises ValueError if no metadata line matches, which would mean
    the file is not a fort.7 file bifpy recognises.
    """
    for line in lines:
        match = _USER_SPECIFIED_PARAMETER_PATTERN.search(line)
        if match:
            return sum(1 for token in match.group(1).split() if not token.startswith("-"))
    raise ValueError(
        "Could not find fort.7's 'User-specified parameter(s):' metadata "
        "line; this does not look like an Auto-07p fort.7 file."
    )


def _wire_state_count(lines: list[str], public_state_count: int) -> int:
    """Returns how many state-variable columns a data line of this
    fort.7 file actually holds on the wire - not necessarily the same
    number bifpy exposes as SolutionPoint.state (public_state_count,
    from _public_state_count).

    Two independent things narrow this from public_state_count:

    - Whether this run's own problem type is one AUTOPE unconditionally
      doubles the state for (_STATE_DOUBLING_IPS_VALUES), in which case
      the wire width is exactly twice public_state_count; otherwise the
      two start out equal.
    - Auto-07p's own WRLINE (auto/src/io.f90) never writes more than 7
      columns total (branch/point/type/label aside) on a data line: it
      always writes every one of NICP (not always this run's own icu
      length - see _user_specified_parameter_count) parameter values, but only
      as many state values as fit in whatever room that leaves - NDM
      (this function's own state-column count, before this second
      narrowing) if NICP+NDM<=7, fewer if not, zero at all once NICP
      alone already reaches 7. This is a real, exact Auto-07p
      convention (a fixed ~7-column display budget), not a bifpy
      approximation - confirmed directly against WRLINE's own
      "IF(N1.GT.7)...ELSEIF(N1+N2.GT.7)..." clamping, and against the
      real installed Auto-07p's own fort.7 output for a HomCont run
      whose icu names 7 parameters (no state columns at all in that
      case - see examples/auto/homoclinic_bifurcation_electronic_circuit.py's
      own second and third runs). Previously unclamped, this function
      always returned NDM (or 2*NDM) regardless of NICP - silently
      misreading whichever *parameter* values Auto-07p actually wrote
      in place of the state columns this function wrongly assumed were
      there, for any run with a long enough icu (only ever encountered
      once one exists in examples/auto - see that module's own
      docstring for the concrete symptom this caused).

    lines is the full list of lines of a fort.7 file (metadata lines
    included - this is where the "IPS =" text this function looks for
    lives, in the same metadata line as "NDIM=").

    This deliberately does NOT try to count column names in the header
    line (an earlier version of this function did): once a caller
    registers a name for a state slot via unames (bifpy.auto.run/
    restart's own unames= argument), Auto-07p's own HEADNG
    (auto/src/io.f90) prints that exact name in place of the default
    "U(n)" - confirmed directly, this makes any header-text-based
    column count silently wrong (miscounting 0 state columns instead
    of the real number) as soon as unames names a single slot, which
    is precisely the feature this fort.7 parsing exists to support
    correctly. Checking the problem type against a known, fixed set,
    and NICP against the count above, instead needs no column text at
    all, so a custom unames/parnames name can never affect either.

    Raises ValueError if no metadata line mentions IPS, which would
    mean the file is not a fort.7 file bifpy recognises.
    """
    for line in lines:
        match = _IPS_METADATA_PATTERN.search(line)
        if match:
            ips = int(match.group(1))
            wire_state_count = 2 * public_state_count if ips in _STATE_DOUBLING_IPS_VALUES else public_state_count
            nicp = _user_specified_parameter_count(lines)
            return max(0, min(wire_state_count, 7 - nicp))
    raise ValueError(
        "Could not find fort.7's 'IPS =' metadata line; this does not "
        "look like an Auto-07p fort.7 file."
    )


def _public_state_count(lines: list[str]) -> int:
    """Returns how many of a data line's own (possibly larger - see
    _wire_state_count) state columns bifpy exposes as
    SolutionPoint.state, by reading the model's own true state
    dimension (Auto-07p's "NDIM") directly out of fort.7's own
    metadata lines.

    lines is the full list of lines of a fort.7 file (metadata lines
    included - this is exactly where the "NDIM=" text this function
    looks for lives, in the same metadata line as "IPS =").

    "NDIM=" can appear in fort.7's own metadata twice: once for the
    (possibly larger) *extended* system Auto-07p actually solves
    internally and, only when that extended value actually differs
    from what the model itself declares, a second time in an explicit
    correction Auto-07p prints itself ("User-specified constants,
    where different from above:"). The *last* occurrence is always the
    correct, model-facing value to expose as SolutionPoint.state - for
    example, IPS_PARABOLIC_WAVES's own doubled (u, du/dxi) travelling-
    wave state prints "NDIM=2" for the internal system, then "NDIM=1"
    for the model's own true, undoubled dimension; only the model's
    own state (the first half of each data line's own wire-width state
    columns - see _wire_state_count) belongs in SolutionPoint.state.
    For a run where the two never differ (including every cold start
    outside a state-doubling problem type), only one "NDIM=" line is
    ever printed, so this is also simply the only occurrence.

    Raises ValueError if no metadata line mentions NDIM, which would
    mean the file is not a fort.7 file bifpy recognises.
    """
    state_dimension = None
    for line in lines:
        match = re.search(r"NDIM\s*=\s*(\d+)", line)
        if match:
            state_dimension = int(match.group(1))
    if state_dimension is None:
        raise ValueError(
            "Could not find fort.7's 'NDIM=' metadata line; this does "
            "not look like an Auto-07p fort.7 file."
        )
    return state_dimension


def _stability_is_evaluated(lines: list[str]) -> bool:
    """Returns whether Auto-07p evaluates stability at all for this
    run, by reading the problem type (IPS) out of fort.7's own
    metadata lines and checking it against
    _STABILITY_AWARE_IPS_VALUES.

    lines is the full list of lines of a fort.7 file (metadata lines
    included - this is exactly where the "IPS =" text this function
    looks for lives).

    Raises ValueError if no metadata line mentions IPS, which would
    mean the file is not a fort.7 file bifpy recognises.
    """
    for line in lines:
        match = re.search(r"IPS\s*=\s*(-?\d+)", line)
        if match:
            return int(match.group(1)) in _STABILITY_AWARE_IPS_VALUES
    raise ValueError(
        "Could not find fort.7's 'IPS =' metadata line; this does not "
        "look like an Auto-07p fort.7 file."
    )


def _parse_point_line(
    line: str, wire_state_count: int, public_state_count: int, stability_is_evaluated: bool,
) -> results.SolutionPoint:
    """Parses one data line of fort.7 (one computed point) into a
    SolutionPoint.

    line is the raw text of the line. wire_state_count
    (_wire_state_count) is how many state-column fields actually sit
    on the line, needed to correctly locate where they end and any
    remaining parameter columns resume; public_state_count
    (_public_state_count, never larger than wire_state_count) is how
    many of those fields bifpy actually exposes as the returned
    SolutionPoint's own state - only different from wire_state_count
    for a handful of state-doubling problem types, where the extra,
    wire-only fields are simply discarded here, attributed to neither
    state nor parameters. stability_is_evaluated is whether this run's problem
    type has stability at all, as determined by
    _stability_is_evaluated.

    A data line's whitespace-separated fields are, in order: the
    branch number, the point number, the raw point type code, the
    label, the value of the first continuation parameter, the solution
    measure, one value per (wire-width) state column, and then the
    values of any remaining continuation parameters (there is more
    than one whenever icu, the argument to
    bifpy.auto._process.run, has more than one entry - for
    example, continuing a periodic orbit's period alongside a model
    parameter). Auto-07p only ever prints the *first* continuation
    parameter's value right after the label - every other one is
    printed at the end of the line, after the state columns, which is
    why this function does not simply read a single contiguous block
    of parameter values.

    Auto-07p itself writes both the branch number and the point
    number as signed values, using their sign for two entirely
    different, unrelated purposes neither of which is really about
    the *value* of either number - see the "Note on Auto-07p's own
    sign convention" paragraphs on bifpy.results.SolutionPoint's
    branch_number and point_number fields for what each sign means.
    This function reads both meanings out (into the returned
    SolutionPoint's stability field) and then discards the sign
    itself, reporting plain positive numbers in branch_number and
    point_number as their own docstrings promise.
    """
    fields = line.split()

    raw_branch_number = int(fields[0])
    raw_point_number = int(fields[1])
    point_type_code = int(fields[2])
    label = int(fields[3])

    first_parameter_field = 4
    solution_measure_field = 5
    first_state_field = 6
    first_remaining_parameter_field = first_state_field + wire_state_count

    first_parameter_value = fields[first_parameter_field]
    solution_measure = fields[solution_measure_field]
    state_values = fields[first_state_field:first_state_field + public_state_count]
    remaining_parameter_values = fields[first_remaining_parameter_field:]

    parameter_values = [first_parameter_value, *remaining_parameter_values]

    if not stability_is_evaluated:
        stability = results.Stability.NOT_EVALUATED
    elif raw_point_number < 0:
        stability = results.Stability.STABLE
    else:
        stability = results.Stability.UNSTABLE

    return results.SolutionPoint(
        branch_number=abs(raw_branch_number),
        point_number=abs(raw_point_number),
        point_type=_point_type_for_code(point_type_code),
        point_type_code=point_type_code,
        label=label,
        parameters=tuple(_parse_fortran_float(value) for value in parameter_values),
        state=tuple(_parse_fortran_float(value) for value in state_values),
        solution_measure=_parse_fortran_float(solution_measure),
        stability=stability,
    )


def parse_fort7(path) -> results.ContinuationResult:
    """Reads an Auto-07p fort.7 file and returns the
    ContinuationResult it describes.

    path is the filesystem path to the fort.7 file to read (a string
    or a pathlib.Path).

    fort.7 mixes two kinds of lines: metadata lines (recording the
    settings the run used, mainly useful for a human inspecting the
    file directly) and data lines, one per computed point. Every
    metadata line begins with "   0" (Auto-07p's own convention);
    this function skips all of them, since bifpy already knows the
    settings it asked Auto-07p to use.

    A single run's fort.7 can hold points from more than one branch:
    whenever Auto-07p finds a genuine branch point, it can - on its
    own, within the same run, not something bifpy has to ask for -
    switch onto the newly-found branch and keep going. This function
    groups points by the branch_number Auto-07p itself reported for
    each one, in the order each branch number is first seen, and
    returns one SolutionBranch per distinct branch_number - not one
    SolutionBranch holding every point regardless of which branch it
    actually belongs to.
    """
    with open(path) as fort7_file:
        lines = fort7_file.readlines()

    public_state_count = _public_state_count(lines)
    wire_state_count = _wire_state_count(lines, public_state_count)
    # Never larger than wire_state_count itself: whenever WRLINE's own
    # NICP-based clamping (see _wire_state_count's own docstring)
    # reduces how many state columns actually made it onto the wire at
    # all, there is nothing left on the line for a larger
    # public_state_count to expose - SolutionPoint.state is genuinely
    # empty for such a point (fort.8 - see attach_periodic_orbits and
    # friends - is the only place a labeled point's own full state
    # still lives in that case).
    public_state_count = min(public_state_count, wire_state_count)
    stability_is_evaluated = _stability_is_evaluated(lines)

    points_by_branch_number = {}
    for line in lines:
        if line.startswith(_METADATA_LINE_PREFIX) or not line.strip():
            continue
        point = _parse_point_line(line, wire_state_count, public_state_count, stability_is_evaluated)
        points_by_branch_number.setdefault(point.branch_number, []).append(point)

    branches = tuple(
        results.SolutionBranch(branch_number=branch_number, points=tuple(points))
        for branch_number, points in points_by_branch_number.items()
    )
    return results.ContinuationResult(branches=branches)


@dataclasses.dataclass(frozen=True)
class _Fort8MeshRecord:
    """A direct, complete transcription of one fort.8 record written by
    Auto-07p's own WRTBV8 (auto/src/bvp.f90) - every one of the 16
    header fields, plus every body field, each in its own named
    attribute - shared by every problem type built on Auto-07p's
    general boundary value problem machinery (periodic orbits,
    HomCont, a periodic wave train, a general boundary value problem,
    and optimization of periodic solutions alike). See
    _read_fort8_bvp_family_record, the only thing that builds one.

    Deliberately not yet wrapped into any one of those problem types'
    own result objects (bifpy.results.PeriodicOrbit,
    BoundaryValueSolution, etc.) - see parse_fort8_periodic_orbits and
    friends for that.
    """

    branch_number: int          # IBR
    point_number: int           # MTOT
    point_type_code: int        # ITP
    label: int                  # LAB
    active_parameter_count: int  # NFPR
    isw: int                      # ISW
    mesh_point_count: int          # NTPL
    values_per_mesh_point: int      # NAR
    restart_record_row_count: int    # NROWPR
    mesh_interval_count: int          # NTST (real value, this family)
    collocation_points_per_interval: int  # NCOL (real value, this family)
    all_parameters_declared_count: int     # NPAR
    internal_parameter_count: int           # NPARI
    original_dimension: int                  # NDM
    ips: int                                  # IPS
    toolbox_private_field: int                 # IPRIV
    normalized_time: tuple[float, ...]
    state: tuple[tuple[float, ...], ...]
    tangent: results.PeriodicOrbitTangent | None
    all_parameters: tuple[float, ...]


def _read_fort8_bvp_family_record(lines, start_line_index):
    """Reads and returns the single fort.8 record (one labeled point's
    full data) starting at lines[start_line_index], as a
    _Fort8MeshRecord, together with the index of the line the next
    record (if any) starts at.

    A record is a header line followed by exactly as many further
    lines as the header's own "NROWPR" field says (see WRTBV8's
    documentation comment in auto/src/bvp.f90 for the full format).
    The header line's whitespace-separated numbers, by position - see
    _Fort8MeshRecord for where each one ends up:

    0: IBR   4: NFPR  8: NROWPR  12: NPARI
    1: MTOT  5: ISW   9: NTST    13: NDM
    2: ITP   6: NTPL  10: NCOL   14: IPS
    3: LAB   7: NAR   11: NPAR   15: IPRIV

    Unlike the algebraic/equilibrium format (see
    _read_fort8_algebraic_record), there is no separate 0/1 "direction
    data present" flag in this header - its presence has to be
    inferred from whether there are more values in the body than the
    mesh and parameter blocks alone would need (see below).

    The body, in order, is: NTPL rows of NAR values each (a
    normalized-time value followed by the NDIM=NAR-1 state values,
    repeated once per mesh point - see bifpy.results.PeriodicOrbit);
    then, if direction data was written, NFPR active-parameter
    indices, then NFPR parameter-tangent values, then NTPL rows of
    NDIM state-tangent values each, one row per mesh point (Auto-07p's
    own ICP/RLDOT/UDOTPS - see bifpy.results.PeriodicOrbitTangent);
    then, always, NPAR parameter values (see
    bifpy.results.SolutionPoint.all_parameters).

    The returned record's own tangent, if not None, is a
    bifpy.results.PeriodicOrbitTangent (a plain, structurally generic
    data holder - a caller building something other than a
    PeriodicOrbit, such as BoundaryValueSolution, reads its three
    fields back out and rewraps them in its own tangent type, the same
    way attach_boundary_value_solutions already does).
    """
    header_fields = lines[start_line_index].split()
    branch_number = int(header_fields[0])
    point_number = int(header_fields[1])
    point_type_code = int(header_fields[2])
    label = int(header_fields[3])
    active_parameter_count = int(header_fields[4])
    isw = int(header_fields[5])
    mesh_point_count = int(header_fields[6])
    values_per_mesh_point = int(header_fields[7])
    body_line_count = int(header_fields[8])
    mesh_interval_count = int(header_fields[9])
    collocation_points_per_interval = int(header_fields[10])
    all_parameters_declared_count = int(header_fields[11])
    internal_parameter_count = int(header_fields[12])
    original_dimension = int(header_fields[13])
    ips = int(header_fields[14])
    toolbox_private_field = int(header_fields[15])
    state_count = values_per_mesh_point - 1

    body_lines = lines[start_line_index + 1:start_line_index + 1 + body_line_count]
    values = [_parse_fortran_float(token) for line in body_lines for token in line.split()]

    mesh_value_count = mesh_point_count * values_per_mesh_point
    mesh_values = values[:mesh_value_count]
    parameter_values = values[-all_parameters_declared_count:]

    # Whatever is left over between the mesh block and the trailing
    # parameter block is the direction data, if any was written - its
    # size is fully determined by active_parameter_count, state_count
    # and mesh_point_count, so its presence can be inferred directly
    # from the token count rather than needing to replicate Auto-07p's
    # own NROWPR-vs-NROWPRSMALL comparison (READSOL, auto/src/io.f90).
    direction_value_count = 2 * active_parameter_count + state_count * mesh_point_count
    middle_values = values[mesh_value_count:len(values) - all_parameters_declared_count]

    normalized_time = []
    state = []
    for mesh_point_index in range(mesh_point_count):
        first = mesh_point_index * values_per_mesh_point
        row = mesh_values[first:first + values_per_mesh_point]
        normalized_time.append(row[0])
        state.append(tuple(row[1:]))

    tangent = None
    if len(middle_values) == direction_value_count:
        position = 0

        def take(count):
            nonlocal position
            chunk = middle_values[position:position + count]
            position += count
            return chunk

        active_parameters = tuple(int(v) for v in take(active_parameter_count))
        parameter_tangent = tuple(take(active_parameter_count))
        state_tangent = []
        for mesh_point_index in range(mesh_point_count):
            state_tangent.append(tuple(take(state_count)))
        tangent = results.PeriodicOrbitTangent(
            active_parameters=active_parameters,
            parameters=parameter_tangent,
            state=tuple(state_tangent),
        )

    next_line_index = start_line_index + 1 + body_line_count
    record = _Fort8MeshRecord(
        branch_number=branch_number,
        point_number=point_number,
        point_type_code=point_type_code,
        label=label,
        active_parameter_count=active_parameter_count,
        isw=isw,
        mesh_point_count=mesh_point_count,
        values_per_mesh_point=values_per_mesh_point,
        restart_record_row_count=body_line_count,
        mesh_interval_count=mesh_interval_count,
        collocation_points_per_interval=collocation_points_per_interval,
        all_parameters_declared_count=all_parameters_declared_count,
        internal_parameter_count=internal_parameter_count,
        original_dimension=original_dimension,
        ips=ips,
        toolbox_private_field=toolbox_private_field,
        normalized_time=tuple(normalized_time),
        state=tuple(state),
        tangent=tangent,
        all_parameters=tuple(parameter_values),
    )
    return record, next_line_index


@dataclasses.dataclass(frozen=True)
class _PointMetadata:
    """The point-level (not orbit-body-specific) metadata every
    parse_fort8_* function hands up to its matching attach_* - every
    fort.8 header field from a _Fort8MeshRecord or _Fort8AlgebraicRecord
    except the orbit-body fields (normalized_time/state/tangent),
    which continue flowing through the existing orbit-building path
    instead. See bifpy.results.SolutionPoint's own fields of these same
    names for what each one means.

    direction_data_present/collocation_slot_reserved/leading_placeholder
    are None when built from a _Fort8MeshRecord - those header/body
    slots hold a different, already-captured meaning there (see
    bifpy.results.SolutionPoint.direction_data_present's own
    docstring). extended_state is likewise None when built from a
    _Fort8MeshRecord - a mesh-based record's own full body already
    flows through the existing orbit-building path (periodic_orbit.state
    and friends), so there is nothing extra for this field to carry
    there (see bifpy.results.SolutionPoint.extended_state's own
    docstring for the one case - _Fort8AlgebraicRecord only - it is
    ever anything other than a plain copy of state).
    """

    extended_state: tuple[float, ...] | None
    all_parameters: tuple[float, ...]
    active_parameter_count: int
    isw: int
    mesh_point_count: int
    values_per_mesh_point: int
    restart_record_row_count: int
    direction_data_present: bool | None
    collocation_slot_reserved: int | None
    all_parameters_declared_count: int
    internal_parameter_count: int
    original_dimension: int
    ips: int
    toolbox_private_field: int
    leading_placeholder: float | None


def _mesh_record_metadata(record):
    """Builds the _PointMetadata for one _Fort8MeshRecord - shared by
    every parse_fort8_* function that reads the WRTBV8-based format
    (periodic orbits, HomCont, general BVP, optimization of periodic
    solutions).
    """
    return _PointMetadata(
        extended_state=None,
        all_parameters=record.all_parameters,
        active_parameter_count=record.active_parameter_count,
        isw=record.isw,
        mesh_point_count=record.mesh_point_count,
        values_per_mesh_point=record.values_per_mesh_point,
        restart_record_row_count=record.restart_record_row_count,
        direction_data_present=None,
        collocation_slot_reserved=None,
        all_parameters_declared_count=record.all_parameters_declared_count,
        internal_parameter_count=record.internal_parameter_count,
        original_dimension=record.original_dimension,
        ips=record.ips,
        toolbox_private_field=record.toolbox_private_field,
        leading_placeholder=None,
    )


_METADATA_FIELD_NAMES = tuple(field.name for field in dataclasses.fields(_PointMetadata))


def _metadata_fields(metadata):
    """Returns the keyword arguments for dataclasses.replace(point, ...)
    that set every field a _PointMetadata carries - _PointMetadata's
    own field names are exactly bifpy.results.SolutionPoint's matching
    field names (all_parameters, active_parameter_count, isw, and so
    on), so this is a straight, mechanical copy, not a remapping.
    All None if metadata is None (no fort.8 record for this point) -
    the same "nothing to attach" case dataclasses.replace(point,
    all_parameters=None) already handled before this refactor.
    """
    if metadata is None:
        return dict.fromkeys(_METADATA_FIELD_NAMES)
    return dataclasses.asdict(metadata)


def parse_fort8_periodic_orbits(path):
    """Reads an Auto-07p fort.8 file, in the format Auto-07p writes
    for periodic-orbit continuations, and returns a pair of dicts,
    both keyed by a labeled point's label (a whole number - see
    bifpy.results.SolutionPoint.label):

    - orbits_by_label maps a label to the bifpy.results.PeriodicOrbit
      its record describes (including its PeriodicOrbitTangent, where
      present - see _read_fort8_bvp_family_record).
    - metadata_by_label maps a label to a _PointMetadata capturing
      every other fort.8 header/body field for that record (see
      bifpy.results.SolutionPoint's fields of the same names as
      _PointMetadata's own, which is what attach_periodic_orbits
      copies these into).

    path is the filesystem path to the fort.8 file to read (a string
    or a pathlib.Path).

    Unlike fort.7, every line of fort.8 is meaningful data - there is
    one record per labeled point, each starting with its own header
    line (see _read_fort8_bvp_family_record), with no separators between records.

    Every problem type built on Auto-07p's general boundary value
    problem machinery shares this exact fort.8 format (periodic
    orbits, HomCont, a periodic wave train, and a general boundary
    value problem alike - all written by the same WRTBV8), but this
    function is specifically the PeriodicOrbit-constructing one: it
    reads each record's own period from its reserved PAR slot
    (bifpy.auto._capi.PERIOD_INDEX), which every problem type reusing it
    (see attach_homoclinic_orbits) happens to always have populated,
    but a general boundary value problem is not required to - see
    parse_fort8_boundary_value_solutions instead for that one, which
    reads the exact same records but does not assume a period exists
    at all.
    """
    with open(path) as fort8_file:
        lines = fort8_file.readlines()

    orbits_by_label = {}
    metadata_by_label = {}
    line_index = 0
    while line_index < len(lines):
        record, line_index = _read_fort8_bvp_family_record(lines, line_index)
        orbits_by_label[record.label] = results.PeriodicOrbit(
            period=record.all_parameters[_capi.PERIOD_INDEX - 1],
            normalized_time=record.normalized_time,
            state=record.state,
            mesh_interval_count=record.mesh_interval_count,
            collocation_points_per_interval=record.collocation_points_per_interval,
            tangent=record.tangent,
        )
        metadata_by_label[record.label] = _mesh_record_metadata(record)

    return orbits_by_label, metadata_by_label


def parse_fort8_optimality_orbits(path):
    """Reads an Auto-07p fort.8 file, in the format Auto-07p writes
    for optimization-of-periodic-solutions continuations
    (bifpy.auto._capi.IPS_OPTIMIZATION_OF_PERIODIC_SOLUTIONS), and returns a
    pair of dicts, both keyed by a labeled point's label (a whole
    number - see bifpy.results.SolutionPoint.label):

    - orbits_by_label maps a label to the bifpy.results.OptimalityOrbit
      its record describes (including its OptimalityOrbitTangent,
      where present - see _read_fort8_bvp_family_record).
    - metadata_by_label maps a label to a _PointMetadata capturing
      every other fort.8 header/body field for that record - see
      parse_fort8_periodic_orbits's own docstring for what this holds.

    path is the filesystem path to the fort.8 file to read (a string
    or a pathlib.Path).

    Reads each record's own period the same way parse_fort8_periodic_orbits
    does (this problem type's own AP%NPAR floor - see
    bifpy.auto._capi.IPS_OPTIMIZATION_OF_PERIODIC_SOLUTIONS's own docstring
    - already guarantees PERIOD_INDEX is populated) - the only real
    difference from that function is which bifpy.results type each
    record gets wrapped into, since OptimalityOrbit.state is twice as
    long as PeriodicOrbit.state's own would be for the same orbit (see
    OptimalityOrbit's own docstring for why this is not simply reused).
    """
    with open(path) as fort8_file:
        lines = fort8_file.readlines()

    orbits_by_label = {}
    metadata_by_label = {}
    line_index = 0
    while line_index < len(lines):
        record, line_index = _read_fort8_bvp_family_record(lines, line_index)
        tangent = record.tangent
        orbits_by_label[record.label] = results.OptimalityOrbit(
            period=record.all_parameters[_capi.PERIOD_INDEX - 1],
            normalized_time=record.normalized_time,
            state=record.state,
            mesh_interval_count=record.mesh_interval_count,
            collocation_points_per_interval=record.collocation_points_per_interval,
            tangent=(
                results.OptimalityOrbitTangent(
                    active_parameters=tangent.active_parameters,
                    parameters=tangent.parameters,
                    state=tangent.state,
                )
                if tangent is not None else None
            ),
        )
        metadata_by_label[record.label] = _mesh_record_metadata(record)

    return orbits_by_label, metadata_by_label


def parse_fort8_boundary_value_solutions(path):
    """Reads an Auto-07p fort.8 file, in the format Auto-07p writes
    for a general boundary value problem
    (bifpy.auto._capi.IPS_GENERAL_BVP/IPS_GENERAL_BVP_WITH_FLOQUET_MULTIPLIERS)
    - the exact same format parse_fort8_periodic_orbits reads (see its
    own docstring for why this is nonetheless a separate function) -
    and returns a pair of dicts, both keyed by a labeled point's label
    (a whole number - see bifpy.results.SolutionPoint.label):

    - solutions_by_label maps a label to the
      bifpy.results.BoundaryValueSolution its record describes
      (including its BoundaryValueSolutionTangent, where present).
    - metadata_by_label maps a label to a _PointMetadata capturing
      every other fort.8 header/body field for that record - see
      parse_fort8_periodic_orbits's own docstring for what this holds.

    path is the filesystem path to the fort.8 file to read (a string
    or a pathlib.Path).
    """
    with open(path) as fort8_file:
        lines = fort8_file.readlines()

    solutions_by_label = {}
    metadata_by_label = {}
    line_index = 0
    while line_index < len(lines):
        record, line_index = _read_fort8_bvp_family_record(lines, line_index)
        tangent = record.tangent
        solutions_by_label[record.label] = results.BoundaryValueSolution(
            normalized_time=record.normalized_time,
            state=record.state,
            mesh_interval_count=record.mesh_interval_count,
            collocation_points_per_interval=record.collocation_points_per_interval,
            tangent=(
                results.BoundaryValueSolutionTangent(
                    active_parameters=tangent.active_parameters,
                    parameters=tangent.parameters,
                    state=tangent.state,
                )
                if tangent is not None else None
            ),
        )
        metadata_by_label[record.label] = _mesh_record_metadata(record)

    return solutions_by_label, metadata_by_label


def attach_periodic_orbits(continuation_result, orbits_by_label, metadata_by_label):
    """Returns a new bifpy.results.ContinuationResult, equivalent to
    continuation_result but with each labeled SolutionPoint's
    periodic_orbit, all_parameters and every other fort.8-header-
    derived field set from orbits_by_label and metadata_by_label (see
    parse_fort8_periodic_orbits), for every label those dicts actually
    have data for.

    continuation_result and the two dicts are left unmodified -
    bifpy.results objects are immutable, so this builds and returns a
    new ContinuationResult rather than changing the one passed in.
    """
    new_branches = []
    for branch in continuation_result.branches:
        new_points = []
        for point in branch.points:
            orbit = orbits_by_label.get(point.label)
            metadata = metadata_by_label.get(point.label)
            if orbit is not None or metadata is not None:
                point = dataclasses.replace(
                    point, periodic_orbit=orbit, **_metadata_fields(metadata),
                )
            new_points.append(point)
        new_branches.append(dataclasses.replace(branch, points=tuple(new_points)))

    return dataclasses.replace(continuation_result, branches=tuple(new_branches))


def attach_optimality_orbits(continuation_result, orbits_by_label, metadata_by_label):
    """Returns a new bifpy.results.ContinuationResult, equivalent to
    continuation_result but with each labeled SolutionPoint's
    optimality_orbit, all_parameters and every other fort.8-header-
    derived field set from orbits_by_label and metadata_by_label (see
    parse_fort8_optimality_orbits), for every label those dicts
    actually have data for.

    The tangent data on each orbit is kept, not dropped, the same way
    attach_boundary_value_solutions keeps it - bifpy.auto._process.
    restart needs it to restart from a located extremum
    at all (in particular, for Auto-07p's own branch-switching onto
    the family with nonzero adjoint variables - see
    bifpy.results.OptimalityOrbitTangent's own docstring).

    continuation_result and the two dicts are left unmodified -
    bifpy.results objects are immutable, so this builds and returns a
    new ContinuationResult rather than changing the one passed in.
    """
    new_branches = []
    for branch in continuation_result.branches:
        new_points = []
        for point in branch.points:
            orbit = orbits_by_label.get(point.label)
            metadata = metadata_by_label.get(point.label)
            if orbit is not None or metadata is not None:
                point = dataclasses.replace(
                    point, optimality_orbit=orbit, **_metadata_fields(metadata),
                )
            new_points.append(point)
        new_branches.append(dataclasses.replace(branch, points=tuple(new_points)))

    return dataclasses.replace(continuation_result, branches=tuple(new_branches))


def attach_homoclinic_orbits(continuation_result, orbits_by_label, metadata_by_label):
    """Returns a new bifpy.results.ContinuationResult, equivalent to
    continuation_result but with each labeled SolutionPoint's
    homoclinic_orbit, all_parameters and every other fort.8-header-
    derived field set from orbits_by_label and metadata_by_label - the
    exact same pair of dicts parse_fort8_periodic_orbits returns (a
    HomCont continuation's fort.8 uses the identical format periodic
    orbits do - both are written by auto/src/bvp.f90's WRTBV8 - see
    bifpy.results.HomoclinicOrbit's own docstring for why this
    function still exists separately from attach_periodic_orbits
    rather than just reusing it directly: calling a homoclinic orbit's
    own length in time a "period" would be a real domain error, not
    just a naming preference), for every label those dicts actually
    have data for.

    The tangent data on each orbit is kept, not dropped, the same way
    attach_boundary_value_solutions keeps it - bifpy.auto._process.
    restart needs it for a HomCont restart the same way
    it needs PeriodicOrbit.tangent for a periodic-orbit one.

    continuation_result and the two dicts are left unmodified -
    bifpy.results objects are immutable, so this builds and returns a
    new ContinuationResult rather than changing the one passed in.
    """
    homoclinic_orbits_by_label = {
        label: results.HomoclinicOrbit(
            truncation_length=orbit.period,
            normalized_time=orbit.normalized_time,
            state=orbit.state,
            mesh_interval_count=orbit.mesh_interval_count,
            collocation_points_per_interval=orbit.collocation_points_per_interval,
            tangent=(
                results.HomoclinicOrbitTangent(
                    active_parameters=orbit.tangent.active_parameters,
                    parameters=orbit.tangent.parameters,
                    state=orbit.tangent.state,
                )
                if orbit.tangent is not None else None
            ),
        )
        for label, orbit in orbits_by_label.items()
    }

    new_branches = []
    for branch in continuation_result.branches:
        new_points = []
        for point in branch.points:
            orbit = homoclinic_orbits_by_label.get(point.label)
            metadata = metadata_by_label.get(point.label)
            if orbit is not None or metadata is not None:
                point = dataclasses.replace(
                    point, homoclinic_orbit=orbit, **_metadata_fields(metadata),
                )
            new_points.append(point)
        new_branches.append(dataclasses.replace(branch, points=tuple(new_points)))

    return dataclasses.replace(continuation_result, branches=tuple(new_branches))


def attach_boundary_value_solutions(continuation_result, solutions_by_label, metadata_by_label):
    """Returns a new bifpy.results.ContinuationResult, equivalent to
    continuation_result but with each labeled SolutionPoint's
    boundary_value_solution, all_parameters and every other fort.8-
    header-derived field set from solutions_by_label and
    metadata_by_label (see parse_fort8_boundary_value_solutions), for
    every label those dicts actually have data for.

    Unlike attach_homoclinic_orbits, the tangent data on each solution
    is kept, not dropped - bifpy.auto._process.restart needs
    it for a general-BVP restart the same way it needs
    PeriodicOrbit.tangent for a periodic-orbit one.

    continuation_result and the two dicts are left unmodified -
    bifpy.results objects are immutable, so this builds and returns a
    new ContinuationResult rather than changing the one passed in.
    """
    new_branches = []
    for branch in continuation_result.branches:
        new_points = []
        for point in branch.points:
            solution = solutions_by_label.get(point.label)
            metadata = metadata_by_label.get(point.label)
            if solution is not None or metadata is not None:
                point = dataclasses.replace(
                    point, boundary_value_solution=solution, **_metadata_fields(metadata),
                )
            new_points.append(point)
        new_branches.append(dataclasses.replace(branch, points=tuple(new_points)))

    return dataclasses.replace(continuation_result, branches=tuple(new_branches))


# Auto-07p wraps long vectors in its own fort.8 output at these widths
# (WRTSP8's FORMAT(4X,7ES19.10E3) for real-valued vectors, and
# FORMAT(20I5) for the one integer-valued vector, the list of active
# parameter indices) - see write_restart_record, which reproduces this
# wrapping exactly so the record's NROWPR header field (how many body
# lines follow) is correct. Reading does not actually depend on this -
# Auto-07p's own reader (READSOL, auto/src/io.f90) uses list-directed
# reads throughout, which do not care how values are split across
# lines - but writing a record whose NROWPR field disagrees with its
# actual line count would corrupt Auto-07p's ability to skip over it
# while scanning for a different label (see FINDLB, same file).
_REAL_VALUES_PER_LINE = 7
_PARAMETER_INDICES_PER_LINE = 20


@dataclasses.dataclass(frozen=True)
class _Fort8AlgebraicRecord:
    """A direct, complete transcription of one fort.8 record written by
    Auto-07p's own WRTSP8 (auto/src/ae.f90) - every one of the 16
    header fields, plus every body field, each in its own named
    attribute - the format Auto-07p writes for algebraic and
    equilibrium continuations. See _read_fort8_algebraic_record, the
    only thing that builds one.

    Deliberately not yet wrapped into bifpy.results.SolutionPoint - see
    parse_fort8_algebraic_data for that.
    """

    branch_number: int          # IBR
    point_number: int           # MTOT
    point_type_code: int        # ITP
    label: int                  # LAB
    active_parameter_count: int  # NFPR
    isw: int                      # ISW
    mesh_point_count: int          # NTPL (always 1 for this family)
    values_per_mesh_point: int      # NAR
    restart_record_row_count: int    # NROWPR
    direction_data_present: bool      # NTST-slot, reused as a flag here
    collocation_slot_reserved: int     # NCOL-slot (always 0 for this family)
    all_parameters_declared_count: int  # NPAR
    internal_parameter_count: int        # NPARI
    original_dimension: int               # NDM
    ips: int                               # IPS
    toolbox_private_field: int              # IPRIV
    leading_placeholder: float               # body's always-0.0 "T" value
    extended_state: tuple[float, ...]        # the body's own state row - see bifpy.results.SolutionPoint.extended_state
    tangent: results.Tangent | None
    all_parameters: tuple[float, ...]


def _read_fort8_algebraic_record(lines, start_line_index):
    """Reads and returns the single fort.8 record (one labeled point's
    tangent data and full parameter vector) starting at
    lines[start_line_index], as a _Fort8AlgebraicRecord, together with
    the index of the line the next record (if any) starts at.

    This is the format Auto-07p writes for algebraic and equilibrium
    continuations (WRTSP8 in auto/src/ae.f90) - unrelated to, and not
    interchangeable with, the format _read_fort8_bvp_family_record
    reads (WRTBV8 in auto/src/bvp.f90): several header fields hold
    different kinds of information depending on which of the two a
    given fort.8 file was written by, in particular the field at index
    9, which counts mesh points for a periodic orbit but is instead a
    plain 0/1 flag here (whether this record's tangent data was
    written at all).

    A record is a header line (16 whitespace-separated numbers)
    followed by exactly as many further lines as the header's 9th
    number (NROWPR) says. The header line's whitespace-separated
    numbers, by position - see _Fort8AlgebraicRecord for where each
    one ends up:

    0: IBR   4: NFPR  8: NROWPR  12: NPARI
    1: MTOT  5: ISW   9: direction-data-present flag  13: NDM
    2: ITP   6: NTPL (always 1)  10: NCOL-slot (always 0)  14: IPS
    3: LAB   7: NAR   11: NPAR   15: IPRIV

    The body, in order, is: one row of NAR values (an always-zero
    leading value Auto-07p calls "T", followed by NAR-1 state values -
    see extended_state below for why this can be more than the
    model's own declared ndim); then, only if field 9 above is 1: NFPR
    active-parameter indices, then NFPR parameter-tangent values, then
    NAR-1 state-tangent values (see bifpy.results.Tangent); then,
    always, NPAR parameter values.

    The returned record's own tangent is None if field 9 above was 0
    (see bifpy.results.SolutionPoint.tangent); all_parameters and
    extended_state are always present (all_parameters is the record's
    trailing NPAR values, unconditionally written - see
    bifpy.results.SolutionPoint.all_parameters; extended_state is the
    leading NAR-1 state values just described - see
    bifpy.results.SolutionPoint.extended_state for why this is not
    simply skipped as "already available from fort.7", despite
    coinciding with fort.7's own state for most problem types).
    """
    header_fields = lines[start_line_index].split()
    branch_number = int(header_fields[0])
    point_number = int(header_fields[1])
    point_type_code = int(header_fields[2])
    label = int(header_fields[3])
    active_parameter_count = int(header_fields[4])
    isw = int(header_fields[5])
    mesh_point_count = int(header_fields[6])
    values_per_mesh_point = int(header_fields[7])
    body_line_count = int(header_fields[8])
    tangent_was_written = int(header_fields[9]) != 0
    collocation_slot_reserved = int(header_fields[10])
    all_parameters_declared_count = int(header_fields[11])
    internal_parameter_count = int(header_fields[12])
    original_dimension = int(header_fields[13])
    ips = int(header_fields[14])
    toolbox_private_field = int(header_fields[15])
    state_count = values_per_mesh_point - 1

    body_lines = lines[start_line_index + 1:start_line_index + 1 + body_line_count]
    tokens = [token for line in body_lines for token in line.split()]

    position = 0

    def take(count):
        nonlocal position
        values = tokens[position:position + count]
        position += count
        return values

    leading_placeholder = _parse_fortran_float(take(1)[0])
    extended_state = tuple(_parse_fortran_float(value) for value in take(state_count))

    tangent = None
    if tangent_was_written:
        active_parameters = tuple(int(value) for value in take(active_parameter_count))
        parameter_tangent = tuple(_parse_fortran_float(value) for value in take(active_parameter_count))
        state_tangent = tuple(_parse_fortran_float(value) for value in take(state_count))
        tangent = results.Tangent(
            active_parameters=active_parameters,
            parameters=parameter_tangent,
            state=state_tangent,
        )

    # The record's PAR block holds every one of the model's parameter
    # values (settings["npar"] of them), not just the ones being
    # continued - unlike fort.7's parameters column, which (already
    # parsed by parse_fort7 into SolutionPoint.parameters) only ever
    # has one value per icu entry. This is the one place bifpy reads
    # the value of a parameter that was held fixed throughout a run -
    # see bifpy.results.SolutionPoint.all_parameters.
    all_parameters = tuple(_parse_fortran_float(value) for value in take(all_parameters_declared_count))

    next_line_index = start_line_index + 1 + body_line_count
    record = _Fort8AlgebraicRecord(
        branch_number=branch_number,
        point_number=point_number,
        point_type_code=point_type_code,
        label=label,
        active_parameter_count=active_parameter_count,
        isw=isw,
        mesh_point_count=mesh_point_count,
        values_per_mesh_point=values_per_mesh_point,
        restart_record_row_count=body_line_count,
        direction_data_present=tangent_was_written,
        collocation_slot_reserved=collocation_slot_reserved,
        all_parameters_declared_count=all_parameters_declared_count,
        internal_parameter_count=internal_parameter_count,
        original_dimension=original_dimension,
        ips=ips,
        toolbox_private_field=toolbox_private_field,
        leading_placeholder=leading_placeholder,
        extended_state=extended_state,
        tangent=tangent,
        all_parameters=all_parameters,
    )
    return record, next_line_index


def parse_fort8_algebraic_data(path):
    """Reads an Auto-07p fort.8 file, in the format Auto-07p writes
    for algebraic and equilibrium continuations, and returns a pair of
    dicts, both keyed by a labeled point's label (a whole number - see
    bifpy.results.SolutionPoint.label):

    - tangents_by_label maps a label to the bifpy.results.Tangent its
      record describes.
    - metadata_by_label maps a label to a _PointMetadata capturing
      every other fort.8 header/body field for that record, including
      all_parameters (every one of the model's parameter values at
      that point - see bifpy.results.SolutionPoint.all_parameters) -
      see bifpy.results.SolutionPoint's fields of the same names as
      _PointMetadata's own, which is what attach_algebraic_data copies
      these into.

    path is the filesystem path to the fort.8 file to read (a string
    or a pathlib.Path).

    A label is absent from tangents_by_label if its record did not
    include tangent data (see _read_fort8_algebraic_record) - in
    practice this does not happen for a continuation bifpy itself ran,
    since bifpy always asks Auto-07p to write it. Every label is
    always present in metadata_by_label, since a record's other
    fields are always written regardless.
    """
    with open(path) as fort8_file:
        lines = fort8_file.readlines()

    tangents_by_label = {}
    metadata_by_label = {}
    line_index = 0
    while line_index < len(lines):
        record, line_index = _read_fort8_algebraic_record(lines, line_index)
        if record.tangent is not None:
            tangents_by_label[record.label] = record.tangent
        metadata_by_label[record.label] = _PointMetadata(
            extended_state=record.extended_state,
            all_parameters=record.all_parameters,
            active_parameter_count=record.active_parameter_count,
            isw=record.isw,
            mesh_point_count=record.mesh_point_count,
            values_per_mesh_point=record.values_per_mesh_point,
            restart_record_row_count=record.restart_record_row_count,
            direction_data_present=record.direction_data_present,
            collocation_slot_reserved=record.collocation_slot_reserved,
            all_parameters_declared_count=record.all_parameters_declared_count,
            internal_parameter_count=record.internal_parameter_count,
            original_dimension=record.original_dimension,
            ips=record.ips,
            toolbox_private_field=record.toolbox_private_field,
            leading_placeholder=record.leading_placeholder,
        )

    return tangents_by_label, metadata_by_label


def attach_algebraic_data(continuation_result, tangents_by_label, metadata_by_label):
    """Returns a new bifpy.results.ContinuationResult, equivalent to
    continuation_result but with each labeled SolutionPoint's tangent,
    all_parameters and every other fort.8-header-derived field set
    from tangents_by_label and metadata_by_label (see
    parse_fort8_algebraic_data), for every label those dicts actually
    have data for.

    continuation_result and the two dicts are left unmodified -
    bifpy.results objects are immutable, so this builds and returns a
    new ContinuationResult rather than changing the one passed in.
    """
    new_branches = []
    for branch in continuation_result.branches:
        new_points = []
        for point in branch.points:
            tangent = tangents_by_label.get(point.label)
            metadata = metadata_by_label.get(point.label)
            if tangent is not None or metadata is not None:
                point = dataclasses.replace(
                    point, tangent=tangent, **_metadata_fields(metadata),
                )
            new_points.append(point)
        new_branches.append(dataclasses.replace(branch, points=tuple(new_points)))

    return dataclasses.replace(continuation_result, branches=tuple(new_branches))


def _wrapped_lines(tokens, values_per_line):
    """Splits tokens (a list of strings) into lines of at most
    values_per_line whitespace-separated values each, matching how
    Auto-07p itself wraps a long vector across several lines (see
    _REAL_VALUES_PER_LINE/_PARAMETER_INDICES_PER_LINE). Returns an
    empty list for an empty input - zero values need zero lines.
    """
    return [
        " ".join(tokens[start:start + values_per_line])
        for start in range(0, len(tokens), values_per_line)
    ]


def _restart_float(value):
    """Formats value the way Auto-07p's own WRTSP8 (auto/src/ae.f90)
    and WRTBV8 (auto/src/bvp.f90) do, FORMAT(...,7ES19.10E3) - one
    leading nonzero digit, a decimal point, ten more fraction digits,
    and a signed exponent: 11 significant digits, not Python's own
    repr()'s full ~17-digit double precision.

    This is a deliberate loss of precision relative to what Python
    already has in memory, matching a real, load-bearing side effect
    of Auto-07p's own restart-file format, not just an arbitrary
    choice of significant digits: Auto-07p's own restart mechanism
    always round-trips a point's state and tangent through this exact
    11-digit text representation (even within a single interactive
    session - fort.8 is a real file on disk, not an in-memory object),
    so every subsequent restart computation Auto-07p itself performs
    already includes this exact rounding, every time. Writing full
    double precision instead - which repr() would do - keeps
    information Auto-07p's own restart never actually has, which
    silently suppressed the small, genuine round-off that a real
    Auto-07p restart introduces. For most models this makes no
    practical difference; for a point that lies exactly on an
    invariant subspace (a symmetric pitchfork bifurcation's own branch
    point, for example - see
    examples/auto/complex_bratu_pitchfork_continuation.py's own
    docstring), that round-off is exactly what symmetry-breaks Auto-
    07p's own branch-switching corrector enough to move onto the new
    branch at all - full double precision preserves the exact
    invariant-subspace value instead, and the corrector then has
    nothing to break the symmetry with.
    """
    return f"{value:.10E}"


def write_restart_record(point, ips, path):
    """Writes one Auto-07p restart-file record for point to path, in
    exactly the format Auto-07p's own WRTSP8 (auto/src/ae.f90) writes
    for a labeled point of an algebraic or equilibrium continuation -
    matching WRTSP8 field-for-field, and matching what FINDLB/READSOL
    (auto/src/io.f90, the routines that read it back in) expect. See
    tests/test_restart.py for an end-to-end check against
    Auto-07p's own analytic answer for a fold-locus continuation of the
    cusp normal form, matching to 5 significant figures.

    Every field this function writes comes straight from point (and
    ips) - a real, meaningful value read back out of the fort.8 record
    point itself was parsed from, not a placeholder or an omission for
    being "unnecessary". In particular, the body's own state row is
    point.extended_state, not point.state: the two coincide for most
    problem types, but point.extended_state is the one guaranteed to
    match NAR/NTPL and the original record's own body length exactly
    (see bifpy.results.SolutionPoint.extended_state's own docstring
    for the one case - IPS_OPTIMIZATION with more than two free
    parameters - where a real difference matters, and why point.state
    alone would silently discard information Auto-07p's own restart
    genuinely needs back). NTPL/NAR/NROWPR are still computed fresh
    from what is actually about to be written (not replayed from
    point.mesh_point_count/point.values_per_mesh_point) purely so a
    test can catch a mismatch between the two, the same reasoning
    row_count's own computation below already documents - not because
    the two are expected to differ now.

    point must be a labeled point (see
    bifpy.results.SolutionPoint.is_labeled) from an algebraic or
    equilibrium continuation, with every field a fort.8 record for
    that family carries already populated (tangent, all_parameters,
    extended_state, active_parameter_count, isw, mesh_point_count,
    values_per_mesh_point, direction_data_present,
    collocation_slot_reserved, all_parameters_declared_count,
    internal_parameter_count, original_dimension,
    toolbox_private_field, leading_placeholder) - true for every
    labeled point bifpy itself produces for an algebraic or
    equilibrium continuation. Raises ValueError if any is None.

    ips is the Auto-07p problem type to write into this record's own
    IPS field (bifpy.auto._capi.IPS_ALGEBRAIC_SYSTEM or IPS_EQUILIBRIUM
    - the only two problem types that share this file format) -
    supplied by the caller rather than read from point.ips, since it
    is meaningful for Auto-07p to read back on a restart
    (auto/src/homcont.f90's own GETIPS3) and the caller is in the best
    position to know it precisely - see
    bifpy.auto._process.restart's own source_ips, which
    is not always identical to the target run's settings["ips"] (the
    Hopf branch-switch case).

    path is the filesystem path to write to (a string or a
    pathlib.Path) - overwritten if it already exists. See
    bifpy.auto._process.restart, the only caller that needs
    this function: it always writes to a fresh temporary directory's
    fort.3, the file Auto-07p's own restart mechanism reads from by
    default.
    """
    required_fields = (
        "tangent", "all_parameters", "extended_state", "active_parameter_count", "isw",
        "mesh_point_count", "values_per_mesh_point", "direction_data_present",
        "collocation_slot_reserved", "all_parameters_declared_count",
        "internal_parameter_count", "original_dimension",
        "toolbox_private_field", "leading_placeholder",
    )
    missing_fields = [name for name in required_fields if getattr(point, name) is None]
    if missing_fields:
        raise ValueError(
            f"Cannot write a restart record for a point missing "
            f"{', '.join(missing_fields)} (None) - restarting a "
            f"continuation needs every field a fort.8 record for an "
            f"algebraic or equilibrium continuation carries, including "
            f"the direction Auto-07p computed when it first found this "
            f"point and the value of every one of the model's "
            f"parameters at that point, including ones not being "
            f"continued. Every labeled point bifpy itself produces for "
            f"an algebraic or equilibrium continuation already has all "
            f"of these populated; this should only happen for a point "
            f"built some other way."
        )

    state_count = len(point.extended_state)

    # Matches WRTSP8's own NROWPR arithmetic exactly (see ae.f90):
    # one block of lines for the state row, one for the parameter
    # values, and (a labeled point bifpy itself produces always has
    # tangent data, so this function always includes it) one block
    # each for the active-parameter indices, the parameter-tangent
    # values and the state-tangent values. Computed fresh from the
    # data actually about to be written (not read back from
    # point.restart_record_row_count, the original record's own row
    # count) so that a mismatch between the two - which would mean
    # this function's own output no longer matches Auto-07p's real
    # line-wrapping rules - is something a test can actually catch,
    # rather than being silently papered over by trusting the old
    # value.
    row_count = (
        state_count // _REAL_VALUES_PER_LINE + 1
        + (point.all_parameters_declared_count + 6) // _REAL_VALUES_PER_LINE
        + (point.active_parameter_count + 19) // _PARAMETER_INDICES_PER_LINE
        + (point.active_parameter_count + 6) // _REAL_VALUES_PER_LINE
        + (state_count + 6) // _REAL_VALUES_PER_LINE
    )
    # NTPL/NAR below are deliberately NOT point.mesh_point_count/
    # point.values_per_mesh_point (unlike every other field here) -
    # both are instead derived from state_count (point.extended_state's
    # own length) just above, the same as NROWPR. The two normally
    # coincide, but deriving fresh from what is actually about to be
    # written (rather than replaying the original record's own stored
    # values) is what lets a test actually catch a mismatch, rather
    # than silently trusting a value this function itself did not
    # verify. This distinction used to matter for real: before
    # point.extended_state existed, this function's own body only ever
    # had point.state's own values to write (always exactly the
    # model's own declared ndim), which is genuinely shorter than the
    # original record's own NAR for a problem type whose internal
    # state is larger (IPS_PARABOLIC_WAVES's own travelling-wave ODE
    # reduction; IPS_OPTIMIZATION once more than two parameters are
    # free - see bifpy.results.SolutionPoint.extended_state) - writing
    # the old, larger NAR back then while the body still only had the
    # shorter values produced a header that lied about its own body's
    # length, which is exactly the kind of self-inconsistent record
    # FINDLB/READSOL cannot read back (confirmed - this exact mismatch
    # corrupted a real restart here before that fix was written). Now
    # that the body writes point.extended_state's own full values,
    # state_count and the original record's own NAR agree again in
    # every case that matters for a restart to succeed.

    # Field widths match WRTSP8's own FORMAT(6I6,I8,I6,I8,7I5) exactly
    # (ae.f90) - not just any sufficiently-wide layout. Auto-07p reads
    # this whole line into a fixed CHARACTER(100) buffer (FINDLB,
    # io.f90) before parsing it; a wider-than-necessary rendering of
    # the same 16 values (for example, evenly spacing them all to a
    # generous fixed width) can silently exceed 100 characters and get
    # truncated, discarding the trailing fields entirely - a real bug
    # this function's own tests caught before this comment was
    # written. Matching Auto-07p's own widths keeps the line at
    # exactly 93 characters, safely under that limit (and also safely
    # over the 73-character threshold, elsewhere in FINDLB, that
    # selects the 16-field parse this function relies on rather than
    # a legacy 12-field one).
    header_fields = [
        (point.branch_number, 6),                # IBR
        (point.point_number, 6),                 # MTOT
        (point.point_type_code, 6),               # ITP
        (point.label, 6),                          # LAB
        (point.active_parameter_count, 6),          # NFPR
        (point.isw, 6),                              # ISW
        (1, 8),                                       # NTPL - see comment on row_count above
        (state_count + 1, 6),                          # NAR = NDIM + 1 - likewise
        (row_count, 8),                                 # NROWPR
        (int(point.direction_data_present), 5),          # tangent-data-present flag
        (point.collocation_slot_reserved, 5),              # unused BVP-family slot
        (point.all_parameters_declared_count, 5),           # NPAR
        (point.internal_parameter_count, 5),                 # NPARI
        (point.original_dimension, 5),                        # NDM
        (ips, 5),                                              # IPS
        (point.toolbox_private_field, 5),                       # IPRIV
    ]

    with open(path, "w") as restart_file:
        header_line = "".join(f"{value:{width}d}" for value, width in header_fields)
        restart_file.write(header_line + "\n")

        state_row = [
            _restart_float(point.leading_placeholder),
            *(_restart_float(value) for value in point.extended_state),
        ]
        for line in _wrapped_lines(state_row, _REAL_VALUES_PER_LINE):
            restart_file.write(line + "\n")

        indices = [str(index) for index in point.tangent.active_parameters]
        for line in _wrapped_lines(indices, _PARAMETER_INDICES_PER_LINE):
            restart_file.write(line + "\n")

        parameter_tangent = [_restart_float(value) for value in point.tangent.parameters]
        for line in _wrapped_lines(parameter_tangent, _REAL_VALUES_PER_LINE):
            restart_file.write(line + "\n")

        state_tangent = [_restart_float(value) for value in point.tangent.state]
        for line in _wrapped_lines(state_tangent, _REAL_VALUES_PER_LINE):
            restart_file.write(line + "\n")

        all_parameters = [_restart_float(value) for value in point.all_parameters]
        for line in _wrapped_lines(all_parameters, _REAL_VALUES_PER_LINE):
            restart_file.write(line + "\n")


def write_periodic_orbit_restart_record(point, ips, path):
    """Writes one Auto-07p restart-file record for point to path, in
    exactly the format Auto-07p's own WRTBV8 (auto/src/bvp.f90) writes
    for a labeled point of a periodic-orbit continuation - matching
    WRTBV8 field-for-field. See tests/test_restart.py for
    an end-to-end check against a known closed-form fold-of-periodic-
    orbits locus (bifpy.auto._process.restart's own docstring
    explains why periodic-orbit restarts need two calls).

    Unlike write_restart_record's format, the tangent data here is not
    optional: Auto-07p's own extended-system setup for this problem
    family uses it directly, so omitting or zeroing it converges to a
    different, incorrect point - point.periodic_orbit.tangent must be
    populated, not just point.all_parameters. Also unlike that format:
    each mesh point's row (of the main state, and of the state-tangent)
    must be written on its own line(s), never combined with an
    adjacent mesh point's values onto the same physical line, even
    when a row's own value count would not otherwise fill a line:
    Auto-07p's own reader reads one mesh point per list-directed READ
    statement, which starts a fresh line every time regardless of how
    many values the previous statement's line had left over.

    point must be a labeled point (see
    bifpy.results.SolutionPoint.is_labeled) whose periodic_orbit,
    periodic_orbit.tangent and all_parameters fields are all already
    populated (see bifpy.results.PeriodicOrbit, PeriodicOrbitTangent
    and SolutionPoint.all_parameters) - true for every labeled point
    bifpy itself produces for a periodic-orbit continuation. Raises
    ValueError if any is None (checked here directly) or if any of the
    other fort.8-header-derived fields this format also needs are None
    (checked by _write_mesh_restart_record, shared by every mesh-family
    writer).

    ips is the Auto-07p problem type point belongs to
    (bifpy.auto._capi.IPS_PERIODIC_ORBIT).

    path is the filesystem path to write to (a string or a
    pathlib.Path) - overwritten if it already exists. See
    bifpy.auto._process.restart, the only caller that needs
    this function.
    """
    orbit = point.periodic_orbit
    if orbit is None or orbit.tangent is None or point.all_parameters is None:
        raise ValueError(
            "Cannot write a restart record for a point missing periodic "
            "orbit, tangent or all_parameters data (point.periodic_orbit"
            "/.tangent/point.all_parameters is None) - restarting a "
            "periodic-orbit continuation needs the orbit's full shape, "
            "the direction Auto-07p computed when it first found this "
            "point, and the value of every one of the model's "
            "parameters at that point, including ones not being "
            "continued. Every labeled point bifpy itself produces for a "
            "periodic-orbit continuation already has all three "
            "populated; this should only happen for a point built some "
            "other way."
        )
    _write_mesh_restart_record(orbit, point, ips, path)


def write_optimality_orbit_restart_record(point, ips, path):
    """Writes one Auto-07p restart-file record for point to path, in
    exactly the same WRTBV8-based format write_periodic_orbit_restart_record
    writes - see that function's own docstring for the format itself
    (identical here field for field; an optimization-of-periodic-
    solutions continuation uses the exact same underlying Auto-07p
    mechanism a periodic-orbit continuation does - see
    bifpy.results.OptimalityOrbit's own docstring for why this is
    nonetheless a separate function rather than that one reused
    directly).

    This is what makes Auto-07p's own branch-switching at a located
    extremum possible at all (the manual's own "ops" demo Run 4,
    isw=ISW_SPECIAL_POINT_LOCUS negated - a plain restart
    call with a negative isw): without this, there is no way to
    restart from a point this problem type itself produced.

    point must be a labeled point (see
    bifpy.results.SolutionPoint.is_labeled) whose optimality_orbit,
    optimality_orbit.tangent and all_parameters fields are all already
    populated (see bifpy.results.OptimalityOrbit, OptimalityOrbitTangent
    and SolutionPoint.all_parameters) - true for every labeled point
    bifpy itself produces for an optimization-of-periodic-solutions
    continuation. Raises ValueError if any is None (checked here
    directly) or if any of the other fort.8-header-derived fields this
    format also needs are None (checked by _write_mesh_restart_record,
    shared by every mesh-family writer).

    ips is the Auto-07p problem type point belongs to
    (bifpy.auto._capi.IPS_OPTIMIZATION_OF_PERIODIC_SOLUTIONS).

    path is the filesystem path to write to (a string or a
    pathlib.Path) - overwritten if it already exists. See
    bifpy.auto._process.restart, the only caller that needs
    this function.
    """
    orbit = point.optimality_orbit
    if orbit is None or orbit.tangent is None or point.all_parameters is None:
        raise ValueError(
            "Cannot write a restart record for a point missing "
            "optimality orbit, tangent or all_parameters data "
            "(point.optimality_orbit/.tangent/point.all_parameters is "
            "None) - restarting an optimization-of-periodic-solutions "
            "continuation needs the orbit's full (primal, adjoint) "
            "shape, the direction Auto-07p computed when it first "
            "found this point, and the value of every one of the "
            "model's parameters at that point, including ones not "
            "being continued. Every labeled point bifpy itself "
            "produces for this problem type already has all three "
            "populated; this should only happen for a point built some "
            "other way."
        )
    _write_mesh_restart_record(orbit, point, ips, path)


def write_boundary_value_solution_restart_record(point, ips, path):
    """Writes one Auto-07p restart-file record for point to path, in
    exactly the same WRTBV8-based format write_periodic_orbit_restart_record
    writes - see that function's own docstring for the format itself
    (identical here field for field; a general boundary value problem
    uses the exact same underlying Auto-07p mechanism a periodic-orbit
    continuation does - see bifpy.results.BoundaryValueSolution's own
    docstring for why this is nonetheless a separate function rather
    than that one reused directly, the same reasoning
    attach_boundary_value_solutions has over attach_periodic_orbits).

    point must be a labeled point (see
    bifpy.results.SolutionPoint.is_labeled) whose
    boundary_value_solution, boundary_value_solution.tangent and
    all_parameters fields are all already populated (see
    bifpy.results.BoundaryValueSolution, BoundaryValueSolutionTangent
    and SolutionPoint.all_parameters) - true for every labeled point
    bifpy itself produces for a general-BVP continuation. Raises
    ValueError if any is None (checked here directly) or if any of the
    other fort.8-header-derived fields this format also needs are None
    (checked by _write_mesh_restart_record, shared by every mesh-family
    writer).

    ips is the Auto-07p problem type point belongs to
    (bifpy.auto._capi.IPS_GENERAL_BVP or
    IPS_GENERAL_BVP_WITH_FLOQUET_MULTIPLIERS).

    path is the filesystem path to write to (a string or a
    pathlib.Path) - overwritten if it already exists. See
    bifpy.auto._process.restart, the only caller that needs
    this function.
    """
    orbit = point.boundary_value_solution
    if orbit is None or orbit.tangent is None or point.all_parameters is None:
        raise ValueError(
            "Cannot write a restart record for a point missing boundary "
            "value solution, tangent or all_parameters data "
            "(point.boundary_value_solution/.tangent/point.all_parameters "
            "is None) - restarting a general-BVP continuation needs the "
            "solution's full shape, the direction Auto-07p computed when "
            "it first found this point, and the value of every one of "
            "the model's parameters at that point, including ones not "
            "being continued. Every labeled point bifpy itself produces "
            "for a general-BVP continuation already has all three "
            "populated; this should only happen for a point built some "
            "other way."
        )
    _write_mesh_restart_record(orbit, point, ips, path)


def write_homoclinic_orbit_restart_record(point, ips, path):
    """Writes one Auto-07p restart-file record for point to path, in
    exactly the same WRTBV8-based format write_periodic_orbit_restart_record
    writes - see that function's own docstring for the format itself
    (identical here field for field; a HomCont continuation uses the
    exact same underlying Auto-07p mechanism a periodic-orbit
    continuation does - see bifpy.results.HomoclinicOrbit's own
    docstring for why this is nonetheless a separate function rather
    than that one reused directly).

    point must be a labeled point (see
    bifpy.results.SolutionPoint.is_labeled) whose homoclinic_orbit,
    homoclinic_orbit.tangent and all_parameters fields are all already
    populated (see bifpy.results.HomoclinicOrbit, HomoclinicOrbitTangent
    and SolutionPoint.all_parameters) - true for every labeled point
    bifpy itself produces for a HomCont continuation. Raises ValueError
    if any is None (checked here directly) or if any of the other
    fort.8-header-derived fields this format also needs are None
    (checked by _write_mesh_restart_record, shared by every mesh-family
    writer).

    ips is the Auto-07p problem type point belongs to
    (bifpy.auto._capi.IPS_HOMCONT).

    path is the filesystem path to write to (a string or a
    pathlib.Path) - overwritten if it already exists. See
    bifpy.auto._process.restart, the only caller that needs
    this function.
    """
    orbit = point.homoclinic_orbit
    if orbit is None or orbit.tangent is None or point.all_parameters is None:
        raise ValueError(
            "Cannot write a restart record for a point missing "
            "homoclinic orbit, tangent or all_parameters data "
            "(point.homoclinic_orbit/.tangent/point.all_parameters is "
            "None) - restarting a HomCont continuation needs the "
            "orbit's full shape, the direction Auto-07p computed when "
            "it first found this point, and the value of every one of "
            "the model's parameters at that point, including ones not "
            "being continued. Every labeled point bifpy itself "
            "produces for a HomCont continuation already has all three "
            "populated; this should only happen for a point built some "
            "other way."
        )
    _write_mesh_restart_record(orbit, point, ips, path)


def _write_mesh_restart_record(orbit, point, ips, path):
    """Shared by write_periodic_orbit_restart_record,
    write_optimality_orbit_restart_record,
    write_boundary_value_solution_restart_record and
    write_homoclinic_orbit_restart_record - the actual WRTBV8-format
    writing logic, identical for all four (every mesh-family problem
    type uses the exact same underlying Auto-07p mechanism),
    parametrized on orbit (a PeriodicOrbit, OptimalityOrbit,
    BoundaryValueSolution or HomoclinicOrbit - anything with
    normalized_time/state/mesh_interval_count/
    collocation_points_per_interval/tangent, all already validated
    non-None by the caller) rather than hardcoding which field of
    point it came from.

    Every field this function writes comes straight from point (and
    ips) - a real, meaningful value read back out of the fort.8 record
    point itself was parsed from - the same completeness
    write_restart_record's own docstring describes; see there for why
    ips specifically stays a caller-supplied argument rather than
    being read from point.ips. Raises ValueError if point is missing
    any of the fields this needs beyond what each wrapper function
    already checks (active_parameter_count, isw, mesh_point_count,
    values_per_mesh_point, all_parameters_declared_count,
    internal_parameter_count, original_dimension,
    toolbox_private_field).
    """
    required_fields = (
        "active_parameter_count", "isw", "mesh_point_count", "values_per_mesh_point",
        "all_parameters_declared_count", "internal_parameter_count",
        "original_dimension", "toolbox_private_field",
    )
    missing_fields = [name for name in required_fields if getattr(point, name) is None]
    if missing_fields:
        raise ValueError(
            f"Cannot write a restart record for a point missing "
            f"{', '.join(missing_fields)} (None) - restarting a "
            f"continuation needs every field a fort.8 record for this "
            f"problem type carries. Every labeled point bifpy itself "
            f"produces already has all of these populated; this should "
            f"only happen for a point built some other way."
        )

    state_count = len(orbit.state[0])

    # Matches WRTBV8's own NROWPR arithmetic exactly (see bvp.f90):
    # each mesh point's row of the main state and of the state-tangent
    # occupies its own line(s) - mesh_point_count * ceil(.../7) lines
    # each - not a single wrap across the whole block, unlike a flat
    # vector such as PAR or RLDOT. Computed fresh from the data
    # actually about to be written (not read back from
    # point.restart_record_row_count) - see write_restart_record's own
    # comment on this same choice for why.
    row_count = (
        point.mesh_point_count * ((point.values_per_mesh_point + 6) // _REAL_VALUES_PER_LINE)
        + (point.active_parameter_count + 19) // _PARAMETER_INDICES_PER_LINE
        + (point.active_parameter_count + 6) // _REAL_VALUES_PER_LINE
        + point.mesh_point_count * ((state_count + 6) // _REAL_VALUES_PER_LINE)
        + (point.all_parameters_declared_count + 6) // _REAL_VALUES_PER_LINE
    )

    # Field widths match WRTBV8's own FORMAT(6I6,I8,I6,I8,7I5) exactly,
    # for the same reason as write_restart_record's identical header
    # format (see its own comment on this) - fields 9 and 10 here are
    # the orbit's own real mesh_interval_count/collocation_points_per_interval,
    # not a 0/1 flag as in that other format (there is no separate
    # "direction data present" flag in this format at all - its
    # presence is inferred from the body's length, as
    # _read_fort8_bvp_family_record does when reading).
    header_fields = [
        (point.branch_number, 6),                     # IBR
        (point.point_number, 6),                      # MTOT
        (point.point_type_code, 6),                   # ITP
        (point.label, 6),                              # LAB
        (point.active_parameter_count, 6),               # NFPR
        (point.isw, 6),                                   # ISW
        (point.mesh_point_count, 8),                        # NTPL
        (point.values_per_mesh_point, 6),                    # NAR = NDIM + 1
        (row_count, 8),                                       # NROWPR
        (orbit.mesh_interval_count, 5),                        # NTST
        (orbit.collocation_points_per_interval, 5),             # NCOL
        (point.all_parameters_declared_count, 5),                # NPAR
        (point.internal_parameter_count, 5),                      # NPARI
        (point.original_dimension, 5),                             # NDM
        (ips, 5),                                                   # IPS
        (point.toolbox_private_field, 5),                            # IPRIV
    ]

    with open(path, "w") as restart_file:
        header_line = "".join(f"{value:{width}d}" for value, width in header_fields)
        restart_file.write(header_line + "\n")

        for time_value, state_row in zip(orbit.normalized_time, orbit.state):
            row = [_restart_float(time_value), *(_restart_float(value) for value in state_row)]
            for line in _wrapped_lines(row, _REAL_VALUES_PER_LINE):
                restart_file.write(line + "\n")

        indices = [str(index) for index in orbit.tangent.active_parameters]
        for line in _wrapped_lines(indices, _PARAMETER_INDICES_PER_LINE):
            restart_file.write(line + "\n")

        parameter_tangent = [_restart_float(value) for value in orbit.tangent.parameters]
        for line in _wrapped_lines(parameter_tangent, _REAL_VALUES_PER_LINE):
            restart_file.write(line + "\n")

        for state_tangent_row in orbit.tangent.state:
            row = [_restart_float(value) for value in state_tangent_row]
            for line in _wrapped_lines(row, _REAL_VALUES_PER_LINE):
                restart_file.write(line + "\n")

        all_parameters = [_restart_float(value) for value in point.all_parameters]
        for line in _wrapped_lines(all_parameters, _REAL_VALUES_PER_LINE):
            restart_file.write(line + "\n")


# fort.9's per-point eigenvalue block, written by PRINTEIG
# (auto/src/equilibrium.f90) for every point of an algebraic or
# equilibrium continuation, looks like (real output, reformatted here
# only for line length):
#
#    1     1         Eigenvalues  :   Stable:   2
#    1     1         Eigenvalue  1:  -1.00000E+00  -1.00000E+00
#    1     1         Eigenvalue  2:  -1.00000E+00   1.00000E+00
#
# and fort.9's per-point Floquet-multiplier block, written by PVSPBV
# (auto/src/periodic.f90) for every point of a periodic-orbit
# continuation, looks the same way but without a colon after the
# index and with a trailing "Abs. Val." field:
#
#    1     1         Multipliers:     Stable:   2
#    1     1         Multiplier  1  -1.00000E+00  -1.00000E+00  Abs. Val. 1.41421E+00
#
# Both are written unconditionally (as soon as settings["iid"] >= 1),
# for *every* computed point, not just labeled ones - this is real
# per-step diagnostic output Auto-07p produces as a side effect of
# testing for a bifurcation there, not a summary saved only for
# labeled points the way fort.8's data is. The leading two numbers on
# every line (branch number, point number) match fort.7's own BR/PT
# columns exactly.
_EIGENVALUE_LINE_PATTERN = re.compile(
    r"^\s*(\d+)\s+(\d+)\s+Eigenvalue\s*(\d+):\s*(\S+)\s+(\S+)"
)
_MULTIPLIER_LINE_PATTERN = re.compile(
    r"^\s*(\d+)\s+(\d+)\s+Multiplier\s*(\d+)\s+(\S+)\s+(\S+)\s+Abs\. Val\."
)


def _parse_fort9_blocks(path, line_pattern):
    """Reads an Auto-07p fort.9 file and returns a dict mapping each
    computed point's (branch_number, point_number) - the same
    identifiers as bifpy.results.SolutionPoint's own fields of those
    names - to a tuple of complex numbers, one per distinct index
    line_pattern matched for that point, in the order Auto-07p itself
    numbered them (its own "Eigenvalue i"/"Multiplier i" index).

    line_pattern is _EIGENVALUE_LINE_PATTERN or
    _MULTIPLIER_LINE_PATTERN; both capture (branch number, point
    number, index, real part, imaginary part) from one line.

    A single computed point can appear more than once in a real
    fort.9 file - Auto-07p prints this diagnostic block for every
    Newton/step attempt at a given point number, not only the one that
    is ultimately accepted (a rejected intermediate attempt's block can
    share the same (branch, point) key as the real, final point fort.7
    goes on to report, with different values). Reading every matching
    line in file order and
    always overwriting a point's own stored value for a given index,
    rather than only keeping the first match, means the value actually
    kept for each index is always the *last* one written within that
    contiguous run of blocks - the final, accepted point - without
    needing to separately detect where one block ends and a
    superseding one begins.

    That "last write wins" rule is deliberately scoped to a
    *contiguous* run of blocks for the same key, not the literal last
    matching line anywhere in the file: for a map continuation
    (IPS_MAP) that triggers Auto-07p's own automatic branch-switching
    (settings%mxbf > 0 in auto/capi/bifpy_capi.f90 - always the case,
    it is not currently exposed as a setting), a (branch, point) key
    already finalized earlier in the file can be *reopened* much later
    by unrelated diagnostic output from exploring a special point on a
    different, automatically-discovered branch: a period-doubling
    point's own correct, closed-form-matching eigenvalue (-1, exactly
    the expected multiplier at a period-doubling bifurcation) can
    appear in the first (contiguous) group of blocks for its key, with
    an unrelated, wrong value appearing in a second group for the exact
    same key thousands of lines later. Once a key's contiguous run ends
    (a line for a different key is seen), that key is treated as
    closed - a later reappearance
    starts a fresh entry that is tracked separately and never
    overwrites the closed value.

    Returns {} if path does not exist (Auto-07p does not write fort.9
    at all when settings["iid"] is explicitly set to 0 - bifpy's own
    default, matching the manual's own recommended value, is 2) or
    contains no matching lines (settings["iid"] >= 1, but this run's
    problem type does not produce this particular kind of diagnostic
    block - for example, fort.9 never contains "Multiplier" lines for
    an algebraic or equilibrium continuation).
    """
    if not os.path.exists(path):
        return {}

    with open(path) as fort9_file:
        lines = fort9_file.readlines()

    values_by_index_by_point = {}
    closed_point_keys = set()
    active_point_key = None
    for line in lines:
        match = line_pattern.match(line)
        if match is None:
            continue
        branch_number = int(match.group(1))
        point_number = int(match.group(2))
        index = int(match.group(3))
        real_part = _parse_fortran_float(match.group(4))
        imaginary_part = _parse_fortran_float(match.group(5))
        point_key = (branch_number, point_number)

        if point_key != active_point_key:
            if active_point_key is not None:
                closed_point_keys.add(active_point_key)
            active_point_key = point_key
        if point_key in closed_point_keys:
            continue

        values_by_index_by_point.setdefault(point_key, {})[index] = complex(
            real_part, imaginary_part
        )

    return {
        point_key: tuple(values_by_index[index] for index in sorted(values_by_index))
        for point_key, values_by_index in values_by_index_by_point.items()
    }


def parse_fort9_eigenvalues(path):
    """Reads an Auto-07p fort.9 file and returns a dict mapping each
    computed point's (branch_number, point_number) to the tuple of
    complex eigenvalues Auto-07p reported for it there - present for
    every point of an algebraic or equilibrium continuation (see
    bifpy.results.SolutionPoint.eigenvalues), not just labeled ones,
    whenever settings["iid"] was at least 1.

    Auto-07p's own PRINTEIG (equilibrium.f90) writes this same
    "Eigenvalue" block for a map continuation (IPS_MAP) too, one call
    site shared with equilibria (maps.f90's PVLSDS calls it directly)
    - the values there are the map's own multipliers (the eigenvalues
    of its Jacobian, already converted back out of the log-space
    Auto-07p internally uses to test their stability against the unit
    circle - see maps.f90's PVLSDS, specifically EVV(:)=EXP(EV(:))
    right before the PRINTEIG call - so no further conversion is
    needed on bifpy's side). bifpy.auto._process._attach_fort9_data calls
    this same function for both problem types, attaching the result to
    SolutionPoint.eigenvalues for equilibria and
    SolutionPoint.map_multipliers for maps.

    path is the filesystem path to the fort.9 file to read (a string
    or a pathlib.Path) - see _parse_fort9_blocks for what happens if
    it does not exist or holds no matching data.
    """
    return _parse_fort9_blocks(path, _EIGENVALUE_LINE_PATTERN)


def parse_fort9_floquet_multipliers(path):
    """Reads an Auto-07p fort.9 file and returns a dict mapping each
    computed point's (branch_number, point_number) to the tuple of
    complex Floquet multipliers Auto-07p reported for it there (see
    bifpy.results.SolutionPoint.floquet_multipliers) - present for
    every point of a periodic-orbit continuation, not just labeled
    ones, whenever settings["iid"] was at least 1.

    path is the filesystem path to the fort.9 file to read (a string
    or a pathlib.Path) - see _parse_fort9_blocks for what happens if
    it does not exist or holds no matching data.
    """
    return _parse_fort9_blocks(path, _MULTIPLIER_LINE_PATTERN)


def attach_fort9_data(
    continuation_result,
    eigenvalues_by_point=None,
    floquet_multipliers_by_point=None,
    map_multipliers_by_point=None,
):
    """Returns a new bifpy.results.ContinuationResult, equivalent to
    continuation_result but with each SolutionPoint's eigenvalues,
    floquet_multipliers and/or map_multipliers fields set from
    eigenvalues_by_point/floquet_multipliers_by_point/map_multipliers_by_point
    (see parse_fort9_eigenvalues/parse_fort9_floquet_multipliers, both
    of which also supply map_multipliers_by_point - see
    bifpy.auto._process._attach_fort9_data, which reuses
    parse_fort9_eigenvalues for maps since Auto-07p writes the same
    "Eigenvalue" fort.9 blocks for both problem types), keyed by each
    point's own (branch_number, point_number) - for every point those
    dicts have data for, not just labeled ones, unlike
    attach_algebraic_data/attach_periodic_orbits above.

    Any argument may be left as None (or {}) - a run only ever
    populates one of the three (an algebraic/equilibrium continuation
    never has Floquet or map multipliers; a periodic-orbit continuation
    never has eigenvalues or map multipliers; a map continuation never
    has eigenvalues or Floquet multipliers), so
    bifpy.auto._process.run and restart only ever
    pass the one that applies.

    continuation_result and the dicts are left unmodified - bifpy.results
    objects are immutable, so this builds and returns a new
    ContinuationResult rather than changing the one passed in.
    """
    eigenvalues_by_point = eigenvalues_by_point or {}
    floquet_multipliers_by_point = floquet_multipliers_by_point or {}
    map_multipliers_by_point = map_multipliers_by_point or {}
    if not eigenvalues_by_point and not floquet_multipliers_by_point and not map_multipliers_by_point:
        return continuation_result

    new_branches = []
    for branch in continuation_result.branches:
        new_points = []
        for point in branch.points:
            point_key = (point.branch_number, point.point_number)
            eigenvalues = eigenvalues_by_point.get(point_key)
            floquet_multipliers = floquet_multipliers_by_point.get(point_key)
            map_multipliers = map_multipliers_by_point.get(point_key)
            if eigenvalues is not None or floquet_multipliers is not None or map_multipliers is not None:
                point = dataclasses.replace(
                    point,
                    eigenvalues=eigenvalues,
                    floquet_multipliers=floquet_multipliers,
                    map_multipliers=map_multipliers,
                )
            new_points.append(point)
        new_branches.append(dataclasses.replace(branch, points=tuple(new_points)))

    return dataclasses.replace(continuation_result, branches=tuple(new_branches))


def write_dat_file(normalized_time, state, path):
    """Writes a plain-text starting-orbit data file for Auto-07p's own
    "dat" AUTO-constant to read (bifpy.auto._process.run's own
    dat= parameter), matching STPNUB (auto/src/toolboxbv.f90), the
    routine that reads it back in.

    Unlike bifpy's own restart-record writers (write_restart_record and
    friends, in this same module), this format is genuinely simple:
    one line per mesh point, each holding a time value followed by
    that point's own state, separated by plain whitespace - exactly
    what a Fortran list-directed READ (READ(3,*)...) accepts, with no
    fixed column widths or line-count header to get right. normalized_time
    need not actually be normalized to [0,1] - STPNUB rescales whatever
    range it finds to [0,1] itself (dividing by the last value minus
    the first), so any consistently-spaced, increasing time values
    work; passing bifpy's own orbit.normalized_time directly (already
    in [0,1]) is simplest and is a no-op under that rescaling.

    normalized_time and state follow the same convention every bifpy
    orbit type already uses (bifpy.results.HomoclinicOrbit,
    PeriodicOrbit, ...): normalized_time is a sequence of numbers the
    same length as state, and each element of state is itself a
    sequence of that point's own state values, ndim long. Passing an
    orbit object's own .normalized_time/.state attributes directly
    (rather than unpacking them) is exactly what
    bifpy.auto._process.run's own dat= parameter does when
    given such an object.

    path is the filesystem path to write to (a string or a
    pathlib.Path) - overwritten if it already exists.
    """
    with open(path, "w") as f:
        for t, point_state in zip(normalized_time, state):
            values = " ".join(repr(float(v)) for v in (t, *point_state))
            f.write(values + "\n")


# BifpySettings' own scalar fields that map directly onto a real
# AUTO-Constants file's own integer-valued keyword, in Auto-07p's own
# real spelling (auto/src/io.f90's own ICONSTANTS table) - every entry
# READC (io.f90) itself recognizes as an integer-valued constant,
# except nicu/use_dat (bifpy's own struct-internal bookkeeping fields,
# never caller-facing - see BifpySettings' own class docstring) and
# nunstab/nstab/iequib/istart/itwist (HomCont-only, listed separately
# below: auto/src/homcont.f90 parses those, not io.f90).
_INTEGER_CONSTANT_KEYS = (
    ("ndim", "NDIM"), ("ips", "IPS"), ("ilp", "ILP"), ("ntst", "NTST"),
    ("ncol", "NCOL"), ("iad", "IAD"), ("iads", "IADS"), ("isp", "ISP"),
    ("iplt", "IPLT"), ("nbc", "NBC"), ("nint", "NINT"), ("nmx", "NMX"),
    ("npr", "NPR"), ("mxbf", "MXBF"), ("iid", "IID"), ("itmx", "ITMX"),
    ("itnw", "ITNW"), ("nwtn", "NWTN"), ("jac", "JAC"), ("npar", "NPAR"),
    ("ibr", "IBR"), ("lab", "LAB"), ("iis", "IIS"),
)

# BifpySettings' own real-valued fields, in Auto-07p's own real
# spelling (io.f90's own RCONSTANTS table).
_REAL_CONSTANT_KEYS = (
    ("ds", "DS"), ("dsmin", "DSMIN"), ("dsmax", "DSMAX"), ("rl0", "RL0"),
    ("rl1", "RL1"), ("a0", "A0"), ("a1", "A1"), ("epsl", "EPSL"),
    ("epsu", "EPSU"), ("epss", "EPSS"),
)

# BifpySettings' own HomCont-only integer fields, parsed by
# auto/src/homcont.f90's own separate keyword table rather than
# io.f90's - listed apart from _INTEGER_CONSTANT_KEYS purely to keep
# that provenance visible; the AUTO-Constants file itself makes no
# textual distinction between the two tables.
_HOMCONT_INTEGER_CONSTANT_KEYS = (
    ("nunstab", "NUNSTAB"), ("nstab", "NSTAB"), ("iequib", "IEQUIB"),
    ("istart", "ISTART"), ("itwist", "ITWIST"),
)

# settings dict keys write_constants_file itself consumes directly
# (isw is a run()/restart() keyword argument, never a BifpySettings
# field at all - see write_constants_file's own docstring for why).
_REQUIRED_SETTINGS_KEYS = frozenset(
    key for key, _ in _INTEGER_CONSTANT_KEYS + _REAL_CONSTANT_KEYS + _HOMCONT_INTEGER_CONSTANT_KEYS
)


def write_constants_file(
    path, settings, icu=(1,), isw=1, irs=0, uzr=None, uzstop=None, ifixed=None, ipsi=None,
    irev=None, thl=None, thu=None, stop=None, sp=None, parnames=None, unames=None, dat=None, ty=None,
):
    """Writes a real Auto-07p AUTO-Constants file (a "c.<name>" file,
    in the sense of the Auto-07p manual's "The AUTO-Constants File"
    section) to path, for bifpy.auto's transpile=True native-execution
    fast path (bifpy.auto._process.run/restart) to hand to a compiled,
    standalone Auto-07p executable exactly the way a real Auto-07p user
    or demo Makefile would - as the file opened on unit 2 ("fort.2") by
    Auto-07p's own real command-line front end (auto/native/main.f90,
    PROGRAM AUTO), read by auto/src/io.f90's own READC and (for the
    HomCont-only fields below) auto/src/homcont.f90's own keyword
    table.

    Every field is written explicitly - never omitted in reliance on
    Auto-07p's own real implicit default for a missing key - since
    settings is already expected to be fully resolved (every
    BifpySettings field present, exactly the dict bifpy.auto._process's
    own run/restart already build by merging a caller's settings with
    bifpy.auto._capi._SETTINGS_DEFAULTS before this function is ever
    called - see that dict's own docstring). Raises ValueError naming
    whichever fields are missing if settings is not already fully
    resolved this way, rather than silently writing a file whose
    unstated fields would fall back to Auto-07p's own real defaults
    regardless of what the caller actually intended - this function's
    caller already has the authoritative merged value for every field
    and should always pass it through explicitly.

    This function writes Python dict/list-literal syntax throughout
    (repr() on every value) because that is what a real AUTO-Constants
    file's own value syntax already is - see AGENTS.md's own "Literal
    port compatibility" section - not a bifpy-invented format needing
    its own parser on the Fortran side.

    settings must be a dict already resolved the way
    bifpy.auto._process.run/restart resolve their own settings
    argument - see BifpySettings' own class docstring for the full
    field list and default policy. icu, uzr, uzstop, ifixed, ipsi,
    irev, thl, thu, stop, sp, parnames, unames and dat all follow
    exactly the same conventions documented on bifpy.auto._process.run's
    own docstring for each - passed straight through to this file's
    own ICP/UZR/UZSTOP/IFIXED/IPSI/IREV/THL/THU/STOP/SP/parnames/
    unames/dat keys respectively, with no bifpy-side transformation:
    unlike bifpy_capi.f90's own populate_ac_uzr (which must fold uzstop
    into uzr via a shared negative-index convention because the ctypes
    boundary only has one such array to pass), a real AUTO-Constants
    file already has UZR and UZSTOP as two independent keys, so uzr and
    uzstop are written separately here, each exactly as given, with no
    concatenation or index negation of any kind. A str entry in icu,
    or a str key in uzr/uzstop/thl/thu, is written as a quoted name
    (Auto-07p's own real parnames/unames-based addressing, resolved by
    Auto-07p's own file reader itself - unlike bifpy's ctypes path,
    this function needs no separate name-resolution step of its own).

    isw is Auto-07p's own real ISW AUTO-constant - not a BifpySettings
    field (bifpy.auto._worker's own bifpy_run call always hardcodes
    isw=1 at the ctypes boundary; bifpy.auto.restart's own isw=
    keyword argument is the only place a caller ever chooses a
    different value) - written here exactly as given, defaulting to 1,
    Auto-07p's own real default and the only value a fresh run ever
    uses.

    irs is Auto-07p's own real IRS AUTO-constant: the label, in the
    "fort.3" restart file this run's own working directory must also
    contain (bifpy.auto._parsing's own write_restart_record and
    friends already write that file in the labeled-point-header format
    Auto-07p's own FINDLB/READSOL expect), to restart from - 0 (this
    function's own default) for a fresh run with no restart point at
    all, matching Auto-07p's own real default.

    ty is Auto-07p's own real TY AUTO-constant (bifpy.auto.restart's
    own ty= keyword argument): a point-type filter narrowing which
    label FINDLB accepts when more than one point in fort.3 could
    otherwise match irs - see bifpy.auto._process.restart's own
    docstring for the exact string values Auto-07p itself recognizes.
    Omitted (Auto-07p's own real default: no filtering) when None, this
    function's own default.

    path is the filesystem path to write to (a string or a
    pathlib.Path) - overwritten if it already exists.
    """
    missing_keys = sorted(_REQUIRED_SETTINGS_KEYS - settings.keys())
    if missing_keys:
        raise ValueError(
            f"Cannot write an AUTO-Constants file from a settings dict missing "
            f"{', '.join(missing_keys)} - write_constants_file expects settings "
            f"to already be fully resolved (every BifpySettings field present), "
            f"exactly like bifpy.auto._process.run/restart's own merged settings "
            f"dict - never partial, since any field left unstated here would "
            f"silently fall back to Auto-07p's own real default regardless of "
            f"what the caller actually intended."
        )

    lines = []
    for key, name in _INTEGER_CONSTANT_KEYS:
        lines.append(f"{name} = {int(settings[key])!r}")
    for key, name in _REAL_CONSTANT_KEYS:
        lines.append(f"{name} = {float(settings[key])!r}")
    for key, name in _HOMCONT_INTEGER_CONSTANT_KEYS:
        lines.append(f"{name} = {int(settings[key])!r}")
    lines.append(f"ISW = {int(isw)!r}")
    lines.append(f"IRS = {int(irs)!r}")
    lines.append(f"ICP = {list(icu)!r}")
    if uzr:
        lines.append(f"UZR = {dict(uzr)!r}")
    if uzstop:
        lines.append(f"UZSTOP = {dict(uzstop)!r}")
    if ifixed:
        lines.append(f"IFIXED = {list(ifixed)!r}")
    if ipsi:
        lines.append(f"IPSI = {list(ipsi)!r}")
    if irev:
        lines.append(f"IREV = {list(irev)!r}")
    if thl:
        lines.append(f"THL = {dict(thl)!r}")
    if thu:
        lines.append(f"THU = {dict(thu)!r}")
    if stop:
        lines.append(f"STOP = {list(stop)!r}")
    if sp:
        lines.append(f"SP = {list(sp)!r}")
    if parnames:
        lines.append(f"parnames = {dict(parnames)!r}")
    if unames:
        lines.append(f"unames = {dict(unames)!r}")
    if dat is not None:
        lines.append(f"dat = {os.fspath(dat)!r}")
    if ty is not None:
        lines.append(f"TY = {ty!r}")

    with open(path, "w") as f:
        for line in lines:
            f.write(line + "\n")
