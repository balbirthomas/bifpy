"""Parses Auto-07p's fort.7 and fort.8 output files into bifpy's own
result objects (see bifpy.results).

fort.7 is the text file Auto-07p writes describing the bifurcation
diagram of a continuation run: one line per computed point, plus a
block of lines at the top recording the settings the run used.
parse_fort7 reads this into a bifpy.results.ContinuationResult.

fort.8 is a second text file, holding the full computed shape of
labeled points only (see bifpy.results.PeriodicOrbit for why only
labeled points). parse_fort8 reads this into a mapping from a point's
label to its PeriodicOrbit; attach_periodic_orbits then merges that
mapping into a ContinuationResult already built by parse_fort7.

Nothing outside this module (and bifpy._process, which calls it)
needs to know anything about fort.7's or fort.8's text formats.

Example:

    result = parse_fort7("fort.7")
    orbits_by_label = parse_fort8("fort.8")
    result = attach_periodic_orbits(result, orbits_by_label)
    print(result.branches[0].points[0])
"""

import dataclasses
import re

from bifpy import _capi, results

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

# Auto-07p's own function LBTYPE (fortran/src/support.f90) maps a raw
# numeric point-type code onto one of a small set of short labels
# (e.g. "BP", "LP"). This dictionary is bifpy's equivalent, mapping
# each such code directly to a bifpy.results.PointType. It was built
# by tracing through LBTYPE's logic by hand and cross-checking it
# against Auto-07p's manual (its "Output Files" chapter). Multiple
# raw codes can map to the same PointType, since Auto-07p reuses a
# code for the same underlying idea across different kinds of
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
    (fortran/src/support.f90) would classify it.

    type_code is the integer to look up - Auto-07p's fort.7 "TY"
    column value for one computed point.

    Raises ValueError if type_code is not one bifpy recognises. Every
    value Auto-07p can currently produce is present in the lookup
    table this function uses, so this signals either a bug in that
    table or a new point type introduced by a newer version of
    Auto-07p that bifpy does not know about yet - either way, it is
    treated as an error rather than silently misclassifying the
    point.
    """
    try:
        return _POINT_TYPE_BY_CODE[type_code]
    except KeyError:
        raise ValueError(
            f"Unrecognised Auto-07p point type code: {type_code}. This "
            "may mean a newer version of Auto-07p added a point type "
            "bifpy's parser does not know about yet."
        ) from None


def _find_header_line(lines: list[str]) -> str:
    """Returns the one line of fort.7 that names its columns (the
    line containing "PT", "TY" and "LAB"), out of the full list of
    lines in a fort.7 file.

    Raises ValueError if no such line is found, which would mean the
    file is not a fort.7 file bifpy recognises.
    """
    for line in lines:
        if "PT" in line and "TY" in line and "LAB" in line:
            return line
    raise ValueError(
        "Could not find fort.7's column header line (expected a line "
        "containing 'PT', 'TY' and 'LAB'); this does not look like an "
        "Auto-07p fort.7 file."
    )


def _count_state_columns(header_line: str) -> int:
    """Returns how many state-variable columns (for example "U(1)",
    or "MAX U(1)" - Auto-07p prefixes these with MAX or MIN depending
    on settings bifpy does not yet expose, see IPLT in Auto-07p's
    manual) appear in header_line, fort.7's column header line.

    This only works because bifpy always leaves Auto-07p's IPLT
    constant at its default of 0 (see fortran/capi/bifpy_capi.f90) -
    under any other IPLT value, the summary column found by
    _parse_point_line below (currently always assumed to be "L2-NORM")
    could itself be named "MAX U(n)" or similar, indistinguishable
    from a genuine state column by name alone, and this function's
    count would be wrong. Revisit this the day IPLT becomes a real
    bifpy setting.
    """
    return len(re.findall(r"U\(\d+\)", header_line))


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


def _parse_point_line(line: str, state_count: int, stability_is_evaluated: bool) -> results.SolutionPoint:
    """Parses one data line of fort.7 (one computed point) into a
    SolutionPoint.

    line is the raw text of the line. state_count is how many state
    columns the line holds, as determined by _count_state_columns from
    fort.7's header line. stability_is_evaluated is whether this run's
    problem type has stability at all, as determined by
    _stability_is_evaluated.

    A data line's whitespace-separated fields are, in order: the
    branch number, the point number, the raw point type code, the
    label, the value of the first continuation parameter, the solution
    measure, one value per state column, and then the values of any
    remaining continuation parameters (there is more than one
    whenever icu, the argument to bifpy._process.run_continuation,
    has more than one entry - for example, continuing a periodic
    orbit's period alongside a model parameter). Auto-07p only ever
    prints the *first* continuation parameter's value right after the
    label - every other one is printed at the end of the line, after
    the state columns, which is why this function does not simply
    read a single contiguous block of parameter values.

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
    first_remaining_parameter_field = first_state_field + state_count

    first_parameter_value = fields[first_parameter_field]
    solution_measure = fields[solution_measure_field]
    state_values = fields[first_state_field:first_remaining_parameter_field]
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
        parameters=tuple(float(value) for value in parameter_values),
        state=tuple(float(value) for value in state_values),
        solution_measure=float(solution_measure),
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

    header_line = _find_header_line(lines)
    state_count = _count_state_columns(header_line)
    stability_is_evaluated = _stability_is_evaluated(lines)

    points_by_branch_number = {}
    for line in lines:
        if line.startswith(_METADATA_LINE_PREFIX) or not line.strip():
            continue
        point = _parse_point_line(line, state_count, stability_is_evaluated)
        points_by_branch_number.setdefault(point.branch_number, []).append(point)

    branches = tuple(
        results.SolutionBranch(branch_number=branch_number, points=tuple(points))
        for branch_number, points in points_by_branch_number.items()
    )
    return results.ContinuationResult(branches=branches)


def _read_fort8_record(lines, start_line_index):
    """Reads and returns the single fort.8 record (one labeled point's
    full data) starting at lines[start_line_index], together with the
    index of the line the next record (if any) starts at.

    A record is a header line followed by exactly as many further
    lines as the header's own "NROWPR" field says (see WRTBV8's
    documentation comment in fortran/src/bvp.f90 for the full format -
    this function only reads the two parts of it bifpy currently
    needs, ignoring the rest):

    - the header line's 4th, 7th, 8th and 12th whitespace-separated
      numbers are the point's label, the number of mesh points its
      orbit is sampled at (NTPL), how many numbers describe each mesh
      point (NAR = one normalized time value plus one per state
      variable), and how many of the model's parameters there are
      (NPAR).
    - the first NTPL*NAR numbers making up the rest of the record are
      the mesh data (normalized time and state, repeated NTPL times).
    - Whatever comes after the mesh data and before the record's
      final NPAR numbers is restart/direction data bifpy does not use
      yet (see fortran/capi/bifpy_capi.f90's docstring on bifpy_run
      for why bifpy does not support restarting from a previous run).
      This function skips over it without needing to know its exact
      layout, simply by knowing where the mesh data ends and where the
      final NPAR numbers begin.
    - the record's final NPAR numbers are the model's parameter
      values, including the period (see
      bifpy._capi.PERIOD_PARAMETER_INDEX_1_BASED).
    """
    header_fields = lines[start_line_index].split()
    label = int(header_fields[3])
    mesh_point_count = int(header_fields[6])
    values_per_mesh_point = int(header_fields[7])
    body_line_count = int(header_fields[8])
    parameter_count = int(header_fields[11])

    body_lines = lines[start_line_index + 1:start_line_index + 1 + body_line_count]
    values = [float(token) for line in body_lines for token in line.split()]

    mesh_value_count = mesh_point_count * values_per_mesh_point
    mesh_values = values[:mesh_value_count]
    parameter_values = values[-parameter_count:]

    normalized_time = []
    state = []
    for mesh_point_index in range(mesh_point_count):
        first = mesh_point_index * values_per_mesh_point
        row = mesh_values[first:first + values_per_mesh_point]
        normalized_time.append(row[0])
        state.append(tuple(row[1:]))

    period = parameter_values[_capi.PERIOD_PARAMETER_INDEX_1_BASED - 1]
    orbit = results.PeriodicOrbit(
        period=period,
        normalized_time=tuple(normalized_time),
        state=tuple(state),
    )

    next_line_index = start_line_index + 1 + body_line_count
    return label, orbit, next_line_index


def parse_fort8(path):
    """Reads an Auto-07p fort.8 file and returns a dict mapping each
    labeled point's label (a whole number - see
    bifpy.results.SolutionPoint.label) to the bifpy.results.PeriodicOrbit
    it describes.

    path is the filesystem path to the fort.8 file to read (a string
    or a pathlib.Path).

    Unlike fort.7, every line of fort.8 is meaningful data - there is
    one record per labeled point, each starting with its own header
    line (see _read_fort8_record), with no separators between records.
    """
    with open(path) as fort8_file:
        lines = fort8_file.readlines()

    orbits_by_label = {}
    line_index = 0
    while line_index < len(lines):
        label, orbit, line_index = _read_fort8_record(lines, line_index)
        orbits_by_label[label] = orbit

    return orbits_by_label


def attach_periodic_orbits(continuation_result, orbits_by_label):
    """Returns a new bifpy.results.ContinuationResult, equivalent to
    continuation_result but with each labeled SolutionPoint's
    periodic_orbit field set from orbits_by_label (see parse_fort8),
    for every label orbits_by_label actually has an orbit for.

    continuation_result and orbits_by_label are left unmodified -
    bifpy.results objects are immutable, so this builds and returns a
    new ContinuationResult rather than changing the one passed in.
    """
    new_branches = []
    for branch in continuation_result.branches:
        new_points = []
        for point in branch.points:
            orbit = orbits_by_label.get(point.label)
            if orbit is not None:
                point = dataclasses.replace(point, periodic_orbit=orbit)
            new_points.append(point)
        new_branches.append(dataclasses.replace(branch, points=tuple(new_points)))

    return dataclasses.replace(continuation_result, branches=tuple(new_branches))
