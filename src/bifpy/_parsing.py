"""Parses Auto-07p's fort.7 output file into bifpy's own result
objects (see bifpy.results).

fort.7 is the text file Auto-07p writes describing the bifurcation
diagram of a continuation run: one line per computed point, plus a
block of lines at the top recording the settings the run used. This
module reads that file and turns it into a bifpy.results.
ContinuationResult, which is what bifpy actually hands back to a
user - nothing outside this module (and bifpy._process, which calls
it) needs to know anything about fort.7's text format.

Example:

    result = parse_fort7("fort.7")
    print(result.branches[0].points[0])
"""

import re

from bifpy import results

# Every line of fort.7 that is metadata (recording the settings the
# run used) rather than a computed point begins with this exact
# prefix - see Auto-07p's manual, "Output Files" chapter.
_METADATA_LINE_PREFIX = "   0"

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
    line containing "PAR(1)"), out of the full list of lines in a
    fort.7 file.

    Raises ValueError if no such line is found, which would mean the
    file is not a fort.7 file bifpy recognises.
    """
    for line in lines:
        if "PAR(1)" in line:
            return line
    raise ValueError(
        "Could not find fort.7's column header line (expected a line "
        "containing 'PAR(1)'); this does not look like an Auto-07p "
        "fort.7 file."
    )


def _count_columns(header_line: str, column_name_prefix: str) -> int:
    """Returns how many columns named column_name_prefix followed by
    a number in parentheses (for example "PAR(1)", "PAR(2)", ...)
    appear in header_line, fort.7's column header line.

    This is how the parser learns how many parameters or how many
    state variables a given run used, directly from the file itself,
    rather than needing to already know NDIM or the number of
    continuation parameters in advance.
    """
    matches = re.findall(rf"{re.escape(column_name_prefix)}\((\d+)\)", header_line)
    return len(matches)


def _parse_point_line(line: str, parameter_count: int, state_count: int) -> results.SolutionPoint:
    """Parses one data line of fort.7 (one computed point) into a
    SolutionPoint.

    line is the raw text of the line. parameter_count and state_count
    are how many parameter and state columns the line holds, as
    determined by _count_columns from fort.7's header line.

    A data line's whitespace-separated fields are, in order: the
    branch number, the point number, the raw point type code, the
    label, one value per parameter column, the solution measure, and
    one value per state column.
    """
    fields = line.split()

    branch_number = int(fields[0])
    point_number = int(fields[1])
    point_type_code = int(fields[2])
    label = int(fields[3])

    first_parameter_field = 4
    first_solution_measure_field = first_parameter_field + parameter_count
    first_state_field = first_solution_measure_field + 1

    parameter_values = fields[first_parameter_field:first_solution_measure_field]
    solution_measure = fields[first_solution_measure_field]
    state_values = fields[first_state_field:first_state_field + state_count]

    return results.SolutionPoint(
        branch_number=branch_number,
        point_number=point_number,
        point_type=_point_type_for_code(point_type_code),
        point_type_code=point_type_code,
        label=label,
        parameters=tuple(float(value) for value in parameter_values),
        state=tuple(float(value) for value in state_values),
        solution_measure=float(solution_measure),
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

    Returns a ContinuationResult holding a single SolutionBranch (all
    of a run's points share one branch number, since bifpy does not
    yet support switching onto a new branch at a branch point).
    """
    with open(path) as fort7_file:
        lines = fort7_file.readlines()

    header_line = _find_header_line(lines)
    parameter_count = _count_columns(header_line, "PAR")
    state_count = _count_columns(header_line, "U")

    points = []
    for line in lines:
        if line.startswith(_METADATA_LINE_PREFIX) or not line.strip():
            continue
        points.append(_parse_point_line(line, parameter_count, state_count))

    branch_number = points[0].branch_number if points else 0
    branch = results.SolutionBranch(branch_number=branch_number, points=tuple(points))
    return results.ContinuationResult(branches=(branch,))
