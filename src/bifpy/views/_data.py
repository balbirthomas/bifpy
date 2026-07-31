"""Backend-agnostic column-resolution and branch/solution-collection
logic shared by bifpy.views's own bifurcation_view and solution_view.

This is deliberately independent of PyVista - everything here only
ever reads bifpy.results objects (ContinuationResult, SolutionBranch,
SolutionPoint, and the four mesh-based orbit types) and returns plain
Python tuples/lists of numbers - never a PyVista mesh or actor. That
keeps the "which column did the caller ask for, and what does it
resolve to" logic testable and reasonable about on its own, with the
actual 3D rendering (bifpy.views._viewer) built on top of it.

This closely parallels bifpy.diagrams's own private _bifurcation.py/
_solution.py modules (deliberately - both must resolve x/y/z the same
way, so a caller's mental model transfers directly between
bifpy.diagrams and bifpy.views), with one real difference: every
function here always resolves all three of x, y, and z, since
bifpy.views.Viewer is exclusively 3D (see its own module docstring for
why) - there is no "z is None means 2D" branch anywhere in this
module, unlike bifpy.diagrams's own equivalent functions.

Kept as bifpy.views's own copy rather than imported from
bifpy.diagrams: bifpy.diagrams's own versions are private
(leading-underscore) implementation details of that package, not a
shared public API bifpy.views ought to reach into, and bifpy.views is
deliberately kept free of any dependency on bifpy.diagrams (or
matplotlib) so that installing bifpy.views's own dependency, PyVista,
never becomes necessary just to use bifpy.diagrams, or vice versa.
"""

import dataclasses

from bifpy import results

# --- bifurcation_view's own column resolution -------------------------

def branches_from_result(result):
    """Normalizes bifurcation_view's own result argument to a plain
    tuple of SolutionBranch, regardless of which of its three accepted
    shapes was given - see results.ContinuationResult.branches for the
    ContinuationResult case."""
    if isinstance(result, results.ContinuationResult):
        return result.branches
    if isinstance(result, results.SolutionBranch):
        return (result,)
    return tuple(result)


def resolve_bifurcation_column(branch, key):
    """Resolves one of bifurcation_view's own x/y/z arguments to a
    plain tuple of numbers, one per point in branch, in branch order.

    An int indexes branch's own points' continued parameters
    (results.SolutionPoint.parameters) directly, positionally - not
    through SolutionBranch.__getitem__, whose own int key means "the
    point at this position", a different thing entirely. A str is
    resolved through SolutionBranch.__getitem__ itself first, which
    already knows how to look up a parameter or state name, or one of
    the reserved solution_measure/point_number/label/branch_number
    names - falling back, if that fails, to a parameter that was held
    *fixed* for this branch's own entire run (not one of icu's own
    continued parameters, so SolutionBranch.__getitem__ never resolves
    it - see _fixed_parameter_column below for why this fallback is
    still mathematically sound, not a workaround).

    :param branch: The branch to read a column from.
    :type branch: results.SolutionBranch
    :param key: Which column - see Viewer.bifurcation_view's own x/y/z.
    :type key: int | str
    :return: One value per point in branch, in branch order.
    :rtype: tuple[float, ...]
    """
    if isinstance(key, str):
        try:
            return branch[key]
        except KeyError:
            return _fixed_parameter_column(branch, key)
    return tuple(point.parameters[key] for point in branch.points)


def _fixed_parameter_column(branch, key):
    """Resolves key against a parameter that was held fixed for the
    whole run that produced branch (registered via parnames=, but not
    one of icu's own continued parameters - see
    results.SolutionPoint.all_parameters, "every one of the model's
    parameter values ... not just the ones being continued").

    results.SolutionPoint.all_parameters is only populated for labeled
    points, not every point - so this cannot simply read the value off
    every point the way a continued parameter or state value can. It
    does not need to: a parameter Auto-07p is holding fixed for this
    run is, by construction, exactly the same number at every point on
    the branch (that is what "fixed", as opposed to "continued",
    means here) - so this looks the value up on whichever labeled
    point happens to have all_parameters populated (branch start/end
    points almost always do), and broadcasts that one value across
    every point, rather than needing (or being able to obtain) a
    genuine per-point reading.

    :param branch: The branch to read a fixed parameter's own value
        from.
    :type branch: results.SolutionBranch
    :param key: The fixed parameter's own registered name.
    :type key: str
    :raises KeyError: if key does not match any name available on
        branch at all - a parameter name, a state name, one of the
        reserved names, or a fixed parameter's own registered name.
    :return: key's own single fixed value, repeated once per point in
        branch.
    :rtype: tuple[float, ...]
    """
    for point in branch.points:
        if point.all_parameters is not None and key in point.all_parameters.names:
            value = point.all_parameters[key]
            return tuple(value for _ in branch.points)
    raise KeyError(
        f"{key!r} is not one of this branch's own parameter or state names, one of the "
        f"reserved names (solution_measure/point_number/label/branch_number), or a fixed "
        f"parameter's own name found on any of its own labeled points (see "
        f"SolutionPoint.all_parameters) - check the name was registered via parnames= on "
        f"the run/restart call that produced this branch."
    )


def bifurcation_column_label(key, branches):
    """A human-readable axis label for one of bifurcation_view's own
    resolved x/y/z arguments, used whenever the caller does not
    override it with their own xlabel/ylabel/zlabel.

    A str key's own name is used directly. An int key's own real name
    is looked up from the data itself (results.NamedValues.names of
    the first point found in branches, if any have points) - a real
    parnames-registered name if one was given to the run/restart call
    that produced this data, or Auto-07p's own auto-generated
    placeholder otherwise - falling back to that same placeholder
    convention, using Auto-07p's own 1-based PAR(*) numbering, only
    when branches holds no points at all to look a name up in.
    """
    if isinstance(key, str):
        return key
    for branch in branches:
        if branch.points:
            return branch.points[0].parameters.names[key]
    return f"PAR({key + 1})"


# --- solution_view's own column resolution ----------------------------

_ORBIT_ATTRIBUTES = (
    "periodic_orbit", "homoclinic_orbit", "optimality_orbit", "boundary_value_solution",
)


@dataclasses.dataclass(frozen=True)
class Solution:
    """One solution's own full shape, plus the SolutionPoint-level
    identifying/styling information solution_view needs to color,
    mark, and annotate it. Not part of bifpy's public API - see
    results.SolutionPoint/PeriodicOrbit for the public data model this
    is built from.
    """

    label: int
    branch_number: int
    point_number: int
    point_type: results.PointType
    stability: results.Stability
    state: tuple
    """One results.NamedValues per mesh point (or a single one, for a
    bare algebraic/equilibrium point with no mesh at all)."""
    normalized_time: tuple
    """This solution's own PeriodicOrbit.normalized_time (or
    equivalent), or None for a bare algebraic/equilibrium point, which
    has no independent variable at all - see orbit_shape."""

    source: results.SolutionPoint | None = None
    """The SolutionPoint this Solution was built from (see
    solution_from_point), kept only so that Viewer.enable_picking (see
    bifpy.views._picking) can look up its own eigenvalues/
    floquet_multipliers/map_multipliers later - not used by drawing
    itself. None when built from a bare orbit-shape object with no
    owning SolutionPoint at all (see solution_from_orbit) - there is
    nothing eigenvalue/multiplier data could be read from in that
    case."""

    duration: float | None = None
    """How long, in the model's own real time units, this solution's own
    mesh spans - its own PeriodicOrbit.period or OptimalityOrbit.period
    (one full cycle), or HomoclinicOrbit.truncation_length (this orbit
    does not itself repeat, but truncation_length plays the same numeric
    role: normalized_time's own real-time scale) - or None for a bare
    algebraic/equilibrium point, or a BoundaryValueSolution, neither of
    which has any notion of a real-time scale at all. Used only by
    Viewer.animate_solution (see bifpy.views._animation), to convert
    between real elapsed time and this solution's own normalized_time -
    not by drawing itself."""


def orbit_shape(point):
    """The full mesh (state, normalized_time, duration) for one
    SolutionPoint's own solution: picks whichever of its own
    periodic_orbit/homoclinic_orbit/optimality_orbit/
    boundary_value_solution is populated - or, for a plain algebraic/
    equilibrium point with none of these (no mesh at all), a single-point
    "mesh" of just its own state, with no independent variable and no
    duration. See Solution.duration for what duration means for each
    orbit-shape type, and why a BoundaryValueSolution's own is None too,
    like the bare-point case."""
    for attribute in _ORBIT_ATTRIBUTES:
        orbit = getattr(point, attribute)
        if orbit is not None:
            duration = getattr(orbit, "period", None)
            if duration is None:
                duration = getattr(orbit, "truncation_length", None)
            return orbit.state, orbit.normalized_time, duration
    return (point.state,), None, None


def solution_from_point(point):
    state, normalized_time, duration = orbit_shape(point)
    return Solution(
        label=point.label,
        branch_number=point.branch_number,
        point_number=point.point_number,
        point_type=point.point_type,
        stability=point.stability,
        state=state,
        normalized_time=normalized_time,
        source=point,
        duration=duration,
    )


def solution_from_orbit(orbit):
    """Wraps a bare orbit-shape object - a PeriodicOrbit/
    HomoclinicOrbit/OptimalityOrbit/BoundaryValueSolution the caller
    already picked off a SolutionPoint themselves - as a Solution,
    with placeholder label/branch/point number (0) and point type/
    stability (REGULAR/NOT_EVALUATED), since none of these live on the
    orbit-shape object itself - only on the SolutionPoint it came from.
    Pass the SolutionPoint instead of its own orbit attribute to keep
    this information.
    """
    duration = getattr(orbit, "period", None)
    if duration is None:
        duration = getattr(orbit, "truncation_length", None)
    return Solution(
        label=0,
        branch_number=0,
        point_number=0,
        point_type=results.PointType.REGULAR,
        stability=results.Stability.NOT_EVALUATED,
        state=orbit.state,
        normalized_time=orbit.normalized_time,
        duration=duration,
    )


def solutions_from_branch(branch, labels):
    """The Solution for each of branch's own labeled points selected
    by labels: True (or None, this function's own default meaning) for
    all of them - matching Auto-07p's own PLAUT04 default - a
    container of ints for only those specific labels, or False for
    none at all."""
    if labels is None:
        labels = True
    selected = []
    for point in branch.labeled_points:
        if labels is True or point.label in labels:
            selected.append(solution_from_point(point))
    return selected


def collect_solutions(orbit, labels):
    """Normalizes solution_view's own orbit/labels arguments into a
    plain list of Solution to actually draw."""
    if isinstance(orbit, results.SolutionPoint):
        if labels is not None:
            raise ValueError(
                "labels is only meaningful when orbit is a SolutionBranch or "
                "ContinuationResult holding possibly-multiple solutions - orbit "
                "is a single SolutionPoint here, which is already exactly one "
                "solution."
            )
        return [solution_from_point(orbit)]
    if isinstance(orbit, (
        results.PeriodicOrbit, results.HomoclinicOrbit,
        results.OptimalityOrbit, results.BoundaryValueSolution,
    )):
        if labels is not None:
            raise ValueError(
                "labels is only meaningful when orbit is a SolutionBranch or "
                "ContinuationResult - orbit is a single orbit shape here, which "
                "is already exactly one solution."
            )
        return [solution_from_orbit(orbit)]
    if isinstance(orbit, results.ContinuationResult):
        branches = orbit.branches
    elif isinstance(orbit, results.SolutionBranch):
        branches = (orbit,)
    else:
        raise TypeError(
            f"orbit must be a SolutionPoint, PeriodicOrbit, HomoclinicOrbit, "
            f"OptimalityOrbit, BoundaryValueSolution, SolutionBranch, or "
            f"ContinuationResult, not {type(orbit).__name__}."
        )
    solutions = []
    for branch in branches:
        solutions.extend(solutions_from_branch(branch, labels))
    return solutions


def resolve_solution_column(solution, key):
    """Resolves one of solution_view's own x/y/z arguments to a plain
    tuple of numbers, one per mesh point of solution, in mesh
    (normalized_time) order.

    The str "t" selects solution's own normalized_time - Auto-07p's
    own normalized-to-[0, 1] independent variable convention, not
    elapsed time scaled by the orbit's own period (see
    results.PeriodicOrbit.normalized_time) - only meaningful for a
    solution with a real mesh, not a bare algebraic/equilibrium point,
    which has no independent variable at all. Any other str, or an
    int, selects that name or 0-indexed position in solution's own
    state at every mesh point.

    :param solution: The solution to read a column from.
    :type solution: Solution
    :param key: Which column - see Viewer.solution_view's own x/y/z.
    :type key: int | str
    :raises ValueError: if key is "t" but solution has no mesh (no
        independent variable) of its own.
    :return: One value per mesh point in solution, in mesh order.
    :rtype: tuple[float, ...]
    """
    if key == "t":
        if solution.normalized_time is None:
            raise ValueError(
                "x/y/z of \"t\" needs a real mesh (a periodic, homoclinic, "
                "optimality, or general boundary value solution) - this "
                "solution is a single algebraic/equilibrium point, with no "
                "independent variable of its own."
            )
        return solution.normalized_time
    return tuple(row[key] for row in solution.state)


def solution_column_label(key, solutions):
    """A human-readable axis label for one of solution_view's own
    resolved x/y/z arguments, used whenever the caller does not
    override it with their own xlabel/ylabel/zlabel: "t" unchanged, a
    str key's own name directly, or an int key's own real name looked
    up from the data itself (results.NamedValues.names of the first
    mesh point of the first solution in solutions, if any) - falling
    back to Auto-07p's own auto-generated placeholder convention, using
    the model's own 1-based U(*) numbering, only when solutions is
    empty."""
    if key == "t":
        return "t"
    if isinstance(key, str):
        return key
    if solutions:
        return solutions[0].state[0].names[key]
    return f"U({key + 1})"
