"""Data structures describing the results of an Auto-07p continuation
run.

Auto-07p follows ("continues") a family of solutions to a model as
one of the model's parameters is varied, computing many points along
the way. This module defines the objects bifpy uses to represent
that: PointType classifies what kind of point Auto-07p found at each
step (an ordinary point, or something special such as a bifurcation);
SolutionPoint holds everything about one such point; SolutionBranch
groups all the points from one continuous solution family; and
ContinuationResult is everything bifpy parsed from a single
continuation run.

A user of bifpy does not construct any of these directly - they are
returned by functions that run a continuation (see
bifpy._process.run_continuation). A typical way to use the result of
one of those functions looks like this:

    result = run_continuation(...)
    branch = result.branches[0]
    for point in branch.points:
        print(point.parameters[0], point.state[0], point.point_type)
"""

import dataclasses
import enum


class PointType(enum.Enum):
    """Classifies what kind of point Auto-07p found while continuing
    a family of solutions.

    Most computed points are REGULAR: an ordinary point on a smooth
    curve of solutions, with nothing special about it. The remaining
    kinds mark a "special" point - typically a bifurcation, where the
    qualitative behaviour of the system changes as the parameter is
    varied past that point - or the natural start or end of a run.

    Every SolutionPoint also carries the exact numeric code Auto-07p
    itself reported (see SolutionPoint.point_type_code), since a few
    of the kinds below correspond to more than one such code
    depending on the kind of problem being continued (for example, a
    FOLD is Auto-07p's code 2 in an algebraic system, but code 5 in a
    system of ordinary differential equations).

    Auto-07p's manual describes each of these kinds in more detail:
    see its "Output Files" chapter (in particular the "Solution
    Types" and "Codimension-two Solution Types" tables).
    """

    REGULAR = enum.auto()
    """An ordinary point on the solution curve: nothing special."""

    BRANCH_POINT = enum.auto()
    """A point where two different solution families cross. Auto-07p
    can switch onto the other family at a point like this."""

    FOLD = enum.auto()
    """A point where the solution curve turns back on itself (also
    called a limit point). Past this point, the parameter being
    varied starts moving in the opposite direction even as the curve
    continues smoothly."""

    HOPF_BIFURCATION = enum.auto()
    """A point where a steady state's stability changes and a family
    of periodic oscillations branches off from it."""

    PERIOD_DOUBLING = enum.auto()
    """A point on a family of periodic orbits where a new family of
    periodic orbits, with roughly twice the period, branches off."""

    TORUS = enum.auto()
    """A point where a family of periodic orbits loses stability to
    quasi-periodic motion (motion that winds around a torus-shaped
    surface rather than repeating exactly)."""

    END_POINT = enum.auto()
    """The natural start or end of a solution family, for example
    because a user-supplied bound on a parameter was reached."""

    ABNORMAL_TERMINATION = enum.auto()
    """Auto-07p stopped because its numerical method failed to
    converge, not because of anything meaningful about the solution
    itself."""

    USER_SPECIFIED_OUTPUT = enum.auto()
    """A point saved simply because a fixed number of continuation
    steps had passed, independent of anything special about it."""

    USER_SPECIFIED_VALUE = enum.auto()
    """A point saved because a chosen parameter reached a value the
    user asked to be notified about."""

    BOGDANOV_TAKENS = enum.auto()
    """A point where a FOLD and a HOPF_BIFURCATION coincide."""

    CUSP = enum.auto()
    """A point where two curves of FOLD points meet."""

    ZERO_HOPF = enum.auto()
    """A point where a Hopf bifurcation's oscillation frequency drops
    to zero, coinciding with another kind of bifurcation."""

    GENERALIZED_HOPF = enum.auto()
    """A point on a curve of Hopf bifurcations where the bifurcation
    changes from producing small stable oscillations to producing
    small unstable ones (or vice versa)."""

    FOLD_FLIP = enum.auto()
    """A point where a FOLD and a PERIOD_DOUBLING bifurcation
    coincide, for maps (discrete-time dynamical systems)."""

    FOLD_TORUS = enum.auto()
    """A point where a FOLD and a TORUS bifurcation coincide, for
    maps (discrete-time dynamical systems)."""

    FLIP_TORUS = enum.auto()
    """A point where a PERIOD_DOUBLING and a TORUS bifurcation
    coincide, for maps (discrete-time dynamical systems)."""

    TORUS_TORUS = enum.auto()
    """A point where two TORUS bifurcations coincide, for maps
    (discrete-time dynamical systems)."""

    RESONANCE_1_1 = enum.auto()
    """A point of especially strong 1:1 resonance between two of the
    system's oscillation modes."""

    RESONANCE_1_2 = enum.auto()
    """A point of especially strong 1:2 resonance between two of the
    system's oscillation modes."""

    RESONANCE_1_3 = enum.auto()
    """A point of especially strong 1:3 resonance between two of the
    system's oscillation modes."""

    RESONANCE_1_4 = enum.auto()
    """A point of especially strong 1:4 resonance between two of the
    system's oscillation modes."""


@dataclasses.dataclass(frozen=True)
class SolutionPoint:
    """One computed point along a solution branch.

    A SolutionPoint is not usually constructed directly - it is
    produced by parsing Auto-07p's own output (see bifpy._parsing).

    Example: given a SolutionPoint point from continuing the algebraic
    equation f(u, p) = u**2 - p = 0 in the parameter p,
    point.parameters[0] is the value of p and point.state[0] is the
    corresponding value of u at that point.
    """

    branch_number: int
    """Which solution branch this point belongs to, exactly as
    Auto-07p numbered it. This is an identifier Auto-07p assigns, not
    a position in an array - see ContinuationResult for how branches
    are grouped."""

    point_number: int
    """This point's position within its branch, as a whole number
    counting from 1, exactly as Auto-07p numbered it (its own "PT"
    column). Like branch_number, this is one of Auto-07p's own
    identifiers, not 0-indexed like parameters and state below -
    keeping Auto-07p's own numbering here makes it possible to
    cross-reference Auto-07p's raw output files directly, for example
    while debugging."""

    point_type: PointType
    """What kind of point this is."""

    point_type_code: int
    """Auto-07p's own raw numeric code for point_type (its "TY"
    column), kept alongside point_type so that Auto-07p's manual can
    be cross-referenced directly by the exact code it uses."""

    label: int
    """A whole number Auto-07p assigned this point as a unique
    identifier, or 0 if this point was not saved as a labeled point.
    See is_labeled."""

    parameters: tuple[float, ...]
    """The model's parameter values at this point, as a 0-indexed
    tuple of numbers: parameters[0] is the value of the first
    parameter being continued, and so on - the same order as the par
    argument passed to the model's func and stpnt functions."""

    state: tuple[float, ...]
    """The values of the model's state variables at this point, as a
    0-indexed tuple of numbers: state[0] is the first state variable,
    and so on - the same order as the u argument passed to the
    model's func and stpnt functions."""

    solution_measure: float
    """A single summary number for this point's solution. Auto-07p's
    own manual calls this a "solution measure"; by default it is the
    solution's L2-norm, i.e. the square root of the sum of the
    squares of the values in state."""

    @property
    def is_labeled(self) -> bool:
        """True if Auto-07p saved this point as a labeled point (see
        label), false otherwise.
        """
        return self.label != 0


@dataclasses.dataclass(frozen=True)
class SolutionBranch:
    """All the points Auto-07p computed along one continuous solution
    family during a run.

    A SolutionBranch is not usually constructed directly - it is
    produced by parsing Auto-07p's own output (see bifpy._parsing).

    Example: to plot a simple bifurcation diagram for a branch with a
    single parameter and a single state variable,

        parameter_values = [point.parameters[0] for point in branch.points]
        state_values = [point.state[0] for point in branch.points]
        matplotlib.pyplot.plot(parameter_values, state_values)
    """

    branch_number: int
    """This branch's identifier, exactly as Auto-07p numbered it."""

    points: tuple[SolutionPoint, ...]
    """The points Auto-07p computed along this branch, in the order
    it computed them, all sharing this branch_number."""

    @property
    def labeled_points(self) -> tuple[SolutionPoint, ...]:
        """The subset of points that were saved as labeled points
        (see SolutionPoint.is_labeled), in the same order as points.
        """
        return tuple(point for point in self.points if point.is_labeled)


@dataclasses.dataclass(frozen=True)
class ContinuationResult:
    """Everything bifpy parsed from one Auto-07p continuation run.

    A ContinuationResult is not usually constructed directly - it is
    returned by functions that run a continuation (see
    bifpy._process.run_continuation).
    """

    branches: tuple[SolutionBranch, ...]
    """The branches computed during this run. Currently always holds
    exactly one branch, since bifpy does not yet support switching
    onto a new branch at a BRANCH_POINT."""
