"""Data structures describing the results of an Auto-07p continuation
run.

Auto-07p follows ("continues") a family of solutions to a model as
one of the model's parameters is varied, computing many points along
the way. This module defines the objects bifpy uses to represent
that: PointType classifies what kind of point Auto-07p found at each
step (an ordinary point, or something special such as a bifurcation);
SolutionPoint holds everything about one such point, including,
where available, its Tangent (the direction the solution curve was
heading in there, used to restart a continuation from that point -
see bifpy.auto._process.restart); SolutionBranch groups all
the points from one continuous solution family; and ContinuationResult
is everything bifpy parsed from a single continuation run.

A user of bifpy does not construct any of these directly - they are
returned by functions that run a continuation (see
bifpy.auto._process.run). A typical way to use the result of
one of those functions looks like this::

    result = run(...)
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
    can switch onto the other family at a point like this. Where the
    two families are equilibria of an ODE, this is often more
    specifically called a transcritical bifurcation (the two families
    simply cross) or, in the presence of a symmetry, a pitchfork
    bifurcation (a single family splits into two)."""

    FOLD = enum.auto()
    """A point where the solution curve turns back on itself (also
    called a limit point, or - especially in a first course on
    dynamical systems, e.g. via Strogatz - a saddle-node bifurcation).
    Past this point, the parameter being varied starts moving in the
    opposite direction even as the curve continues smoothly."""

    HOPF_BIFURCATION = enum.auto()
    """A point where a steady state's stability changes and a family
    of periodic oscillations branches off from it."""

    PERIOD_DOUBLING = enum.auto()
    """A point on a family of periodic orbits where a new family of
    periodic orbits, with roughly twice the period, branches off. Also
    called a flip bifurcation, particularly in the literature on maps
    (discrete-time dynamical systems), where repeated period-doubling
    is a common route to chaos."""

    TORUS = enum.auto()
    """A point where a family of periodic orbits loses stability to
    quasi-periodic motion (motion that winds around a torus-shaped
    surface rather than repeating exactly). Also called, and at least
    as commonly as "torus bifurcation" in the research literature, a
    Neimark-Sacker bifurcation."""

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
    """A point where a FOLD and a HOPF_BIFURCATION coincide - one of
    the best-studied codimension-2 bifurcations, often written BT."""

    CUSP = enum.auto()
    """A point where two curves of FOLD points meet tangentially. The
    local behaviour near a cusp point is the same as in the "cusp
    catastrophe" of catastrophe theory."""

    ZERO_HOPF = enum.auto()
    """A point where a Hopf bifurcation's oscillation frequency drops
    to zero, coinciding with another kind of bifurcation. Also called
    a fold-Hopf bifurcation, at least as commonly as "zero-Hopf" in
    the research literature."""

    GENERALIZED_HOPF = enum.auto()
    """A point on a curve of Hopf bifurcations where the bifurcation
    changes from producing small stable oscillations to producing
    small unstable ones (or vice versa). Also called a Bautin
    bifurcation, after the mathematician who first studied it."""

    FOLD_FLIP = enum.auto()
    """A point where a FOLD and a PERIOD_DOUBLING bifurcation
    coincide, for maps (discrete-time dynamical systems). Also called
    a fold-period-doubling bifurcation."""

    FOLD_TORUS = enum.auto()
    """A point where a FOLD and a TORUS bifurcation coincide, for
    maps (discrete-time dynamical systems). Also called a
    fold-Neimark-Sacker bifurcation."""

    FLIP_TORUS = enum.auto()
    """A point where a PERIOD_DOUBLING and a TORUS bifurcation
    coincide, for maps (discrete-time dynamical systems). Also called
    a period-doubling-Neimark-Sacker bifurcation."""

    TORUS_TORUS = enum.auto()
    """A point where two TORUS bifurcations coincide, for maps
    (discrete-time dynamical systems). Also called a double
    Neimark-Sacker bifurcation."""

    RESONANCE_1_1 = enum.auto()
    """A point of especially strong 1:1 resonance between two of the
    system's oscillation modes - one of the four "strong resonance"
    points (see also RESONANCE_1_2, RESONANCE_1_3, RESONANCE_1_4)."""

    RESONANCE_1_2 = enum.auto()
    """A point of especially strong 1:2 resonance between two of the
    system's oscillation modes - one of the four "strong resonance"
    points (see also RESONANCE_1_1, RESONANCE_1_3, RESONANCE_1_4)."""

    RESONANCE_1_3 = enum.auto()
    """A point of especially strong 1:3 resonance between two of the
    system's oscillation modes - one of the four "strong resonance"
    points (see also RESONANCE_1_1, RESONANCE_1_2, RESONANCE_1_4)."""

    RESONANCE_1_4 = enum.auto()
    """A point of especially strong 1:4 resonance between two of the
    system's oscillation modes - one of the four "strong resonance"
    points (see also RESONANCE_1_1, RESONANCE_1_2, RESONANCE_1_3)."""


class Stability(enum.Enum):
    """Whether a computed point is dynamically stable: whether a
    system started very close to it would stay close to it (STABLE)
    or move away (UNSTABLE).

    Auto-07p determines this from the eigenvalues of the Jacobian, for
    an equilibrium, or the Floquet multipliers, for a periodic orbit
    (see SolutionPoint.stability) - a point is STABLE exactly when
    every one of these indicates stability. Not every problem type has
    an associated notion of stability at all: an algebraic system, for
    example, is just an equation, with no dynamics to be stable or
    unstable - see NOT_EVALUATED.

    This is deliberately a three-valued enum rather than a plain
    True/False value. A plain boolean would need to answer some
    question when stability was never evaluated in the first place,
    and both plausible answers (True or False) would silently claim
    something Auto-07p never actually determined. Because an enum
    member is not itself boolean-shaped, code like
    "if point.stability:" does not read as a natural thing to write
    the way "if point.is_stable:" would - compare
    "if point.stability == Stability.STABLE:" instead, which is
    unambiguous by construction.
    """

    STABLE = enum.auto()
    """Every eigenvalue/Floquet multiplier indicates stability."""

    UNSTABLE = enum.auto()
    """At least one eigenvalue/Floquet multiplier indicates
    instability."""

    NOT_EVALUATED = enum.auto()
    """Auto-07p does not compute stability for this problem type (for
    example, an algebraic system, which has no associated dynamics).
    This is not the same as UNSTABLE - it means the question was never
    asked, not that the answer was no."""


@dataclasses.dataclass(frozen=True)
class PeriodicOrbitTangent:
    """The tangent vector to the family of periodic orbits at a
    labeled point on a periodic-orbit branch, as Auto-07p computed it
    during the continuation run that found this point.

    This is the periodic-orbit equivalent of Tangent (see that class
    for the general idea: the derivative of a point's position with
    respect to the solution curve's own arclength, in pseudo-arclength
    continuation). The difference is exactly the same difference
    between SolutionPoint.state and PeriodicOrbit.state: a periodic
    orbit's own "position" is not a handful of numbers but an entire
    discretized mesh around the cycle, so its tangent is correspondingly
    one direction vector per mesh point, not a single flat vector -
    each entry of state below is the rate of change, with respect to
    arclength, of the corresponding entry of PeriodicOrbit.state.

    This is what a restart continuation (see
    bifpy.auto._process.restart) uses to resume computing
    exactly where a previous periodic-orbit run left off. Unlike the
    algebraic/equilibrium case, this data is not optional for a
    correct restart: Auto-07p's own extended-system setup for
    continuing a locus of periodic-orbit special points (for example a
    fold of periodic orbits) uses it directly rather than recomputing
    it fresh, so restarting without it converges to a different,
    incorrect point.

    A PeriodicOrbitTangent is not usually constructed directly - it is
    produced by parsing Auto-07p's own output (see bifpy.auto._parsing).
    """

    active_parameters: tuple[int, ...]
    """Which of the model's parameters were free (being continued) in
    the run that computed this tangent, as 1-based indices - the same
    convention as Tangent.active_parameters and the icu argument to
    bifpy.auto._process.run. parameters below has one value
    per entry here, in the same order."""

    parameters: tuple[float, ...]
    """The rate of change of each of active_parameters with respect to
    the curve's arclength, in the same order as active_parameters -
    Auto-07p's own RLDOT."""

    state: tuple[tuple[float, ...], ...]
    """The rate of change of each mesh point's state, with respect to
    the curve's arclength, as a 0-indexed tuple with one entry per
    value in the orbit's own PeriodicOrbit.normalized_time: state[i]
    is the tangent at PeriodicOrbit.normalized_time[i] (matching
    PeriodicOrbit.state[i] exactly - both indexed the same way, over
    the same mesh), itself a tuple in the same order as the u argument
    passed to the model's func and stpnt functions - Auto-07p's own
    UDOTPS."""


@dataclasses.dataclass(frozen=True)
class PeriodicOrbit:
    """The full computed shape of one periodic orbit: the values of a
    system's state variables sampled at many points around one full
    cycle, together with the cycle's period.

    Continuing a family of periodic orbits (see bifpy.auto._parsing and
    auto/capi/bifpy_capi.f90's IPS_PERIODIC_ORBIT) is unlike
    continuing a family of algebraic solutions in one important way:
    each point along the branch is not a single value, but an entire
    periodic orbit, so Auto-07p only keeps the full shape of an orbit
    for labeled points (see SolutionPoint.periodic_orbit and
    SolutionPoint.is_labeled) rather than for every point - Auto-07p's
    own manual recommends this as ordinary practice, to keep output
    volume manageable, not as a limitation particular to bifpy.

    A PeriodicOrbit is not usually constructed directly - it is
    produced by parsing Auto-07p's own output (see bifpy.auto._parsing).

    Also reused, unchanged, for a periodic wave train
    (IPS_PARABOLIC_WAVE_TRAIN): auto/src/parabolic.f90's own IPS=12
    dispatch reuses periodic.f90's BCPS/ICPS/STPNPS/FNCSPS verbatim,
    the exact machinery IPS_PERIODIC_ORBIT itself uses - since a wave train
    genuinely is periodic (it repeats over and over, in space rather
    than in time), unlike a homoclinic or heteroclinic orbit (see
    HomoclinicOrbit instead, deliberately not reused here for exactly
    that reason). For a wave train, period below means the wave
    train's own spatial period (wavelength), and normalized_time below
    means normalized position along it - not time at all.

    Example: to plot the shape of a periodic orbit in the (state[0],
    state[1]) plane,

        x_values = [state[0] for state in orbit.state]
        y_values = [state[1] for state in orbit.state]
        matplotlib.pyplot.plot(x_values, y_values)
    """

    period: float
    """How long it takes the system to complete one full cycle of
    this orbit, in the model's own time units - or, for a periodic
    wave train (IPS_PARABOLIC_WAVE_TRAIN), the wave train's own
    spatial period (wavelength), in the model's own space units."""

    normalized_time: tuple[float, ...]
    """The phase of each sampled point around the cycle, as a
    0-indexed tuple of numbers from 0.0 (the start of the cycle) to
    1.0 (back where it started, one full period later). Multiplying a
    value here by period gives the actual elapsed time since the
    start of the cycle. These are not necessarily evenly spaced:
    Auto-07p concentrates more of them where the orbit's shape is
    changing fastest."""

    state: tuple[tuple[float, ...], ...]
    """The values of the model's state variables around the cycle, as
    a 0-indexed tuple with one entry per value in normalized_time:
    state[i] is the state at normalized_time[i], itself a tuple in
    the same order as the u argument passed to the model's func and
    stpnt functions (so state[i][0] is the first state variable's
    value at that phase, and so on)."""

    mesh_interval_count: int
    """How many intervals Auto-07p divided the cycle into for its own
    orthogonal-collocation discretization at this point - Auto-07p's
    own NTST. Together with collocation_points_per_interval below,
    this determines len(normalized_time): there is one mesh point at
    the start of the cycle, plus one more per collocation point in
    every interval (len(normalized_time) == mesh_interval_count *
    collocation_points_per_interval + 1). Auto-07p can adapt this
    (and where the intervals fall) as a continuation progresses (see
    the iad setting to bifpy.auto._process.run), so this can
    differ between points on the same branch, not just between runs."""

    collocation_points_per_interval: int
    """How many collocation points Auto-07p used within each mesh
    interval at this point - Auto-07p's own NCOL. See
    mesh_interval_count above for how the two together determine
    len(normalized_time)."""

    tangent: PeriodicOrbitTangent | None = None
    """The tangent vector to the family of periodic orbits at this
    orbit - see PeriodicOrbitTangent for what this means and why it
    is useful (in particular, for restarting a continuation from this
    exact point - see bifpy.auto._process.restart). None
    unless bifpy asked Auto-07p to write this data and it was present
    - true for every PeriodicOrbit bifpy itself produces today, since
    it always does."""


@dataclasses.dataclass(frozen=True)
class HomoclinicOrbitTangent:
    """The tangent vector to the family of homoclinic (or heteroclinic)
    orbits at a labeled point on a HomCont branch, as Auto-07p computed
    it during the continuation run that found this point - the HomCont
    equivalent of PeriodicOrbitTangent (see that class for the full
    explanation; the two are identical in shape and meaning, field for
    field, only the problem type differs).

    This is what a restart continuation (see
    bifpy.auto._process.restart) uses to resume computing
    exactly where a previous HomCont run left off - not optional for a
    correct restart, the same way PeriodicOrbitTangent is not.

    A HomoclinicOrbitTangent is not usually constructed directly - it
    is produced by parsing Auto-07p's own output (see bifpy.auto._parsing).
    """

    active_parameters: tuple[int, ...]
    """Which of the model's parameters were free (being continued) in
    the run that computed this tangent, as 1-based indices - the same
    convention as Tangent.active_parameters and the icu argument to
    bifpy.auto._process.run. parameters below has one value
    per entry here, in the same order."""

    parameters: tuple[float, ...]
    """The rate of change of each of active_parameters with respect to
    the curve's arclength, in the same order as active_parameters -
    Auto-07p's own RLDOT."""

    state: tuple[tuple[float, ...], ...]
    """The rate of change of each mesh point's state, with respect to
    the curve's arclength, as a 0-indexed tuple with one entry per
    value in the orbit's own HomoclinicOrbit.normalized_time: state[i]
    is the tangent at HomoclinicOrbit.normalized_time[i] (matching
    HomoclinicOrbit.state[i] exactly - both indexed the same way, over
    the same mesh), itself a tuple in the same order as the u argument
    passed to the model's func and stpnt functions - Auto-07p's own
    UDOTPS."""


@dataclasses.dataclass(frozen=True)
class HomoclinicOrbit:
    """The full computed shape of one homoclinic (or heteroclinic)
    orbit: the values of a system's state variables sampled at many
    points along the orbit, truncated to a finite interval of time -
    an orbit that leaves a saddle equilibrium along its unstable
    manifold and returns to it (the same equilibrium, for a homoclinic
    orbit; a different one, for a heteroclinic orbit) along its stable
    manifold, in the infinite-time limit in both directions. Auto-07p
    can only ever represent the truncated version, since a numerical
    mesh cannot span infinite time - see truncation_length below.

    This is deliberately not called PeriodicOrbit, even though
    Auto-07p writes it using the exact same underlying mechanism
    (auto/src/bvp.f90's WRTBV8, shared by every problem type built on
    top of Auto-07p's general boundary value problem machinery,
    periodic orbits and IPS_HOMCONT alike): a homoclinic orbit is not
    periodic - it does not repeat - so calling its own length in time
    a "period" would be a real, not just cosmetic, domain error.

    Continuing a family of homoclinic orbits (see bifpy.auto._parsing and
    auto/capi/bifpy_capi.f90's IPS_HOMCONT) is unlike continuing a
    family of algebraic solutions in one important way: each point
    along the branch is not a single value, but an entire orbit, so
    Auto-07p only keeps the full shape for labeled points (see
    SolutionPoint.homoclinic_orbit and SolutionPoint.is_labeled)
    rather than for every point - the same practice periodic orbits
    follow, and for the same reason (keeping output volume
    manageable).

    A HomoclinicOrbit is not usually constructed directly - it is
    produced by parsing Auto-07p's own output (see bifpy.auto._parsing).
    """

    truncation_length: float
    """How far the truncated orbit extends in time, in total, from one
    end of the mesh to the other, in the model's own time units -
    Auto-07p's own reserved PAR(11) (see
    bifpy.auto.HOMCONT_ORBIT_LENGTH_INDEX). Not the
    orbit's true duration (infinite, in both directions, since it only
    ever exactly leaves and returns to the equilibrium in the limit) -
    only how much of it this particular truncation covers."""

    normalized_time: tuple[float, ...]
    """Each sampled point's position along the truncated orbit, as a
    0-indexed tuple of numbers from 0.0 (one end of the truncated
    interval) to 1.0 (the other end). Multiplying a value here by
    truncation_length does not necessarily give elapsed time from a
    fixed origin the way it does for PeriodicOrbit's own
    normalized_time - where the truncated interval's own time origin
    falls is a modeling choice (see the model's own stpnt callback),
    not something Auto-07p fixes by convention. These are not
    necessarily evenly spaced: Auto-07p concentrates more of them
    where the orbit's shape is changing fastest."""

    state: tuple[tuple[float, ...], ...]
    """The values of the model's state variables along the orbit, as a
    0-indexed tuple with one entry per value in normalized_time:
    state[i] is the state at normalized_time[i], itself a tuple in the
    same order as the u argument passed to the model's func and stpnt
    functions."""

    mesh_interval_count: int
    """How many intervals Auto-07p divided the truncated orbit into
    for its own orthogonal-collocation discretization at this point -
    Auto-07p's own NTST. Together with collocation_points_per_interval
    below, this determines len(normalized_time) - see
    PeriodicOrbit.mesh_interval_count for the exact relationship,
    identical here."""

    collocation_points_per_interval: int
    """How many collocation points Auto-07p used within each mesh
    interval at this point - Auto-07p's own NCOL. See
    mesh_interval_count above for how the two together determine
    len(normalized_time)."""

    tangent: HomoclinicOrbitTangent | None = None
    """The tangent vector to the family of homoclinic/heteroclinic
    orbits at this orbit - see HomoclinicOrbitTangent for what this
    means and why it is useful (in particular, for restarting a
    continuation from this exact point - see
    bifpy.auto._process.restart). None unless bifpy asked
    Auto-07p to write this data and it was present - true for every
    HomoclinicOrbit bifpy itself produces today, since it always
    does."""


@dataclasses.dataclass(frozen=True)
class OptimalityOrbitTangent:
    """The tangent vector to the family of (primal, adjoint) periodic
    orbit pairs at a labeled point of an optimization-of-periodic-
    solutions continuation
    (bifpy.auto._capi.IPS_OPTIMIZATION_OF_PERIODIC_SOLUTIONS), as Auto-07p
    computed it during the continuation run that found this point -
    the optimization equivalent of PeriodicOrbitTangent (see that
    class for the full explanation; the two are identical in shape and
    meaning, field for field, only the problem type - and the doubled
    state OptimalityOrbit.state has, see its own docstring - differ).

    This is what a restart continuation (see
    bifpy.auto._process.restart) uses to resume computing
    exactly where a previous optimization-of-periodic-solutions run
    left off - not optional for a correct restart, the same way
    PeriodicOrbitTangent is not. In particular, this is what makes
    Auto-07p's own branch-switching at a located extremum (onto the
    family with nonzero adjoint variables - the manual's own "ops"
    demo Run 4) possible at all: without it, restarting from an
    extremum point already found by this problem type is not possible
    (see OptimalityOrbit's own docstring for why bifpy did not attach
    this data when this problem type first landed, and why it does
    now).

    An OptimalityOrbitTangent is not usually constructed directly - it
    is produced by parsing Auto-07p's own output (see bifpy.auto._parsing).
    """

    active_parameters: tuple[int, ...]
    """Which of the model's parameters were free (being continued) in
    the run that computed this tangent, as 1-based indices - the same
    convention as Tangent.active_parameters and the icu argument to
    bifpy.auto._process.run. parameters below has one value
    per entry here, in the same order."""

    parameters: tuple[float, ...]
    """The rate of change of each of active_parameters with respect to
    the curve's arclength, in the same order as active_parameters -
    Auto-07p's own RLDOT."""

    state: tuple[tuple[float, ...], ...]
    """The rate of change of each mesh point's (primal, adjoint)
    state, with respect to the curve's arclength, as a 0-indexed tuple
    with one entry per value in the orbit's own
    OptimalityOrbit.normalized_time: state[i] is the tangent at
    OptimalityOrbit.normalized_time[i] (matching
    OptimalityOrbit.state[i] exactly - both indexed the same way, over
    the same mesh, and both the same doubled length - see
    OptimalityOrbit.state's own docstring), itself a tuple in the same
    order as OptimalityOrbit.state's own entries - Auto-07p's own
    UDOTPS."""


@dataclasses.dataclass(frozen=True)
class OptimalityOrbit:
    """The full computed shape of one point of an optimization-of-
    periodic-solutions continuation
    (bifpy.auto._capi.IPS_OPTIMIZATION_OF_PERIODIC_SOLUTIONS): a *pair* of
    orbits sampled at many points around one full cycle - the model's
    own periodic orbit (the "primal" solution, exactly what
    PeriodicOrbit.state would hold for this same orbit under
    IPS_PERIODIC_ORBIT), together with Auto-07p's own automatically-
    built adjoint/costate system (a second periodic function, the same
    length as the primal state, that vanishes identically away from a
    located extremum and only becomes genuinely nonzero on the branch
    Auto-07p's own branch-switching, at that extremum, produces - see
    OptimalityOrbitTangent's own docstring).

    Deliberately not called PeriodicOrbit and not reusing it, even
    though Auto-07p writes it using the exact same underlying
    mechanism (auto/src/bvp.f90's WRTBV8) - unlike every other type in
    this module that makes that same choice (HomoclinicOrbit,
    BoundaryValueSolution), the reason here is not that this isn't
    periodic (it is - see period below) but that state itself has a
    different *meaning* than PeriodicOrbit.state's own: silently
    presenting this doubled, mixed primal+adjoint vector as if it were
    just the model's own state would be actively misleading, not
    merely incomplete - this type's own docstring exists specifically
    to make that doubling explicit.

    A caller that only needs the primal periodic orbit itself
    (ignoring the adjoint half) can take state[i][:len(state[i]) // 2]
    for each mesh point.

    An OptimalityOrbit is not usually constructed directly - it is
    produced by parsing Auto-07p's own output (see bifpy.auto._parsing).
    """

    period: float
    """How long it takes the system to complete one full cycle of the
    underlying periodic orbit, in the model's own time units -
    Auto-07p's own reserved PAR(11) (see bifpy.auto._capi.PERIOD_INDEX),
    the same meaning as PeriodicOrbit.period."""

    normalized_time: tuple[float, ...]
    """The phase of each sampled point around the cycle, as a
    0-indexed tuple of numbers from 0.0 (the start of the cycle) to
    1.0 (back where it started, one full period later) - the same
    meaning as PeriodicOrbit.normalized_time."""

    state: tuple[tuple[float, ...], ...]
    """The values of the model's state variables, followed by the
    adjoint/costate system's own values, around the cycle, as a
    0-indexed tuple with one entry per value in normalized_time:
    state[i] is the (primal, adjoint) state at normalized_time[i],
    itself a tuple TWICE as long as the u argument passed to the
    model's own func - the first half in the same order as func's own
    state (so state[i][0] is the first state variable's value at that
    phase, and so on, exactly matching PeriodicOrbit.state), the
    second half the adjoint/costate system's own values, in the same
    order (auto/src/optimization.f90's own AUTOOP builds this as an
    AP%NDIM=2*NDIM extension)."""

    mesh_interval_count: int
    """How many intervals Auto-07p divided the cycle into for its own
    orthogonal-collocation discretization at this point - Auto-07p's
    own NTST. See PeriodicOrbit.mesh_interval_count for the exact
    relationship to len(normalized_time), identical here."""

    collocation_points_per_interval: int
    """How many collocation points Auto-07p used within each mesh
    interval at this point - Auto-07p's own NCOL. See
    mesh_interval_count above for how the two together determine
    len(normalized_time)."""

    tangent: OptimalityOrbitTangent | None = None
    """The tangent vector to the family of (primal, adjoint) orbit
    pairs at this orbit - see OptimalityOrbitTangent for what this
    means and why it is useful (in particular, for restarting a
    continuation from this exact point - see
    bifpy.auto._process.restart). None unless bifpy asked
    Auto-07p to write this data and it was present - true for every
    OptimalityOrbit bifpy itself produces today, since it always
    does."""


@dataclasses.dataclass(frozen=True)
class BoundaryValueSolutionTangent:
    """The tangent vector to the solution family at a labeled point of
    a general boundary value problem
    (bifpy.auto._capi.IPS_GENERAL_BVP/IPS_GENERAL_BVP_WITH_FLOQUET_MULTIPLIERS),
    as Auto-07p computed it during the continuation run that found this
    point - the general-BVP equivalent of PeriodicOrbitTangent (see
    that class for the full explanation; the two are identical in
    shape and meaning, field for field, only the problem type differs).

    This is what a restart continuation (see
    bifpy.auto._process.restart) uses to resume computing
    exactly where a previous general-BVP run left off - not optional
    for a correct restart, the same way PeriodicOrbitTangent is not.

    A BoundaryValueSolutionTangent is not usually constructed directly
    - it is produced by parsing Auto-07p's own output (see
    bifpy.auto._parsing).
    """

    active_parameters: tuple[int, ...]
    """Which of the model's parameters were free (being continued) in
    the run that computed this tangent, as 1-based indices - the same
    convention as Tangent.active_parameters and the icu argument to
    bifpy.auto._process.run. parameters below has one value
    per entry here, in the same order."""

    parameters: tuple[float, ...]
    """The rate of change of each of active_parameters with respect to
    the curve's arclength, in the same order as active_parameters -
    Auto-07p's own RLDOT."""

    state: tuple[tuple[float, ...], ...]
    """The rate of change of each mesh point's state, with respect to
    the curve's arclength, as a 0-indexed tuple with one entry per
    value in the solution's own BoundaryValueSolution.normalized_time:
    state[i] is the tangent at BoundaryValueSolution.normalized_time[i]
    (matching BoundaryValueSolution.state[i] exactly - both indexed
    the same way, over the same mesh), itself a tuple in the same
    order as the u argument passed to the model's func and stpnt
    functions - Auto-07p's own UDOTPS."""


@dataclasses.dataclass(frozen=True)
class BoundaryValueSolution:
    """The full computed shape of one solution to a general boundary
    value problem
    (bifpy.auto._capi.IPS_GENERAL_BVP/IPS_GENERAL_BVP_WITH_FLOQUET_MULTIPLIERS):
    the values of a system's state variables sampled at many points
    across the problem's own domain.

    Deliberately not called PeriodicOrbit, even though Auto-07p writes
    it using the exact same underlying mechanism
    (auto/src/bvp.f90's WRTBV8, shared by every problem type built on
    top of Auto-07p's general boundary value problem machinery - the
    same reason HomoclinicOrbit exists as its own type rather than
    reusing PeriodicOrbit): a general BVP is not periodic in any
    universal sense the way a periodic orbit or a periodic wave train
    is - it is an arbitrary boundary value problem over a fixed
    abstract domain, whatever the model's own bcnd/icnd make of it -
    so there is no field here analogous to PeriodicOrbit's own period
    (or HomoclinicOrbit's own truncation_length): unlike those two,
    Auto-07p does not reserve any particular parameter index by
    convention for a general BVP's own "domain length", if the model
    even has one (a model that does can just use an ordinary parameter
    for it, the same way examples/auto/brusselator_pde_time_evolution_continuation.py
    does via bifpy.auto.PARABOLIC_DOMAIN_LENGTH_INDEX for a different
    problem type).

    Continuing a general boundary value problem is unlike continuing a
    family of algebraic solutions in the same way a periodic orbit is:
    each point along the branch is not a single value but an entire
    mesh profile, so Auto-07p only keeps the full shape for labeled
    points (see SolutionPoint.boundary_value_solution and
    SolutionPoint.is_labeled) rather than for every point.

    A BoundaryValueSolution is not usually constructed directly - it
    is produced by parsing Auto-07p's own output (see bifpy.auto._parsing).

    Example: to plot the shape of a solution in the (state[0],
    state[1]) plane,

        x_values = [state[0] for state in solution.state]
        y_values = [state[1] for state in solution.state]
        matplotlib.pyplot.plot(x_values, y_values)
    """

    normalized_time: tuple[float, ...]
    """Each sampled mesh point's position across the domain, as a
    0-indexed tuple of numbers from 0.0 to 1.0 - Auto-07p's own
    normalized independent variable (which may or may not represent
    literal time, depending on the model - see
    PeriodicOrbit.normalized_time for the same caveat, already
    established there for a periodic wave train's own spatial
    position). These are not necessarily evenly spaced: Auto-07p
    concentrates more of them where the solution's shape is changing
    fastest."""

    state: tuple[tuple[float, ...], ...]
    """The values of the model's state variables across the domain, as
    a 0-indexed tuple with one entry per value in normalized_time:
    state[i] is the state at normalized_time[i], itself a tuple in
    the same order as the u argument passed to the model's func and
    stpnt functions."""

    mesh_interval_count: int
    """How many intervals Auto-07p divided the domain into for its own
    orthogonal-collocation discretization at this point - Auto-07p's
    own NTST. Together with collocation_points_per_interval below,
    this determines len(normalized_time) - see
    PeriodicOrbit.mesh_interval_count for the exact relationship,
    identical here."""

    collocation_points_per_interval: int
    """How many collocation points Auto-07p used within each mesh
    interval at this point - Auto-07p's own NCOL. See
    mesh_interval_count above for how the two together determine
    len(normalized_time)."""

    tangent: BoundaryValueSolutionTangent | None = None
    """The tangent vector to the solution family at this point - see
    BoundaryValueSolutionTangent for what this means and why it is
    useful. None unless bifpy asked Auto-07p to write this data and it
    was present - true for every BoundaryValueSolution bifpy itself
    produces today, since it always does."""


class NamedValues(tuple):
    """A tuple of numbers that can also be indexed by name, mirroring
    real Auto-07p's own name-based access to PAR(*)/U(*) once a c.*
    file's own parnames/unames AUTO-constant has named a slot (see the
    manual's "Parameter Names" section, and the parnames=/unames=
    arguments to bifpy.auto.run/restart). Every field this
    module documents as "a 0-indexed tuple of numbers" and built from
    values Auto-07p itself indexes by PAR(*) or U(*) - SolutionPoint's
    own parameters/state/all_parameters, Tangent's own parameters/state
    (and the same-shaped fields on PeriodicOrbitTangent/
    HomoclinicOrbitTangent/OptimalityOrbitTangent/
    BoundaryValueSolutionTangent), and each mesh point of PeriodicOrbit/
    HomoclinicOrbit/OptimalityOrbit/BoundaryValueSolution's own state -
    is one of these, not a plain tuple, whenever it came from a run or
    restart call. This is purely additive: every existing use of one of
    these fields (iterating over it, indexing it with a plain int, or
    comparing it against a plain tuple/list of numbers) keeps working
    identically - NamedValues is a genuine tuple subclass, not merely
    tuple-like.

    A position with no name registered (via parnames/unames, or
    because a caller never passed either at all) still has a name here:
    an automatically generated placeholder, exactly matching real
    Auto-07p's own convention (its own Python AUTOParameters.__init__:
    "PAR(%d)"%(i+1)) - "PAR(3)"/"U(2)" and so on, using whichever of
    Auto-07p's own PAR(*)/U(*) numbering actually applies at that
    position (see names below). A placeholder is looked up the exact
    same way a real, caller-supplied name is - int(values['PAR(3)'])
    always finds position 3 - not a special case.

    int(key) -> the value at that position, 0-indexed exactly like a
    plain tuple (not Auto-07p's own 1-based PAR(*)/U(*) numbering, and
    not real Auto-07p's own AUTOParameters, which deliberately departs
    from its sibling Point class to be 1-based instead - bifpy keeps
    its own existing, uniform 0-based convention for every field here,
    the same convention parameters/state have always used).

    str(key) -> the value whose name is key. Raises KeyError if key
    does not match any position's own name (real or placeholder).

    A list of int/str (mixed freely), a slice, or None -> a new
    NamedValues holding just the selected positions, in the order
    given (a list may repeat a position; order is otherwise preserved) -
    None selects every position, equivalent to [:]. This is what makes
    values[['alpha', 'beta']] (or values[:]) a smaller sub-object of
    the same kind, matching real Auto-07p's own Point.__getitem__
    exactly (the manual's own worked example, mirrored here so a real
    c.* file's own script using this same pattern needs no translation
    at all).

    A NamedValues is not usually constructed directly - see
    from_registered_names below, used throughout bifpy.auto._process.
    """

    def __new__(cls, values, names):
        instance = super().__new__(cls, values)
        names = tuple(names)
        if len(names) != len(instance):
            raise ValueError(
                f"NamedValues given {len(instance)} values but {len(names)} names - "
                f"these must be the same length."
            )
        instance._names = tuple(names)
        return instance

    @classmethod
    def from_registered_names(cls, values, registered_names, prefix, indices=None):
        """Builds a NamedValues from plain values (0-indexed) and
        registered_names, a parnames-/unames-style {1-based Auto-07p
        PAR(*)/U(*) index: name} dict (None or {} for "nothing
        registered" - every position then gets an auto-generated
        placeholder name - see this class's own docstring).

        indices gives each position's own 1-based PAR(*)/U(*) index,
        used both to look a position up in registered_names and to
        build its own placeholder name when it is not there. Defaults
        to 1, 2, 3, ... (position i means PAR(i+1)/U(i+1) - true for
        SolutionPoint.state and SolutionPoint.all_parameters, and for
        an ordinary mesh-point state row); pass icu itself for
        SolutionPoint.parameters (position i there means PAR(icu[i]),
        not PAR(i+1) - see that field's own docstring), or a tangent's
        own active_parameters for Tangent.parameters/the equivalent
        field on PeriodicOrbitTangent and its own siblings.

        Falls back to the plain 1, 2, 3, ... default whenever indices
        does not have exactly one entry per value - this happens for
        SolutionPoint.parameters under
        IPS_OPTIMIZATION_OF_PERIODIC_SOLUTIONS specifically, whose own
        icu deliberately does not correspond one-to-one with Auto-07p's
        own reported free parameters (some icu entries there are
        optimality-functional monitoring flags, not real parameter
        indices at all - see that constant's own docstring in
        bifpy.auto._capi). Rather than guess which of icu's own entries
        the values actually correspond to (position 0 is always
        PAR(icu[0]) - see bifpy.auto._parsing._parse_point_line's own
        docstring - but nothing guarantees this for later positions
        once the two lengths disagree), this falls back to an honestly
        uninformative placeholder instead of a name that could be
        confidently wrong.
        """
        values = tuple(values)
        if indices is None or len(indices) != len(values):
            indices = range(1, len(values) + 1)
        names = tuple(
            (registered_names or {}).get(index, f"{prefix}({index})")
            for index in indices
        )
        return cls(values, names)

    @property
    def names(self):
        """This NamedValues's own names, in the same order as its
        values - real names where parnames/unames registered one,
        an auto-generated placeholder everywhere else (see this
        class's own docstring)."""
        return self._names

    def _resolve_indices(self, key):
        if key is None:
            return range(len(self))
        if isinstance(key, slice):
            return range(*key.indices(len(self)))
        resolved = []
        for entry in key:
            if isinstance(entry, str):
                resolved.append(self._name_to_index(entry))
            else:
                resolved.append(entry)
        return resolved

    def _name_to_index(self, name):
        try:
            return self._names.index(name)
        except ValueError:
            raise KeyError(
                f"{name!r} is not one of this NamedValues's own names "
                f"({', '.join(self._names)})."
            ) from None

    def __getitem__(self, key):
        if isinstance(key, str):
            return tuple.__getitem__(self, self._name_to_index(key))
        if isinstance(key, int) and not isinstance(key, bool):
            return tuple.__getitem__(self, key)
        # A slice, None, or a list/tuple of int/str entries (mixed freely).
        indices = self._resolve_indices(key)
        return NamedValues(
            (tuple.__getitem__(self, i) for i in indices),
            (self._names[i] for i in indices),
        )

    def __repr__(self):
        body = ", ".join(f"{name}={value!r}" for name, value in zip(self._names, self))
        return f"{type(self).__name__}({body})"


@dataclasses.dataclass(frozen=True)
class Tangent:
    """The tangent vector to the solution curve at a labeled point, as
    Auto-07p computed it during the continuation run that found this
    point.

    Auto-07p's continuation algorithm (pseudo-arclength continuation -
    see Keller, "Numerical Solution of Bifurcation and Nonlinear
    Eigenvalue Problems", 1977, or Kuznetsov's "Elements of Applied
    Bifurcation Theory" for a modern textbook treatment) parametrizes
    a solution curve by its own arclength s, and at every point
    computes not just the solution itself but the direction the curve
    is heading in there - its derivative with respect to s. This is
    exactly analogous to a velocity vector along a parametrized path:
    a SolutionPoint's own state and parameters fields give its
    *position* on the curve; this Tangent gives the curve's
    *direction* at that same position. Auto-07p itself calls these
    quantities UDOT (the state's derivative) and RLDOT (the active
    parameters' derivative).

    A restart continuation (see bifpy.auto._process.restart)
    uses this to resume computing exactly where a previous run left
    off - which is why every labeled point from an algebraic or
    equilibrium continuation carries one (see SolutionPoint.tangent).
    It is also meaningful in its own right: for example, a tangent
    whose parameters component is close to zero is a direct sign that
    the curve is momentarily "vertical" in parameter space there - the
    defining feature of a FOLD.

    A Tangent is not usually constructed directly - it is produced by
    parsing Auto-07p's own output (see bifpy.auto._parsing).
    """

    active_parameters: tuple[int, ...]
    """Which of the model's parameters were free (being continued) in
    the run that computed this tangent, as 1-based indices - the same
    convention as the icu argument to bifpy.auto._process.run.
    parameters below has one value per entry here, in the same order.
    This is not necessarily the same set of parameters a later
    bifpy.auto._process.restart call is asked to use - see its
    icu argument."""

    parameters: tuple[float, ...]
    """The rate of change of each of active_parameters with respect to
    the curve's arclength, in the same order as active_parameters -
    Auto-07p's own RLDOT."""

    state: tuple[float, ...]
    """The rate of change of each state variable with respect to the
    curve's arclength, in the same order as SolutionPoint.state -
    Auto-07p's own UDOT."""


@dataclasses.dataclass(frozen=True)
class SolutionPoint:
    """One computed point along a solution branch.

    A SolutionPoint is not usually constructed directly - it is
    produced by parsing Auto-07p's own output (see bifpy.auto._parsing).

    Example: given a SolutionPoint point from continuing the algebraic
    equation f(u, p) = u**2 - p = 0 in the parameter p,
    point.parameters[0] is the value of p and point.state[0] is the
    corresponding value of u at that point.
    """

    branch_number: int
    """Which solution branch this point belongs to, exactly as
    Auto-07p numbered it (always a positive whole number - see the
    note on sign below). This is an identifier Auto-07p assigns, not
    a position in an array - see ContinuationResult for how branches
    are grouped.

    Note on Auto-07p's own sign convention: in Auto-07p's raw output
    files, this number is written negative for every point of a
    periodic orbit's branch, unconditionally - a bookkeeping tag
    identifying the branch as a periodic-orbit branch, unrelated to
    stability (see stability below for that). bifpy always reports
    the plain positive value here; it does not carry that tag through,
    since it is not itself meaningful data about this point."""

    point_number: int
    """This point's position within its branch, as a positive whole
    number counting from 1, exactly as Auto-07p numbered it (its own
    "PT" column - see the note on sign below). Like branch_number,
    this is one of Auto-07p's own identifiers, not 0-indexed like
    parameters and state below - keeping Auto-07p's own numbering here
    makes it possible to cross-reference Auto-07p's raw output files
    directly, for example while debugging.

    Note on Auto-07p's own sign convention: in Auto-07p's raw output
    files, this number is written negative to indicate that this point
    is stable (see stability below), for problem types where Auto-07p
    evaluates stability at all. bifpy always reports the plain
    positive value here and surfaces the stability information itself
    through the separate stability field, rather than asking every
    reader to know and check this sign convention themselves."""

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
    """The values of the parameters actually being continued at this
    point, as a 0-indexed tuple of numbers: parameters[0] is the value
    of the first parameter being continued, and so on. Has one entry
    per entry in icu (the argument to bifpy.auto._process.run
    or restart), not necessarily one entry per parameter
    the model itself has - see all_parameters below for every one of
    the model's parameter values, including ones held fixed throughout
    this run."""

    state: tuple[float, ...]
    """A summary of the model's state variables at this point, as a
    0-indexed tuple of numbers, one per state variable, in the same
    order as the u argument passed to the model's func and stpnt
    functions. For an algebraic system, this is the actual solution:
    state[0] is the exact value of the first state variable, and so
    on. For anything with a whole mesh's worth of values at every
    point on the branch rather than a single one - a periodic orbit,
    but also a general boundary value problem
    (bifpy.auto._capi.IPS_GENERAL_BVP/IPS_GENERAL_BVP_WITH_FLOQUET_MULTIPLIERS)
    or a stationary parabolic-PDE profile
    (bifpy.auto._capi.IPS_PARABOLIC_STATIONARY_STATE) - state instead holds
    the largest value each state variable reaches anywhere on that
    mesh (state[0] is the first state variable's own maximum, and so
    on; fort.7's own "MAX U(i)" columns), a summary suited to an
    overview plot, NOT the value at any single physical point (e.g.
    not state at t=0, and not the same maximum location for different
    state components in general - each component's own maximum can
    occur at a different point on the mesh). The full mesh profile
    itself is available separately: via periodic_orbit below for a
    periodic orbit, or via boundary_value_solution below for a general
    boundary value problem or one of the stationary/time-evolution
    parabolic-PDE sub-modes."""

    solution_measure: float
    """A single summary number for this point's solution. Auto-07p's
    own manual calls this a "solution measure"; by default it is the
    solution's L2-norm, i.e. the square root of the sum of the
    squares of the values in state."""

    stability: Stability = Stability.NOT_EVALUATED
    """Whether this point is dynamically stable - see the Stability
    enum for what each value means and why this is not a plain
    True/False value. Auto-07p itself only ever reports whether every
    eigenvalue/Floquet multiplier was stable, not the individual
    values; bifpy does not yet parse Auto-07p's fort.9, which does
    have the individual values, for a labeled point."""

    periodic_orbit: PeriodicOrbit | None = None
    """The full computed shape of this point's periodic orbit - its
    exact period, and its state sampled at many points around the
    whole cycle - if this point belongs to a branch of periodic
    orbits and Auto-07p kept this particular point's full shape (see
    is_labeled and PeriodicOrbit). None for every point of an
    algebraic system's branch, and for unlabeled points of a periodic
    orbit's branch, where only the summary in state is available."""

    homoclinic_orbit: HomoclinicOrbit | None = None
    """The full computed shape of this point's homoclinic (or
    heteroclinic) orbit - see HomoclinicOrbit - if this point belongs
    to a branch of a HomCont continuation (IPS_HOMCONT) and Auto-07p
    kept this particular point's full shape (see is_labeled). None for
    every other problem type, and for unlabeled points of a HomCont
    branch, where only the summary in state is available."""

    optimality_orbit: OptimalityOrbit | None = None
    """The full computed (primal, adjoint) shape of this point - see
    OptimalityOrbit - if this point belongs to a branch of an
    optimization-of-periodic-solutions continuation
    (IPS_OPTIMIZATION_OF_PERIODIC_SOLUTIONS) and Auto-07p kept this
    particular point's full shape (see is_labeled). None for every
    other problem type, and for unlabeled points of an optimization-
    of-periodic-solutions branch, where only the summary in state is
    available."""

    boundary_value_solution: BoundaryValueSolution | None = None
    """The full computed shape of this point's solution - see
    BoundaryValueSolution - if this point belongs to a branch of a
    general boundary value problem
    (IPS_GENERAL_BVP/IPS_GENERAL_BVP_WITH_FLOQUET_MULTIPLIERS) or one
    of the stationary/time-evolution parabolic-PDE sub-modes
    (IPS_PARABOLIC_STATIONARY_STATE/IPS_PARABOLIC_TIME_EVOLUTION_PERIODIC/
    IPS_PARABOLIC_TIME_EVOLUTION, which reuse the same underlying
    general-BVP machinery), and Auto-07p kept this particular point's
    full shape (see is_labeled). None for every other problem type,
    and for unlabeled points of one of these branches, where only the
    summary in state is available."""

    extended_state: tuple[float, ...] | None = None
    """This point's own state, exactly as Auto-07p's own fort.8 record
    for it stores it - not always the same thing as state above. For
    almost every problem type that reaches this field at all
    (algebraic systems, equilibria), the two coincide exactly, since
    Auto-07p's own internal continuation state genuinely is just the
    model's own declared state, and this field exists purely for
    structural uniformity (bifpy.auto._process.restart always reads
    from here - see below - regardless of problem type, rather than
    needing a special case for the one exception).

    That one exception is IPS_OPTIMIZATION, once more than two
    parameters are free (settings["ips"] ==
    bifpy.auto._capi.IPS_OPTIMIZATION, active_parameter_count > 2):
    Auto-07p's own AUTOOP (auto/src/optimization.f90), continuing the
    Karush-Kuhn-Tucker stationarity conditions for a constrained
    extremum rather than the constraint alone, extends its own
    internal state well beyond the model's own ndim ("FNC2" in
    AUTOOP's own source - FFC2 defines exactly the equations below).
    Writing ndm for the model's own declared dimension (settings
    ["ndim"]) and nfpr for active_parameter_count, extended_state's own
    2*ndm + nfpr entries are, in order:

    1. Indices 0 through ndm-1: the model's own state itself (x) -
       identical to state above.
    2. Indices ndm through 2*ndm-1: adjoint (co-state) variables (p),
       one per model state variable, satisfying AUTOOP's own
       stationarity condition lambda*grad(f) + Jg^T @ p == 0 (Jg is
       the constraint function's own Jacobian wrt state - the same
       kind of adjoint equation optimal-control theory uses to avoid
       differentiating the constraint solve itself).
    3. Index 2*ndm: a single scalar (lambda in the equation just
       above) - a Lagrange multiplier scaling the objective function's
       own gradient contribution to that same stationarity condition,
       fixed to a specific value (rather than left arbitrary, as a raw
       Lagrange multiplier normally would be) by AUTOOP's own explicit
       normalization equation lambda**2 + sum(p**2) == 1.
    4. Indices 2*ndm+1 through 2*ndm+nfpr-1: plain copies of every
       other currently-active parameter's own current value (not
       adjoint or multiplier data at all) - Auto-07p's own extended-
       system technique represents every free quantity uniformly as a
       state component, the same reason a periodic orbit's own period
       lives in a reserved parameter slot (see PERIOD_INDEX) rather
       than as a distinct kind of unknown.

    state above still reports only the model's own declared state (it
    comes from fort.7, not this field's own fort.8 record, and fort.7
    never has room for more than the declared state regardless of what
    Auto-07p's own internal system size actually is) - inspecting the
    adjoint variables, multiplier or copied parameter values above
    requires this field specifically.

    This is what bifpy.auto._process.restart writes back into a
    restart file's own state row (in place of state, whenever the two
    differ) - restarting such a point with only the shorter, model-only
    state would silently discard the adjoint/multiplier/parameter-copy
    values above, which Auto-07p's own restart-reading routine for
    this case (STPNC2) genuinely needs back to correctly resume (unlike,
    say, IPS_PARABOLIC_WAVES's own travelling-wave-ODE state doubling,
    whose own second half - a derivative, not independent information -
    Auto-07p can and does recompute fresh from the first half alone on
    every restart, needing nothing extra carried forward).

    Populated under exactly the same conditions as tangent below (and
    always alongside it, since both come from the same fort.8 record's
    own body) - None for unlabeled points, and for every problem type
    that does not produce a fort.8 record in this format at all."""

    tangent: Tangent | None = None
    """The tangent vector to the solution curve at this point, as
    Auto-07p computed it while finding this point - see Tangent for
    what this means and why it is useful (in particular, for
    restarting a continuation from this exact point - see
    bifpy.auto._process.restart). Populated for every labeled
    point (see is_labeled) of an algebraic or equilibrium continuation;
    None for unlabeled points, and for every point of a periodic
    orbit continuation - a periodic orbit's own tangent lives on
    periodic_orbit.tangent instead (see PeriodicOrbitTangent), since
    it is one vector per mesh point rather than the single flat
    vector Tangent holds."""

    all_parameters: tuple[float, ...] | None = None
    """Every one of the model's parameter values at this point (as
    many entries as the model has, in the same order as the par
    argument passed to the model's func and stpnt functions) - not
    just the ones being continued (see parameters above, which only
    has one entry per entry in icu). For example, continuing an
    algebraic system in just one of its two parameters, this holds
    both values, while parameters holds only the one being varied.

    This is what bifpy.auto._process.restart uses to recover
    the value of a parameter that was held fixed throughout the run
    that found this point, since such a value would otherwise be lost
    (parameters alone would not include it, and nothing else records
    it). Populated for every labeled point of an algebraic,
    equilibrium or periodic orbit continuation - for the first two,
    under exactly the same conditions as tangent above (and always
    alongside it, since both come from the same fort.8 record); for a
    periodic orbit, alongside periodic_orbit below instead (see
    PeriodicOrbit.tangent for the periodic-orbit equivalent of
    tangent - it lives there, not here, since a periodic orbit's
    tangent is one vector per mesh point, not a single one for the
    whole SolutionPoint).

    Can have more entries than the model itself declares (settings
    ["npar"] passed to run). Auto-07p reserves parameter
    index 11 (the same slot a periodic orbit's own period occupies -
    see PERIOD_INDEX) for any problem type where a
    Hopf bifurcation is possible or a period is otherwise meaningful
    (equilibria, periodic orbits, and some general boundary value
    problems) - this happens as a matter of policy for the whole run,
    not only once a Hopf bifurcation is actually found (Auto-07p's
    own INIT2, auto/src/support.f90, unconditionally raises NPAR to
    at least 11 for these problem types before the run even starts).
    Auto-07p then continuously tracks, at every computed point, the
    period ``2*pi/|Im(lambda)|`` of whichever eigenvalue pair sits
    closest to the imaginary axis, storing the current estimate there (see
    PVLSAE, auto/src/equilibrium.f90) - so that if and when a Hopf
    bifurcation actually is located, an accurate period estimate for
    the small-amplitude periodic orbit branching off it is already
    available, ready to seed a continuation of that periodic orbit -
    see bifpy.auto._capi.ISW_HOPF_TO_PERIODIC_ORBIT and
    bifpy.auto._process.restart for exactly this, using this
    field directly. For an algebraic system (IPS_ALGEBRAIC_SYSTEM),
    which has no associated dynamics or period, this reservation never
    happens - all_parameters there always has exactly as many entries
    as the model declares."""

    active_parameter_count: int | None = None
    """Auto-07p's own NFPR: how many parameters were free when this
    point was computed. Equals len(tangent.active_parameters) (or the
    periodic_orbit.tangent/homoclinic_orbit.tangent/
    optimality_orbit.tangent/boundary_value_solution.tangent
    equivalent) whenever a tangent is present, but captured
    independently from fort.8's own header since a labeled point can
    exist without direction data. Populated under exactly the same
    conditions as all_parameters above, since both come from the same
    fort.8 record."""

    isw: int | None = None
    """Auto-07p's own ISW for the run that computed this point (as
    opposed to bifpy.auto._process.restart's own isw
    argument, which selects the mode for a new, about-to-start run -
    this field instead reports what a *previous* run already used to
    produce this point). Populated under exactly the same conditions
    as all_parameters above."""

    mesh_point_count: int | None = None
    """Auto-07p's own NTPL: the number of mesh points this point's
    fort.8 record holds in its body. For a point with a full mesh
    profile (periodic_orbit/homoclinic_orbit/optimality_orbit/
    boundary_value_solution below), this equals
    len(<that orbit>.normalized_time); for an algebraic or equilibrium
    point (no mesh at all), Auto-07p's own writer always sets this to
    1 - a format constant of that record kind rather than a
    measurement, captured here for completeness rather than because
    it varies. Populated under exactly the same conditions as
    all_parameters above."""

    values_per_mesh_point: int | None = None
    """Auto-07p's own NAR: the width of one row of this point's fort.8
    record body, always the state dimension plus one. Equal to
    len(state)+1 (or the per-mesh-point state width, for a point with
    a full mesh profile) by construction of the file format itself;
    captured directly from the file rather than only ever derived.
    Populated under exactly the same conditions as all_parameters
    above."""

    restart_record_row_count: int | None = None
    """Auto-07p's own NROWPR: how many lines this point's fort.8
    record body spans in the file - a pure navigational value Auto-07p
    itself uses only to skip to the next record while searching a
    file for a label, not physical/model information, captured for
    completeness. Populated under exactly the same conditions as
    all_parameters above."""

    direction_data_present: bool | None = None
    """For an algebraic or equilibrium point only: Auto-07p's own flag
    (from fort.8's own header) for whether this record's body includes
    tangent/direction data - the same physical header slot the
    mesh-profile problem types (periodic orbit, HomCont, optimization
    of periodic solutions, general BVP) instead use for their own,
    unrelated mesh_interval_count. Equals whether tangent is not None,
    captured independently from the file for completeness. Always None
    for a point with a full mesh profile, where this header slot's
    real meaning already lives in that orbit's own
    mesh_interval_count field."""

    collocation_slot_reserved: int | None = None
    """For an algebraic or equilibrium point only: Auto-07p's own
    writer always writes a literal 0 into this fort.8 header slot -
    the mesh-profile problem types' own header slot for
    collocation_points_per_interval, unused and fixed at 0 for an
    algebraic or equilibrium point. Captured for completeness even
    though it never varies. Always None for a point with a full mesh
    profile."""

    all_parameters_declared_count: int | None = None
    """Auto-07p's own NPAR, equal to len(all_parameters) by
    construction of the file format; captured directly from fort.8's
    own header rather than only ever derived from all_parameters
    itself. Populated under exactly the same conditions as
    all_parameters above."""

    internal_parameter_count: int | None = None
    """Auto-07p's own NPARI: the count of trailing all_parameters
    entries that are internal/auxiliary bookkeeping Auto-07p itself
    appended, not real model parameters - this happens while
    continuing a locus of special points (for example a fold-of-folds
    or a branch point of a general BVP; see auto/src/toolboxbv.f90's
    own INITBVP/AUTOBVP). Getting this value wrong on a restart is not
    a cosmetic issue: Auto-07p's own READBV (auto/src/io.f90) uses
    this exact count to know where a restart file's regular parameters
    end and its internal ones begin, so a wrong value there corrupts
    memory rather than merely producing a wrong answer -
    bifpy.auto._process.restart always writes this field's
    real, parsed value back out rather than assuming 0. Populated
    under exactly the same conditions as all_parameters above; 0 for
    an ordinary point not part of such a locus continuation."""

    original_dimension: int | None = None
    """Auto-07p's own NDM: the model's own true state dimension,
    before any extension for locus continuation (see
    internal_parameter_count above for what that extension is). Can
    differ from len(state) for an extended-system record - Auto-07p's
    own READLB/READBV (auto/src/io.f90) both compare this against the
    actual written dimension to detect exactly that case. Populated
    under exactly the same conditions as all_parameters above."""

    ips: int | None = None
    """Auto-07p's own IPS for the run that computed this point - not
    necessarily identical to whatever settings["ips"] a later
    bifpy.auto._process.restart call happens to pass (for
    example, a Hopf branch switch already has this codebase's own
    source_ips differing from the target run's settings["ips"]
    elsewhere in _process.py). Populated under exactly the same
    conditions as all_parameters above."""

    toolbox_private_field: int | None = None
    """Auto-07p's own reserved IPRIV; expected to always read back 0
    for every point bifpy produces, since no vendored toolbox bifpy
    uses ever sets it, captured anyway for completeness. Populated
    under exactly the same conditions as all_parameters above."""

    leading_placeholder: float | None = None
    """For an algebraic or equilibrium point only: the body of this
    point's fort.8 record always starts with a literal 0.0 Auto-07p's
    own writer emits unconditionally (a point with a full mesh profile
    instead starts its body with real normalized-time data - see
    normalized_time on periodic_orbit/homoclinic_orbit/
    optimality_orbit/boundary_value_solution). Captured for
    completeness even though it never varies. Always None for a point
    with a full mesh profile."""

    eigenvalues: tuple[complex, ...] | None = None
    """The eigenvalues of the Jacobian of the model's equations at
    this point, one per state variable, as plain Python complex
    numbers - real eigenvalues come back with a zero imaginary part,
    not as a separate case to handle. This is the actual data behind
    stability above (a point is STABLE exactly when every eigenvalue
    here has a negative real part) and behind several of PointType's
    codimension-2 classifications (for example, a BOGDANOV_TAKENS
    point is exactly where a real eigenvalue here reaches zero at the
    same time as a Hopf pair does) - Auto-07p itself only reports
    those classifications, not the numbers underneath them; this field
    is what lets you see, and independently verify, the numbers
    yourself.

    Populated only when settings["iid"] (see bifpy.auto._process.run)
    is at least 1, for every point of an algebraic or equilibrium
    continuation Auto-07p reports this for (see
    bifpy.auto._capi.BifpySettings.iid) - not just labeled ones, unlike
    tangent/periodic_orbit/all_parameters above: Auto-07p computes and
    writes this at every step, since it needs the eigenvalues anyway
    to test for a bifurcation there, not only when saving a labeled
    point's full data. Populated by default for an algebraic or
    equilibrium continuation - settings["iid"] itself already defaults
    to 2, Auto-07p's own "recommended value" (see bifpy.auto._capi's
    own _SETTINGS_DEFAULTS), not to 0, "no diagnostic output"; None
    only if iid is set down to 0 explicitly, or for a periodic orbit
    (see floquet_multipliers below instead)."""

    floquet_multipliers: tuple[complex, ...] | None = None
    """The Floquet multipliers of this periodic orbit - the
    eigenvalues of its linearized return (Poincare) map, one per state
    variable - as plain Python complex numbers. This is the periodic-
    orbit equivalent of eigenvalues above: the actual data behind
    stability (a periodic orbit is STABLE exactly when every multiplier
    here has absolute value less than 1) and behind PointType's
    period-doubling (a multiplier crossing -1), fold-of-cycles (a
    multiplier crossing +1) and torus (a complex pair crossing the
    unit circle) classifications.

    Populated by default for a periodic-orbit continuation (not just
    labeled ones - see eigenvalues above for why), since settings["iid"]
    itself already defaults to 2 (see eigenvalues above for why that is
    not 0); None only if iid is set down to 0 explicitly, or for an
    algebraic or equilibrium continuation (see eigenvalues above
    instead)."""

    map_multipliers: tuple[complex, ...] | None = None
    """The multipliers of this fixed point of a discrete dynamical
    system (map) - the eigenvalues of the Jacobian of the model's map,
    one per state variable, as plain Python complex numbers. This is
    the map equivalent of eigenvalues above, sharing floquet_multipliers'
    stability convention rather than eigenvalues' own: a fixed point is
    STABLE exactly when every multiplier here has absolute value less
    than 1 (not negative real part - a map advances the system by one
    discrete step rather than flowing it continuously, so its
    linearization is tested against the unit circle, the same
    convention floquet_multipliers above uses for a periodic orbit's
    linearized return map - not coincidentally, since both are
    eigenvalues of some discrete iteration's Jacobian). Also behind
    PointType's period-doubling (a multiplier crossing -1), branch
    point/fold (a multiplier crossing +1) and Neimark-Sacker/torus (a
    complex pair crossing the unit circle) classifications for maps.

    Populated by default for a map continuation (IPS_MAP) (not just
    labeled ones - see eigenvalues above for why), since settings["iid"]
    itself already defaults to 2 (see eigenvalues above for why that is
    not 0); None only if iid is set down to 0 explicitly, or for any
    other problem type (see eigenvalues and floquet_multipliers above
    instead)."""

    @property
    def is_labeled(self) -> bool:
        """True if Auto-07p saved this point as a labeled point (see
        label), false otherwise.
        """
        return self.label != 0


_RESERVED_COLUMN_NAMES = frozenset(
    {"solution_measure", "point_number", "label", "branch_number"}
)
"""Column names SolutionBranch.__getitem__ resolves directly against a
SolutionPoint attribute of the same name, rather than against
parameters/state - see that method's own docstring. Checked only after
parameters/state names, so a model whose own parnames/unames happens
to reuse one of these words is never shadowed."""


@dataclasses.dataclass(frozen=True)
class SolutionBranch:
    """All the points Auto-07p computed along one continuous solution
    family during a run.

    A SolutionBranch is not usually constructed directly - it is
    produced by parsing Auto-07p's own output (see bifpy.auto._parsing).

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

    def __getitem__(self, key):
        """Name-based access across the whole branch, mirroring real
        Auto-07p's own Pointset.__getitem__ (python/auto/Points.py) -
        the manual's own motivating example is exactly this,
        pylab.plot(br['rho'], br['x']), plotting one named column
        against another without extracting it by hand first (see
        SolutionPoint.parameters/.state, both a results.NamedValues,
        for the single-point equivalent this builds on).

        int -> one point (self.points[key], unchanged).

        str -> a plain tuple, one value per point, of that name's own
        value at each point (checking each point's own parameters
        first, then state - the two fields always populated for every
        point, labeled or not; see NamedValues.names). If the name is
        not one of those, it is checked against solution_measure,
        point_number, label, and branch_number - each point's own
        same-named attribute - so, for example, br['solution_measure']
        gives the same values as [point.solution_measure for point in
        br.points] (see _RESERVED_COLUMN_NAMES). Raises KeyError if
        the name matches none of these.

        A slice, None, or a list/tuple of int point-indices -> a new
        SolutionBranch holding just the selected points, in the order
        given (matching NamedValues's own list semantics - see that
        class's own docstring); None selects every point.

        A list/tuple of str names -> a dict mapping each name to its
        own column (as the plain str case above would return),
        matching real Pointset's own multi-column selection.

        A 2-tuple (point_selector, name_selector) -> point_selector is
        applied first (any of the forms above); if it selects a single
        point, name_selector (a str, or a list of str all drawn from
        the SAME one of that point's own parameters/state - not mixed)
        is then applied to that point directly; if it selects multiple
        points (a new SolutionBranch), name_selector is applied to
        that the same way this docstring's own str/list-of-str cases
        describe.
        """
        if isinstance(key, str):
            return self._column(key)
        if isinstance(key, int) and not isinstance(key, bool):
            return self.points[key]
        if isinstance(key, tuple) and len(key) == 2:
            point_key, name_key = key
            selected = self[point_key]
            if isinstance(selected, SolutionBranch):
                return selected[name_key]
            return self._point_names(selected, name_key)
        if key is None or isinstance(key, slice):
            indices = range(*key.indices(len(self.points))) if isinstance(key, slice) else range(len(self.points))
            return dataclasses.replace(self, points=tuple(self.points[i] for i in indices))
        entries = list(key)
        if entries and all(isinstance(entry, str) for entry in entries):
            return {name: self._column(name) for name in entries}
        return dataclasses.replace(self, points=tuple(self.points[i] for i in entries))

    def __contains__(self, name):
        """True if name is one of this branch's own parameter or state
        names (real or auto-generated placeholder - see
        NamedValues.names), or one of _RESERVED_COLUMN_NAMES, checking
        the first point only (every point on one branch shares the
        same names, since parnames/unames are fixed for the whole
        run). False for an empty branch."""
        return bool(self.points) and (
            name in self.points[0].parameters.names
            or name in self.points[0].state.names
            or name in _RESERVED_COLUMN_NAMES
        )

    def _column_source(self, name):
        if not self.points:
            raise KeyError(f"{name!r} - this branch has no points to look it up in.")
        if name in self.points[0].parameters.names:
            return "parameters"
        if name in self.points[0].state.names:
            return "state"
        if name in _RESERVED_COLUMN_NAMES:
            return name
        raise KeyError(
            f"{name!r} is not one of this branch's own parameter or state names, "
            f"and not one of {sorted(_RESERVED_COLUMN_NAMES)} "
            f"(see SolutionPoint.parameters.names/.state.names)."
        )

    def _column(self, name):
        source = self._column_source(name)
        if source in _RESERVED_COLUMN_NAMES:
            return tuple(getattr(point, source) for point in self.points)
        return tuple(getattr(point, source)[name] for point in self.points)

    def _point_names(self, point, name_key):
        if isinstance(name_key, str):
            source = self._column_source(name_key)
            if source in _RESERVED_COLUMN_NAMES:
                return getattr(point, source)
            return getattr(point, source)[name_key]
        names = list(name_key)
        source = self._column_source(names[0]) if names else "parameters"
        return getattr(point, source)[names]


@dataclasses.dataclass(frozen=True)
class ContinuationResult:
    """Everything bifpy parsed from one Auto-07p continuation run.

    A ContinuationResult is not usually constructed directly - it is
    returned by functions that run a continuation (see
    bifpy.auto._process.run).
    """

    branches: tuple[SolutionBranch, ...]
    """The branches computed during this run. Usually holds exactly
    one branch, but can hold more: when Auto-07p finds a genuine
    BRANCH_POINT, it can switch onto the newly-found branch and keep
    going on its own, within the same run - this is Auto-07p's own
    behaviour, not something bifpy has to ask for or implement."""

    output_directory: str | None = None
    """The path to the temporary directory holding this run's raw
    Auto-07p output files (fort.7, fort.8, fort.9, stdout.txt, and, for
    a restart, fort.3), if it was kept - see
    bifpy.auto._process.run/restart's own
    keep_output parameter. None (the default) unless the caller passed
    keep_output=True, in which case bifpy leaves the directory in
    place instead of deleting it once this result has been parsed, so
    it can be inspected directly - the same directory an AutoError's
    own message already points to when a run fails, now also
    available on success. Not bifpy's responsibility to clean up once
    kept; the caller owns it from that point on."""
