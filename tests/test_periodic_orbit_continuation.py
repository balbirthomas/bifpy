"""End-to-end test of the periodic orbit continuation path: cold
starting a periodic orbit from a user-supplied guess (rather than
Auto-07p's other way of starting one, automatically switching onto it
from a previously-computed Hopf bifurcation point, which bifpy does
not support yet - see auto/capi/bifpy_capi.f90), the mesh-based
"normalized_time" convention in the model's stpnt callback, and the
bifpy.auto._parsing.parse_fort8/attach_periodic_orbits path that recovers a
labeled point's full orbit shape.

The model is a standard textbook example of a stable limit cycle,
written in a rotating frame:

    x' = x - omega*y - x*(x^2 + y^2)
    y' = omega*x + y - y*(x^2 + y^2)

Regardless of the parameter omega (the angular frequency), this has an
exactly circular periodic orbit x^2 + y^2 = 1, with period 2*pi/omega
- both known in closed form, which is what makes this a good check of
bifpy's numerics rather than just a check that nothing crashes.

test_pvls_extras_getp_rejects_an_unrecognized_code is a documented
exception to "tests only use the public API" (AGENTS.md's own Testing
Conventions): it imports bifpy.auto._worker.PvlsExtras directly to
test its own getp validation, since a ValueError raised inside a live
ctypes callback is swallowed by ctypes itself (printed, not
propagated) - there is no way to observe this validation failing
through the public auto.run() API at all, the same kind of genuine
exception tests/test_multiprocessing_context.py's own docstring
already explains for a different, similarly unobservable-through-the-
public-API reason.
"""

import math

import pytest

from bifpy import auto

_STARTING_ANGULAR_FREQUENCY = 1.0
_NTST = 20


def _func(state, parameters):
    x, y = state[0], state[1]
    omega = parameters[0]
    return [
        x - omega * y - x * (x**2 + y**2),
        omega * x + y - y * (x**2 + y**2),
    ]


def _stpnt(state, parameters, normalized_time):
    # A circle of radius 1, traversed once as normalized_time sweeps
    # from 0 to 1 - the exact shape of this system's periodic orbit,
    # regardless of omega, used here as bifpy's starting guess.
    parameters[0] = _STARTING_ANGULAR_FREQUENCY
    parameters[auto.PERIOD_INDEX - 1] = (
        2 * math.pi / _STARTING_ANGULAR_FREQUENCY
    )
    state[0] = math.cos(2 * math.pi * normalized_time)
    state[1] = math.sin(2 * math.pi * normalized_time)


def _default_settings():
    """A reasonable set of Auto-07p settings for this test, following
    Auto-07p's own front end's defaults wherever this test does not
    need to override one - see auto/capi/bifpy_capi.f90 for what
    each field means.
    """
    return dict(
        ips=auto.IPS_PERIODIC_ORBIT,
        ndim=2, npar=1, nmx=30,
        ntst=_NTST, ncol=4, iad=3,
        ilp=1, isp=2, mxbf=10, iads=1, itmx=9, itnw=5, nwtn=3, jac=0,
        ds=0.1, dsmin=0.001, dsmax=0.5,
        rl0=0.1, rl1=5.0, a0=-1e300, a1=1e300,
        epsl=1e-7, epsu=1e-7, epss=1e-5,
    )


def test_periodic_orbit_continuation_follows_exact_circle():
    icu = [1, auto.PERIOD_INDEX]
    result = auto.run(_func, _stpnt, _default_settings(), icu=icu)

    assert len(result.branches) == 1
    branch = result.branches[0]
    assert len(branch.points) > 2

    for point in branch.points:
        omega = point.parameters[0]
        # state holds each state variable's maximum around the cycle
        # (see bifpy.auto.SolutionPoint.state) - both should be 1,
        # the exact radius of the circular orbit, for every omega.
        assert math.isclose(point.state[0], 1.0, abs_tol=1e-6)
        assert math.isclose(point.state[1], 1.0, abs_tol=1e-6)
        assert omega > 0

        # The period is being continued too (icu's second entry), so
        # it must be readable from every point via parameters, not
        # just from labeled points' full orbit data below - this is
        # the second, trailing continuation parameter, printed by
        # Auto-07p at the end of the fort.7 line rather than
        # alongside the first one, which a previous version of
        # bifpy.auto._parsing silently dropped entirely for exactly this
        # reason (an all-"nan" period column was observed in
        # examples/02_periodic_orbit_continuation.py's output, which
        # is what led to this being fixed).
        assert len(point.parameters) == len(icu)
        period_from_parameters = point.parameters[1]
        assert math.isclose(period_from_parameters, 2 * math.pi / omega, rel_tol=1e-6)

        # This orbit (x^2 + y^2 = 1 in a rotating frame with positive
        # radial growth outside and decay inside the unit circle) is
        # stable for every omega - see bifpy.auto.SolutionPoint's
        # note on Auto-07p's own sign convention for point_number for
        # why this needs its own check.
        assert point.stability == auto.Stability.STABLE

        # Auto-07p also writes branch_number negative, unconditionally,
        # for every point of a periodic orbit's branch - a bookkeeping
        # tag unrelated to stability (see the "Note on Auto-07p's own
        # sign convention" paragraph on SolutionPoint.branch_number).
        # bifpy must not expose that as this branch's actual number.
        assert point.point_number > 0
    assert branch.branch_number > 0

    labeled_points = branch.labeled_points
    assert len(labeled_points) >= 2
    for point in labeled_points:
        assert point.is_labeled
        assert point.periodic_orbit is not None

        omega = point.parameters[0]
        orbit = point.periodic_orbit
        assert math.isclose(orbit.period, 2 * math.pi / omega, rel_tol=1e-6)
        assert len(orbit.normalized_time) == len(orbit.state)
        assert len(orbit.normalized_time) > 10

        for state in orbit.state:
            x, y = state[0], state[1]
            assert math.isclose(x**2 + y**2, 1.0, abs_tol=1e-6)

    unlabeled_points = [p for p in branch.points if not p.is_labeled]
    for point in unlabeled_points:
        assert point.periodic_orbit is None


def _circle_invariant_pvls(state, parameters, extras):
    """Confirms pvls receives the *whole* mesh for a periodic orbit,
    not a single (truncated) point - see bifpy.auto._worker's own
    docstring for why this differs by problem type. state here must
    be a sequence of (x, y) pairs, one per mesh point, since x^2+y^2=1
    exactly at every single point of this model's own circular orbit,
    regardless of the orbit's own phase (see this module's own
    docstring) - the largest deviation from that invariant, across the
    whole mesh, is recorded into a spare parameter slot (PAR(2),
    unused by func/stpnt) for the test itself to check after the run,
    since pvls runs inside bifpy's own dedicated subprocess and has no
    other way to report back to the caller.

    Also confirms extras.getp - Auto-07p's own real GETP function -
    agrees with a direct computation from the same state, and that its
    own mesh-interval widths ('DTM') sum to exactly 1.0 (Auto-07p's
    mesh always spans normalized time [0, 1], however unevenly IAD's
    own adaptive remeshing has redistributed the individual widths) -
    both real, closed-form invariants, recorded into further spare
    parameter slots (PAR(3)/PAR(4)) the same way.
    """
    xs = [point[0] for point in state]
    ys = [point[1] for point in state]
    deviations = [abs(x ** 2 + y ** 2 - 1.0) for x, y in zip(xs, ys)]
    parameters[1] = max(deviations)

    # extras.getp('MAX', ic) and a direct Python max over the same
    # state both read the identical underlying mesh - one via
    # Fortran's own real GETP, one directly - so any disagreement
    # would mean the ctypes wiring itself is wrong, not a numerical-
    # approximation difference.
    parameters[2] = abs(extras.getp("MAX", 1) - max(xs))

    interval_widths = [extras.getp("DTM", ic) for ic in range(1, _NTST + 1)]
    parameters[3] = abs(sum(interval_widths) - 1.0)


def test_pvls_receives_the_whole_mesh_for_a_periodic_orbit():
    icu = [1, auto.PERIOD_INDEX]
    result = auto.run(
        _func, _stpnt, _default_settings(), icu=icu, pvls=_circle_invariant_pvls,
    )

    branch = result.branches[0]
    assert len(branch.points) > 2
    labeled_points = branch.labeled_points
    assert len(labeled_points) >= 2
    for point in labeled_points:
        # all_parameters (unlike parameters, which only ever holds the
        # actively-continued entries) is where a spare, non-continued
        # slot like this one's PAR(2)/PAR(3)/PAR(4) shows up - only
        # ever populated for a labeled point (bifpy.results.SolutionPoint's
        # own fort.8-derived fields). If pvls had instead received a
        # single, truncated point (the exact bug this fixes), this
        # invariant would only ever be checked at one arbitrary mesh
        # point rather than the whole orbit, or state's own memory
        # would be misread past the first two values entirely - either
        # way this would not stay close to zero for every labeled
        # point along the whole branch.
        assert point.all_parameters[1] < 1e-6
        # extras.getp's own agreement with a direct computation, and
        # the mesh-interval widths summing to 1.0.
        assert point.all_parameters[2] < 1e-9
        assert point.all_parameters[3] < 1e-9


def test_pvls_extras_getp_rejects_an_unrecognized_code():
    """Exercises bifpy.auto._worker.PvlsExtras.getp's own validation
    directly, without spawning a subprocess - a documented exception to
    "tests only use the public API" (AGENTS.md's own Testing
    Conventions), justified the same way tests/test_import.py and
    tests/test_multiprocessing_context.py already are: an exception
    raised inside a live ctypes callback is swallowed by ctypes itself
    (printed, not propagated), so there is no way to observe this
    validation failing loudly through auto.run() at all - the only way
    to test it is to call it directly. Constructing PvlsExtras with
    lib=None, state_address=None is safe here specifically because the
    validation this test targets always runs before either is ever
    touched.
    """
    from bifpy.auto._worker import PvlsExtras

    extras = PvlsExtras(lib=None, state_address=None)
    with pytest.raises(ValueError, match="not one of Auto-07p's own recognized GETP codes"):
        extras.getp("XYZ", 1)
    with pytest.raises(ValueError, match="not one of Auto-07p's own recognized GETP codes"):
        extras.getp("AB", 1)


def test_invalid_ips_is_rejected_before_starting_a_subprocess():
    settings = _default_settings()
    settings["ips"] = 999

    with pytest.raises(ValueError, match="999"):
        auto.run(
            _func, _stpnt, settings,
            icu=[1, auto.PERIOD_INDEX],
        )
