"""End-to-end test of Auto-07p's own STOP AUTO-constant (see the
manual's "Description of AUTO-Constants", "Diagram Limits" chapter,
"STOP" section - NOT "Free Parameters", where an earlier bifpy
example's own docstring mistakenly cited it) - bifpy's own stop
argument to run/restart.

STOP is a list of strings, each one of Auto-07p's own twenty
fixed 2-3 letter special-point type codes (its own private
ATYPES(-9:14) array, auto/src/support.f90) immediately followed by a
positive whole number, e.g. "HB3" - the run stops the instant the Nth
point of that type is found. Real Auto-07p's own STOP parser
(INITSTOPCNTS, auto/src/support.f90) silently ignores any entry whose
prefix does not match one of the twenty codes - no crash, no warning,
just no effect - so bifpy validates eagerly instead
(_process.py's own _check_stop_entries, called before ever spawning
the subprocess, matching _check_jac_callbacks's own "fail fast"
precedent) rather than reproducing that silent-no-op behaviour.

BP and LP are Auto-07p's only two codes that each occupy two different
ATYPES indices at once (an algebraic-family point and a BVP-family
point happen to print the same two-letter code) - real Auto-07p's own
INITSTOPCNTS loops over every ATYPES index and sets every match, not
just the first, so a single "LP3"/"BP3" entry widens both of Auto-07p's
own internal counters simultaneously. bifpy.auto._capi.STOP_TYPE_INDICES
records both indices for these two codes, and _worker._flatten_stop
expands such an entry into two flattened (index, value) pairs to
match - exercised below by test_stop_stops_the_run_at_the_first_occurrence_of_a_type,
whose LP model is an algebraic-family run (so only one of the two
widened counters is ever actually reachable there, but both are set,
exactly mirroring Auto-07p's own unconditional double-set).

Cross-checked directly against the real, separately-installed
Auto-07p: running the auto-07p package's own hen demo (whose c.hen
sets STOP=['TR1']) through the real auto binary produces the same
PT/TY/LAB/beta values, at the same stopping point, as running the
equivalent bifpy.auto.run call with stop=['TR1'] on the same model -
see examples/auto/henon_map_bifurcation_continuation.py for the
Hénon map model this was checked against (not reproduced as its own
test here, since it needs no bifpy-specific numerics beyond what the
simpler models below already cover, and a live real-Auto-07p
comparison cannot run inside the test suite itself).
"""

import math

import pytest

from bifpy import auto


def _sqrt_func(state, parameters):
    return [state[0] ** 2 - parameters[0]]


def _sqrt_stpnt(state, parameters, normalized_time):
    state[0] = 1.0
    parameters[0] = 1.0


def _sqrt_settings(nmx=100):
    return dict(
        ips=auto.IPS_ALGEBRAIC_SYSTEM,
        ndim=1, nicu=1, npar=1, nmx=nmx,
        ntst=20, ncol=4, iad=3,
        ilp=0, isp=0, mxbf=10, iads=1, itmx=8, itnw=7, nwtn=3, jac=0,
        ds=0.2, dsmin=0.001, dsmax=0.5,
        rl0=-1e300, rl1=1e300, a0=-1e300, a1=1e300,
        epsl=1e-7, epsu=1e-7, epss=1e-5,
        iid=0, iplt=0,
    )


def _cusp_func(state, parameters):
    x = state[0]
    mu, lam = parameters[0], parameters[1]
    return [mu + lam * x - x ** 3]


def _cusp_stpnt(state, parameters, normalized_time):
    state[0] = 0.0
    parameters[0] = 0.0
    parameters[1] = 1.0


def _cusp_settings():
    return dict(
        ips=auto.IPS_EQUILIBRIUM,
        ndim=1, nicu=1, npar=2, nmx=100,
        ntst=5, ncol=4, iad=3,
        ilp=1, isp=2, mxbf=10, iads=1, itmx=8, itnw=5, nwtn=3, jac=0,
        ds=0.01, dsmin=0.005, dsmax=0.1,
        rl0=-100.0, rl1=100.0, a0=-1e300, a1=1e300,
        epsl=1e-6, epsu=1e-6, epss=1e-4,
    )


def _hopf_func(state, parameters):
    x, y = state[0], state[1]
    p = parameters[0]
    return [
        p * x - y - x * (x ** 2 + y ** 2),
        x + p * y - y * (x ** 2 + y ** 2),
    ]


def _hopf_stpnt(state, parameters, normalized_time):
    state[0] = 0.0
    state[1] = 0.0
    parameters[0] = -1.0


def _hopf_settings():
    return dict(
        ips=auto.IPS_EQUILIBRIUM,
        ndim=2, nicu=1, npar=1, nmx=50,
        ntst=20, ncol=4, iad=3,
        ilp=1, isp=2, mxbf=10, iads=1, itmx=9, itnw=5, nwtn=3, jac=0,
        ds=0.1, dsmin=0.001, dsmax=0.3,
        rl0=-1.0, rl1=1.0, a0=-1e300, a1=1e300,
        epsl=1e-7, epsu=1e-7, epss=1e-5,
    )


def test_stop_rejects_an_entry_longer_than_thirteen_characters():
    with pytest.raises(ValueError, match="longer than 13 characters"):
        auto.run(_sqrt_func, _sqrt_stpnt, _sqrt_settings(), icu=[1], stop=["UZ123456789012"])


def test_stop_rejects_a_malformed_entry():
    with pytest.raises(ValueError, match="does not match Auto-07p's own STOP format"):
        auto.run(_sqrt_func, _sqrt_stpnt, _sqrt_settings(), icu=[1], stop=["HELLO3"])


def test_stop_rejects_an_unrecognized_type_code():
    with pytest.raises(ValueError, match="unrecognized type code 'XY'"):
        auto.run(_sqrt_func, _sqrt_stpnt, _sqrt_settings(), icu=[1], stop=["XY3"])


def test_stop_rejects_a_non_positive_count():
    with pytest.raises(ValueError, match="must use a positive count"):
        auto.run(_sqrt_func, _sqrt_stpnt, _sqrt_settings(), icu=[1], stop=["UZ0"])


def test_stop_is_case_sensitive_exactly_like_atypes():
    with pytest.raises(ValueError, match="unrecognized type code 'hb'"):
        auto.run(_sqrt_func, _sqrt_stpnt, _sqrt_settings(), icu=[1], stop=["hb3"])


def test_stop_stops_the_run_at_the_first_occurrence_of_a_type():
    without_stop = auto.run(_cusp_func, _cusp_stpnt, _cusp_settings(), icu=[1])
    fold = next(
        p for p in without_stop.branches[0].points if p.point_type == auto.PointType.FOLD
    )

    stopped = auto.run(_cusp_func, _cusp_stpnt, _cusp_settings(), icu=[1], stop=["LP1"])
    branch = stopped.branches[0]

    # the run must end exactly at the fold, not merely label it and
    # continue - the whole point of STOP vs. e.g. ISP's own detection.
    final_point = branch.points[-1]
    assert final_point.point_type == auto.PointType.FOLD
    assert math.isclose(final_point.all_parameters[0], fold.all_parameters[0], abs_tol=1e-9)
    assert math.isclose(final_point.all_parameters[1], fold.all_parameters[1], abs_tol=1e-9)
    assert len(branch.points) < len(without_stop.branches[0].points)


def test_stop_stops_at_a_hopf_bifurcation():
    result = auto.run(_hopf_func, _hopf_stpnt, _hopf_settings(), icu=[1], stop=["HB1"])
    branch = result.branches[0]

    final_point = branch.points[-1]
    assert final_point.point_type == auto.PointType.HOPF_BIFURCATION
    assert math.isclose(final_point.parameters[0], 0.0, abs_tol=1e-5)


def test_stop_counts_occurrences_before_stopping():
    """uzr's own positive-index convention labels every crossing
    without stopping (see tests/test_uzr.py) - stop=['UZ2'] here stops
    the run at the *second* such label, confirming STOP counts
    occurrences across a run rather than stopping at the first one
    unconditionally.
    """
    result = auto.run(
        _sqrt_func, _sqrt_stpnt, _sqrt_settings(), icu=[1],
        uzr={1: [2.0, 5.0, 8.0]}, stop=["UZ2"],
    )
    branch = result.branches[0]

    labeled = [
        p for p in branch.points
        if p.is_labeled and p.point_type == auto.PointType.USER_SPECIFIED_VALUE
    ]
    assert len(labeled) == 2
    p_values = sorted(p.parameters[0] for p in labeled)
    assert math.isclose(p_values[0], 2.0, rel_tol=1e-6)
    assert math.isclose(p_values[1], 5.0, rel_tol=1e-6)

    final_point = branch.points[-1]
    assert final_point.point_type == auto.PointType.USER_SPECIFIED_VALUE
    assert math.isclose(final_point.parameters[0], 5.0, rel_tol=1e-6)


def test_restart_also_supports_stop():
    result = auto.run(_sqrt_func, _sqrt_stpnt, _sqrt_settings(nmx=5), icu=[1])
    restart_point = result.branches[0].points[-1]

    restarted = auto.restart(
        _sqrt_func, _sqrt_settings(nmx=50), icu=[1], restart_point=restart_point, isw=1,
        uzr={1: [10.0, 20.0]}, stop=["UZ1"],
    )
    branch = restarted.branches[0]

    final_point = branch.points[-1]
    assert final_point.point_type == auto.PointType.USER_SPECIFIED_VALUE
    assert math.isclose(final_point.parameters[0], 10.0, rel_tol=1e-6)
