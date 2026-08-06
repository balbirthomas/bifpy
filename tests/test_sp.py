"""End-to-end test of Auto-07p's own SP AUTO-constant (see the
manual's "Description of AUTO-Constants", "Computation Constants"
chapter, "SP" section) - bifpy's own sp argument to run/restart.

SP is a list of strings, each one of Auto-07p's own twenty fixed 2-3
letter special-point type codes (the same ATYPES(-9:14) array STOP
uses - see bifpy.auto._capi.STOP_TYPE_INDICES), each OPTIONALLY
followed by a whole number - unlike STOP, whose own trailing number is
always required. A bare code (e.g. "LP") turns detection of that type
on, regardless of what ilp/isp would otherwise select; a trailing 0
(e.g. "LP0") turns it off; a trailing positive n (e.g. "HB3") turns it
on and additionally stops the run at the nth occurrence, the same
stopping behavior STOP itself provides. Real Auto-07p's own manual
("SP" section) and auto/src/support.f90's own INITSTOPCNTS comment
("look both at SP and STOP: SP is for backwards compatibility but STOP
is preferred") agree SP predates STOP and is kept for compatibility -
STOP alone cannot turn detection on or off the way SP can, which is
the one capability this module exists to test.

Cross-checked directly against the real, separately-installed
Auto-07p using a from-scratch cusp model (mu + lambda*x - x**3 = 0,
the same closed-form equilibrium fold curve tests/test_stop.py already
uses): with the real auto binary's own ILP=1, SP=['LP0'] suppresses
the fold label entirely (the run reaches its NMX limit instead of
stopping early); with ILP=0, SP=['LP'] restores fold detection that
would otherwise be off. Both are reproduced as
test_sp_turns_off_a_type_the_default_would_otherwise_detect and
test_sp_turns_on_a_type_the_default_would_otherwise_miss below, with
identical BR/PT/LAB/PAR(1) values to what the real binary printed.
"""

import math

import pytest

from bifpy import auto


def _cusp_func(state, parameters):
    x = state[0]
    mu, lam = parameters[0], parameters[1]
    return [mu + lam * x - x ** 3]


def _cusp_stpnt(state, parameters, normalized_time):
    state[0] = 0.0
    parameters[0] = 0.0
    parameters[1] = 1.0


def _cusp_settings(ilp=1):
    return dict(
        ips=auto.IPS_EQUILIBRIUM,
        ndim=1, npar=2, nmx=30,
        ntst=5, ncol=4, iad=3,
        ilp=ilp, isp=2, mxbf=10, iads=1, itmx=8, itnw=5, nwtn=3, jac=0,
        ds=0.01, dsmin=0.005, dsmax=0.1,
        rl0=-100.0, rl1=100.0, a0=-1e300, a1=1e300,
        epsl=1e-6, epsu=1e-6, epss=1e-4,
    )


def _sqrt_func(state, parameters):
    return [state[0] ** 2 - parameters[0]]


def _sqrt_stpnt(state, parameters, normalized_time):
    state[0] = 1.0
    parameters[0] = 1.0


def _sqrt_settings(nmx=100):
    return dict(
        ips=auto.IPS_ALGEBRAIC_SYSTEM,
        ndim=1, npar=1, nmx=nmx,
        ntst=20, ncol=4, iad=3,
        ilp=0, isp=0, mxbf=10, iads=1, itmx=8, itnw=7, nwtn=3, jac=0,
        ds=0.2, dsmin=0.001, dsmax=0.5,
        rl0=-1e300, rl1=1e300, a0=-1e300, a1=1e300,
        epsl=1e-7, epsu=1e-7, epss=1e-5,
        iid=0, iplt=0,
    )


def test_sp_rejects_an_entry_longer_than_thirteen_characters():
    with pytest.raises(ValueError, match="longer than 13 characters"):
        auto.run(_sqrt_func, _sqrt_stpnt, _sqrt_settings(), icu=[1], sp=["UZ123456789012"])


def test_sp_rejects_a_malformed_entry():
    with pytest.raises(ValueError, match="does not match Auto-07p's own SP format"):
        auto.run(_sqrt_func, _sqrt_stpnt, _sqrt_settings(), icu=[1], sp=["HELLO3"])


def test_sp_rejects_an_unrecognized_type_code():
    with pytest.raises(ValueError, match="unrecognized type code 'XY'"):
        auto.run(_sqrt_func, _sqrt_stpnt, _sqrt_settings(), icu=[1], sp=["XY3"])


def test_sp_rejects_a_negative_count():
    with pytest.raises(ValueError, match="must use a non-negative count"):
        auto.run(_sqrt_func, _sqrt_stpnt, _sqrt_settings(), icu=[1], sp=["UZ-1"])


def test_sp_accepts_a_zero_count_unlike_stop():
    # STOP rejects a trailing 0 (see test_stop.py's own
    # test_stop_rejects_a_non_positive_count) - SP does not, since 0
    # here means "turn detection off", a real, meaningful value.
    auto.run(_cusp_func, _cusp_stpnt, _cusp_settings(), icu=[1], sp=["LP0"])


def test_sp_is_case_sensitive_exactly_like_atypes():
    with pytest.raises(ValueError, match="unrecognized type code 'lp'"):
        auto.run(_sqrt_func, _sqrt_stpnt, _sqrt_settings(), icu=[1], sp=["lp0"])


def test_sp_turns_off_a_type_the_default_would_otherwise_detect():
    """With ilp=1 (the default), a fold is detected and labeled at
    point 14, matching test_stop.py's own cusp fold - see this
    module's own docstring for the real-Auto-07p cross-check this
    reproduces."""
    without_sp = auto.run(_cusp_func, _cusp_stpnt, _cusp_settings(ilp=1), icu=[1])
    labeled_types = [p.point_type for p in without_sp.branches[0].points if p.is_labeled]
    assert auto.PointType.FOLD in labeled_types

    with_sp = auto.run(_cusp_func, _cusp_stpnt, _cusp_settings(ilp=1), icu=[1], sp=["LP0"])
    branch = with_sp.branches[0]
    labeled = [p for p in branch.points if p.is_labeled]

    assert len(branch.points) == 30  # runs to NMX, never stopped early by the fold
    assert [p.point_type for p in labeled] == [auto.PointType.END_POINT, auto.PointType.END_POINT]
    assert [p.label for p in labeled] == [1, 2]
    assert math.isclose(branch.points[-1].all_parameters[0], -0.61321290785, rel_tol=1e-6)


def test_sp_turns_on_a_type_the_default_would_otherwise_miss():
    """With ilp=0, a fold is never detected at all by default - see
    this module's own docstring for the real-Auto-07p cross-check this
    reproduces."""
    without_sp = auto.run(_cusp_func, _cusp_stpnt, _cusp_settings(ilp=0), icu=[1])
    labeled_types = [p.point_type for p in without_sp.branches[0].points if p.is_labeled]
    assert auto.PointType.FOLD not in labeled_types

    with_sp = auto.run(_cusp_func, _cusp_stpnt, _cusp_settings(ilp=0), icu=[1], sp=["LP"])
    branch = with_sp.branches[0]
    labeled = [p for p in branch.points if p.is_labeled]

    assert [p.point_type for p in labeled] == [
        auto.PointType.END_POINT, auto.PointType.FOLD, auto.PointType.END_POINT,
    ]
    fold = next(p for p in labeled if p.point_type == auto.PointType.FOLD)
    assert fold.point_number == 14
    assert math.isclose(fold.all_parameters[0], 0.384900179, rel_tol=1e-6)


def test_sp_stops_at_the_nth_occurrence_like_stop():
    """A trailing positive count behaves exactly like the matching
    STOP entry would (see test_stop.py's own
    test_stop_counts_occurrences_before_stopping) - SP's own detection-
    toggle behavior above is additive, not a replacement for this."""
    result = auto.run(
        _sqrt_func, _sqrt_stpnt, _sqrt_settings(), icu=[1],
        uzr={1: [2.0, 5.0, 8.0]}, sp=["UZ2"],
    )
    branch = result.branches[0]
    labeled = [
        p for p in branch.points
        if p.is_labeled and p.point_type == auto.PointType.USER_SPECIFIED_VALUE
    ]
    assert len(labeled) == 2
    final_point = branch.points[-1]
    assert final_point.point_type == auto.PointType.USER_SPECIFIED_VALUE
    assert math.isclose(final_point.parameters[0], 5.0, rel_tol=1e-6)


def test_restart_also_supports_sp():
    result = auto.run(_sqrt_func, _sqrt_stpnt, _sqrt_settings(nmx=5), icu=[1])
    restart_point = result.branches[0].points[-1]

    restarted = auto.restart(
        _sqrt_func, _sqrt_settings(nmx=50), icu=[1], restart_point=restart_point, isw=1,
        uzr={1: [10.0, 20.0]}, sp=["UZ1"],
    )
    branch = restarted.branches[0]
    final_point = branch.points[-1]
    assert final_point.point_type == auto.PointType.USER_SPECIFIED_VALUE
    assert math.isclose(final_point.parameters[0], 10.0, rel_tol=1e-6)
