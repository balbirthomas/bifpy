"""End-to-end test of Auto-07p's own UZR AUTO-constant (see the
manual's "Description of AUTO-Constants", section "UZR") - bifpy's
own uzr argument to run_continuation/restart_continuation.

Confirmed empirically (not assumed), correcting an initial wrong
assumption written into this feature's own docstrings: a UZR-labeled
point always gets point_type == bifpy.results.PointType.USER_SPECIFIED_VALUE,
whether or not it also stopped the run (a negative parameter index,
the manual's own "preceded by a minus sign" convention) - Auto-07p
reports both cases identically; only whether the run continues past
the point differs.

This needed a real Fortran change (bifpy_run/bifpy_restart gained
three new arguments to carry the flattened uzr dict through to
Auto-07p's own AUTO_CONSTANTS::IVUZR - auto/capi/bifpy_capi.f90's own
populate_ac_uzr has the full reasoning), and along the way surfaced a
real, general workflow gap worth remembering: rebuilding
auto/lib/libbifpy.so alone does not update the copy Python actually
loads (src/bifpy/_lib/libbifpy.so) - the two must be kept in sync by
hand (or via the real build step, setup.py's own BuildFortranLibrary)
after every Fortran change, not just this one.

The model is the same sqrt-branch already used and verified in
tests/test_algebraic_continuation.py: f(u, p) = u**2 - p = 0, whose
solution branch is u = sqrt(p) for p >= 0.
"""

import math

from bifpy import _capi, _process, results


def _func(state, parameters):
    return [state[0] ** 2 - parameters[0]]


def _stpnt(state, parameters, normalized_time):
    state[0] = 1.0
    parameters[0] = 1.0


def _settings(nmx=100):
    return dict(
        ips=_capi.IPS_ALGEBRAIC_SYSTEM,
        ndim=1, nicu=1, npar=1, nmx=nmx,
        ntst=20, ncol=4, iad=3,
        ilp=0, isp=0, iads=1, itmx=8, itnw=7, nwtn=3, jac=0,
        ds=0.2, dsmin=0.001, dsmax=0.5,
        rl0=-1e300, rl1=1e300, a0=-1e300, a1=1e300,
        epsl=1e-7, epsu=1e-7, epss=1e-5,
        iid=0, iplt=0,
    )


def test_uzr_labels_points_without_stopping_the_run():
    result = _process.run_continuation(
        _func, _stpnt, _settings(), icu=[1], uzr={1: [2.0, 5.0]},
    )
    branch = result.branches[0]

    # the run reaches its own nmx/rl1 bound well past both uzr
    # targets, confirming a positive parameter index only labels, it
    # does not stop the run
    end_point = branch.points[-1]
    assert end_point.point_type == results.PointType.END_POINT
    assert end_point.parameters[0] > 5.0

    labeled = [p for p in branch.points if p.is_labeled and p.point_type == results.PointType.USER_SPECIFIED_VALUE]
    assert len(labeled) == 2
    p_values = sorted(p.parameters[0] for p in labeled)
    assert math.isclose(p_values[0], 2.0, rel_tol=1e-6)
    assert math.isclose(p_values[1], 5.0, rel_tol=1e-6)
    for point in labeled:
        assert math.isclose(point.state[0], math.sqrt(point.parameters[0]), rel_tol=1e-6)


def test_negative_uzr_index_stops_the_run_there():
    result = _process.run_continuation(
        _func, _stpnt, _settings(), icu=[1], uzr={-1: 5.0},
    )
    branch = result.branches[0]

    final_point = branch.points[-1]
    assert final_point.point_type == results.PointType.USER_SPECIFIED_VALUE
    assert math.isclose(final_point.parameters[0], 5.0, rel_tol=1e-6)
    assert math.isclose(final_point.state[0], math.sqrt(5.0), rel_tol=1e-6)


def test_restart_continuation_also_supports_uzr():
    result = _process.run_continuation(_func, _stpnt, _settings(nmx=5), icu=[1])
    restart_point = result.branches[0].points[-1]

    restarted = _process.restart_continuation(
        _func, _settings(nmx=50), icu=[1], restart_point=restart_point, isw=1,
        uzr={-1: 20.0},
    )
    branch = restarted.branches[0]

    final_point = branch.points[-1]
    assert final_point.point_type == results.PointType.USER_SPECIFIED_VALUE
    assert math.isclose(final_point.parameters[0], 20.0, rel_tol=1e-6)
    assert math.isclose(final_point.state[0], math.sqrt(20.0), rel_tol=1e-6)
