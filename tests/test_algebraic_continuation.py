"""End-to-end test of the algebraic-system continuation path: the
bind(c) shim in fortran/capi/bifpy_capi.f90, the Python callback
trampolines in bifpy._worker, the subprocess isolation in
bifpy._process, and the fort.7 parser in bifpy._parsing, driving
Auto-07p's actual continuation algorithm on a model with a known
analytic solution.

The model is f(u, p) = u^2 - p = 0, whose solution branch is
u = sqrt(p) for p >= 0. Starting at (u, p) = (1, 1) and continuing in
p, every point Auto-07p finds should lie on that branch.
"""

import math
import pathlib

import pytest

from bifpy import _capi, _process, results


def _func(state, parameters):
    return [state[0] ** 2 - parameters[0]]


def _stpnt(state, parameters, normalized_time):
    state[0] = 1.0
    parameters[0] = 1.0


def _default_settings():
    """A reasonable set of Auto-07p settings for this test, following
    Auto-07p's own front end's defaults wherever this test does not
    need to override one - see fortran/capi/bifpy_capi.f90 for what
    each field means.
    """
    return dict(
        ips=_capi.IPS_ALGEBRAIC_SYSTEM,
        ndim=1, nicu=1, npar=1, nmx=100,
        ntst=20, ncol=4, iad=3,
        ilp=1, isp=2, iads=1, itmx=9, itnw=5, nwtn=3, jac=0,
        ds=0.1, dsmin=0.001, dsmax=0.5,
        rl0=0.0, rl1=10.0, a0=-1e300, a1=1e300,
        epsl=1e-7, epsu=1e-7, epss=1e-5,
    )


def test_algebraic_continuation_follows_sqrt_branch():
    result = _process.run_continuation(
        _func, _stpnt, _default_settings(), icu=[1]
    )

    assert len(result.branches) == 1
    branch = result.branches[0]
    assert len(branch.points) > 10

    for point in branch.points:
        parameter_value = point.parameters[0]
        state_value = point.state[0]
        assert math.isclose(state_value, math.sqrt(parameter_value), rel_tol=1e-6)

    # both ends of a branch are always labeled as endpoints by Auto-07p
    assert branch.points[0].point_type == results.PointType.END_POINT
    assert branch.points[0].point_type_code == 9
    assert branch.points[-1].point_type == results.PointType.END_POINT
    assert branch.points[0].is_labeled
    assert branch.points[-1].is_labeled

    # the run should have progressed roughly up to the rl1 = 10.0 bound
    assert branch.points[-1].parameters[0] > 9.0

    # points in between are ordinary, unlabeled points on the curve
    interior_points = branch.points[1:-1]
    assert interior_points
    for point in interior_points:
        assert point.point_type == results.PointType.REGULAR
        assert not point.is_labeled


def test_invalid_continuation_parameter_raises_autoerror_and_keeps_output():
    """Deliberately triggers one of Auto-07p's own unrecoverable
    errors (continuing in parameter index 0, which is not a valid
    parameter index) to confirm bifpy's subprocess isolation actually
    works: the caller gets a normal, catchable AutoError carrying
    Auto-07p's own diagnostic message, rather than the calling
    process being brought down - and the raw output is left behind
    for inspection rather than silently discarded.
    """
    with pytest.raises(_process.AutoError) as raised:
        _process.run_continuation(_func, _stpnt, _default_settings(), icu=[0])

    message = str(raised.value)
    assert "Invalid parameter index" in message

    output_dir = _extract_output_dir(message)
    assert (pathlib.Path(output_dir) / "stdout.txt").exists()


def _extract_output_dir(autoerror_message):
    """Pulls the temporary output directory path back out of an
    AutoError's message, to check that bifpy actually left it in
    place - see bifpy._process.run_continuation for why.
    """
    marker = "output files were left in "
    start = autoerror_message.index(marker) + len(marker)
    end = autoerror_message.index(" for inspection")
    return autoerror_message[start:end]
