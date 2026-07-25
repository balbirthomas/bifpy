"""End-to-end test of the algebraic-system continuation path: the
bind(c) shim in auto/capi/bifpy_capi.f90, the Python callback
trampolines in bifpy.auto._worker, the subprocess isolation in
bifpy.auto._process, and the fort.7 parser in bifpy.auto._parsing, driving
Auto-07p's actual continuation algorithm on a model with a known
analytic solution.

The model is f(u, p) = u^2 - p = 0, whose solution branch is
u = sqrt(p) for p >= 0. Starting at (u, p) = (1, 1) and continuing in
p, every point Auto-07p finds should lie on that branch.
"""

import math
import pathlib
import shutil
import sys

import pytest

from bifpy import auto
from bifpy.auto import _capi


def _func(state, parameters):
    return [state[0] ** 2 - parameters[0]]


def _stpnt(state, parameters, normalized_time):
    state[0] = 1.0
    parameters[0] = 1.0


def _default_settings():
    """A reasonable set of Auto-07p settings for this test, following
    Auto-07p's own front end's defaults wherever this test does not
    need to override one - see auto/capi/bifpy_capi.f90 for what
    each field means.
    """
    return dict(
        ips=auto.IPS_ALGEBRAIC_SYSTEM,
        ndim=1, npar=1, nmx=100,
        ntst=20, ncol=4, iad=3,
        ilp=1, isp=2, mxbf=10, iads=1, itmx=9, itnw=5, nwtn=3, jac=0,
        ds=0.1, dsmin=0.001, dsmax=0.5,
        rl0=0.0, rl1=10.0, a0=-1e300, a1=1e300,
        epsl=1e-7, epsu=1e-7, epss=1e-5,
    )


def test_algebraic_continuation_follows_sqrt_branch():
    result = auto.run(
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
    assert branch.points[0].point_type == auto.PointType.END_POINT
    assert branch.points[0].point_type_code == 9
    assert branch.points[-1].point_type == auto.PointType.END_POINT
    assert branch.points[0].is_labeled
    assert branch.points[-1].is_labeled

    # the run should have progressed roughly up to the rl1 = 10.0 bound
    assert branch.points[-1].parameters[0] > 9.0

    # points in between are ordinary, unlabeled points on the curve
    interior_points = branch.points[1:-1]
    assert interior_points
    for point in interior_points:
        assert point.point_type == auto.PointType.REGULAR
        assert not point.is_labeled


def test_invalid_continuation_parameter_raises_autoerror_and_keeps_output():
    """Deliberately triggers one of Auto-07p's own unrecoverable
    errors (continuing in parameter index 0, which is not a valid
    parameter index) to confirm bifpy's subprocess isolation actually
    works: the caller gets a normal, catchable AutoError carrying
    Auto-07p's own diagnostic message, rather than the calling
    process being brought down - and the raw output is left behind
    for inspection rather than silently discarded, its path directly
    available as the exception's own output_directory attribute (see
    tests/test_keep_output.py for the success-path equivalent,
    bifpy.auto.ContinuationResult.output_directory).
    """
    with pytest.raises(auto.AutoError) as raised:
        auto.run(_func, _stpnt, _default_settings(), icu=[0])

    message = str(raised.value)
    assert "Invalid parameter index" in message

    output_dir = raised.value.output_directory
    try:
        assert (pathlib.Path(output_dir) / "stdout.txt").exists()
    finally:
        shutil.rmtree(output_dir)


def test_settings_defaults_match_auto07ps_own_manual():
    """Spot-checks bifpy.auto._capi._SETTINGS_DEFAULTS
    against Auto-07p's own manual (doc/auto.tex, "Description of
    AUTO-Constants" chapter, "Default AUTO Constants file" listing) -
    not exhaustive (every field is exercised functionally below and in
    the HomCont-specific tests), just a fast regression guard against
    an accidental future edit to one of the less commonly touched
    fields.
    """
    assert _capi._SETTINGS_DEFAULTS["ips"] == auto.IPS_EQUILIBRIUM
    assert _capi._SETTINGS_DEFAULTS["ndim"] == 2
    assert _capi._SETTINGS_DEFAULTS["npar"] == 36
    assert _capi._SETTINGS_DEFAULTS["mxbf"] == 10
    assert _capi._SETTINGS_DEFAULTS["dsmax"] == 0.1
    assert _capi._SETTINGS_DEFAULTS["nunstab"] == -1
    assert _capi._SETTINGS_DEFAULTS["nstab"] == -1
    assert _capi._SETTINGS_DEFAULTS["iequib"] == 1
    assert _capi._SETTINGS_DEFAULTS["istart"] == 5
    assert _capi._SETTINGS_DEFAULTS["iis"] == 3
    assert _capi._SETTINGS_DEFAULTS["rl0"] == -sys.float_info.max
    assert _capi._SETTINGS_DEFAULTS["rl1"] == sys.float_info.max
    assert _capi._SETTINGS_DEFAULTS["a0"] == -sys.float_info.max
    assert _capi._SETTINGS_DEFAULTS["a1"] == sys.float_info.max
    # "nicu"/"use_dat" are BifpySettings's own two non-caller-facing
    # fields (always derived - see its own class docstring) - they
    # have no place in _SETTINGS_DEFAULTS at all.
    assert "nicu" not in _capi._SETTINGS_DEFAULTS
    assert "use_dat" not in _capi._SETTINGS_DEFAULTS


def test_omitted_settings_fields_use_auto07ps_own_defaults():
    """Confirms bifpy.auto.run actually applies Auto-07p's own default
    for a settings field the caller omits, not just that the default
    dict itself holds the right numbers (the test above) - several of
    the fields left out here (mxbf, ilp, isp, dsmax, jac, ntst, ncol,
    iad) previously fell back to ctypes' own zero-fill instead (0 for
    every one of these - wrong for most: e.g. dsmax=0 makes no
    progress at all against a positive dsmin). Still finds the same
    closed-form sqrt(p) branch as the fully-specified settings above.
    """
    settings = dict(nmx=50, rl0=0.0, rl1=10.0)
    result = auto.run(_func, _stpnt, settings, icu=[1])

    assert len(result.branches) == 1
    branch = result.branches[0]
    assert len(branch.points) > 5
    for point in branch.points:
        assert math.isclose(point.state[0], math.sqrt(point.parameters[0]), rel_tol=1e-6)


def test_icu_defaults_to_the_first_parameter():
    """icu itself defaults the same way every settings field does
    (Auto-07p's own real ICP default is [1]) - omitting it entirely
    from auto.run should behave exactly like passing icu=[1] explicitly.
    """
    settings = dict(_default_settings(), nmx=20)
    with_explicit_icu = auto.run(_func, _stpnt, settings, icu=[1])
    with_default_icu = auto.run(_func, _stpnt, settings)

    assert len(with_default_icu.branches) == len(with_explicit_icu.branches) == 1
    explicit_points = with_explicit_icu.branches[0].points
    default_points = with_default_icu.branches[0].points
    assert len(default_points) == len(explicit_points)
    for default_point, explicit_point in zip(default_points, explicit_points):
        assert math.isclose(default_point.parameters[0], explicit_point.parameters[0], rel_tol=1e-9)
