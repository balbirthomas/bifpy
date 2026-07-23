"""End-to-end test of Auto-07p's own parnames/unames AUTO-constants
(see the manual's "Parameter Names" section) and the name-based
resolution they unlock for icu, uzr, uzstop, thl and thu - the
parnames=/unames= arguments in bifpy.auto._process/_worker, and the
Fortran-side plumbing that resolves every one of these against
Auto-07p's own real NAMEIDX (auto/src/support.f90) rather than
reimplementing name resolution in Python - see auto/capi/bifpy_capi.f90's
own module docstring section on this feature for the full design, and
bifpy.auto._worker._resolve_icu for why icu specifically needs an
early, separate resolution step (building the numpy-array scatter
columns an analytic-derivative callback's own return value writes
into, before bifpy_run/bifpy_restart itself is ever called).

Every test below checks a name-based call reaches numerically the
same result as the equivalent int-based call on the identical model -
not just that nothing crashes - since a bug anywhere in this feature's
Fortran/ctypes marshaling (a wrong index resolved, a scatter column
misaligned, a sign lost) would otherwise be easy to miss.
"""

import math

import pytest

from bifpy import auto


def _sqrt_branch_func(state, parameters):
    return [state[0] ** 2 - parameters[0]]


def _sqrt_branch_stpnt(state, parameters, normalized_time):
    state[0] = 1.0
    parameters[0] = 1.0


def _sqrt_branch_settings():
    return dict(
        ips=auto.IPS_ALGEBRAIC_SYSTEM,
        ndim=1, nicu=1, npar=1, nmx=100,
        ntst=20, ncol=4, iad=3,
        ilp=0, isp=0, mxbf=10, iads=1, itmx=8, itnw=7, nwtn=3, jac=0,
        ds=0.2, dsmin=0.001, dsmax=0.5,
        rl0=-1e300, rl1=1e300, a0=-1e300, a1=1e300,
        epsl=1e-7, epsu=1e-7, epss=1e-5, iid=0,
    )


def test_named_icu_and_uzstop_match_int_based_run():
    baseline = auto.run(
        _sqrt_branch_func, _sqrt_branch_stpnt, _sqrt_branch_settings(),
        icu=[1], uzstop={1: 6.25},
    )
    named = auto.run(
        _sqrt_branch_func, _sqrt_branch_stpnt, _sqrt_branch_settings(),
        icu=["p"], uzstop={"p": 6.25}, parnames={1: "p"}, unames={1: "u"},
    )

    baseline_points = baseline.branches[0].points
    named_points = named.branches[0].points
    assert len(baseline_points) == len(named_points)
    for b_point, n_point in zip(baseline_points, named_points):
        assert math.isclose(b_point.parameters[0], n_point.parameters[0], rel_tol=1e-9)
        assert math.isclose(b_point.state[0], n_point.state[0], rel_tol=1e-9)
        assert b_point.point_type == n_point.point_type

    last = named_points[-1]
    assert math.isclose(last.parameters[0], 6.25, rel_tol=1e-6)
    assert math.isclose(last.state[0], 2.5, rel_tol=1e-6)


def test_named_uzr_labels_a_point_without_stopping():
    result = auto.run(
        _sqrt_branch_func, _sqrt_branch_stpnt, _sqrt_branch_settings(),
        icu=["p"], uzr={"p": 4.0}, parnames={1: "p"},
    )
    uzr_points = [
        point for point in result.branches[0].points
        if point.point_type == auto.PointType.USER_SPECIFIED_VALUE
    ]
    assert len(uzr_points) == 1
    assert math.isclose(uzr_points[0].parameters[0], 4.0, rel_tol=1e-6)
    assert math.isclose(uzr_points[0].state[0], 2.0, rel_tol=1e-6)
    # The run must have continued past the labeled point (p ranges up
    # to Auto-07p's own default rl1 here) - a plain uzr never stops it,
    # unlike uzstop's own always-stop semantics checked above.
    assert result.branches[0].points[-1].parameters[0] > 4.0


def test_negative_named_uzr_entry_stops_the_run():
    """A "-"-prefixed name is uzr's own name-based equivalent of a
    negative int index - Auto-07p's own "stop here" convention (see
    bifpy.auto._worker._negate_entry's own docstring).
    """
    result = auto.run(
        _sqrt_branch_func, _sqrt_branch_stpnt, _sqrt_branch_settings(),
        icu=["p"], uzr={"-p": 6.25}, parnames={1: "p"},
    )
    assert math.isclose(result.branches[0].points[-1].parameters[0], 6.25, rel_tol=1e-6)


def test_named_thl_does_not_change_which_curve_is_found():
    result = auto.run(
        _sqrt_branch_func, _sqrt_branch_stpnt, _sqrt_branch_settings(),
        icu=["p"], uzstop={"p": 6.25}, thl={"p": 1.0}, parnames={1: "p"},
    )
    for point in result.branches[0].points:
        assert math.isclose(point.state[0] ** 2, point.parameters[0], rel_tol=1e-6)
    assert math.isclose(result.branches[0].points[-1].parameters[0], 6.25, rel_tol=1e-6)


def test_named_thu_reweights_a_fast_state_variable():
    """Direct name-based counterpart of
    test_arclength_weighting.test_thu_reweights_a_fast_state_variable -
    see that test's own docstring for why down-weighting u2 lets the
    same step count reach much further. unames's own dict keys are
    1-based, matching Auto-07p's own U(*) numbering directly - the same
    convention thu's own int keys already use (see bifpy.auto._worker.run's
    own docstring for both).
    """
    def func(state, parameters):
        u1, u2 = state[0], state[1]
        p = parameters[0]
        return [u1 ** 2 - p, u2 - 1e6 * p]

    def stpnt(state, parameters, normalized_time):
        state[0] = 0.001
        state[1] = 1e6 * 0.001 ** 2
        parameters[0] = 0.001 ** 2

    settings = dict(
        ips=auto.IPS_ALGEBRAIC_SYSTEM,
        ndim=2, nicu=1, npar=1, nmx=50,
        ntst=20, ncol=4, iad=3,
        ilp=1, isp=2, mxbf=10, iads=1, itmx=9, itnw=5, nwtn=3, jac=0,
        ds=0.01, dsmin=1e-6, dsmax=0.5,
        rl0=0.0, rl1=1.0, a0=-1e300, a1=1e300,
        epsl=1e-7, epsu=1e-7, epss=1e-5,
    )
    unames = {1: "u1", 2: "u2"}

    unweighted = auto.run(func, stpnt, settings, icu=[1], unames=unames)
    reweighted = auto.run(func, stpnt, settings, icu=[1], thu={"u2": 1e-6}, unames=unames)

    unweighted_final_p = unweighted.branches[0].points[-1].parameters[0]
    reweighted_final_p = reweighted.branches[0].points[-1].parameters[0]
    assert reweighted_final_p > unweighted_final_p * 10


def test_named_icu_resolves_analytic_jacobian_scatter_columns_correctly():
    """The trickiest part of this feature: an analytic jac callback's
    own (ndim, len(icu)) return value must scatter into the correct
    column of Auto-07p's own (ndim, npar) DFDP buffer, keyed by icu's
    own *resolved* integer index - see
    bifpy.auto._worker._resolve_icu's own docstring for why this needs
    a separate, early Fortran round trip even when jac is the only
    thing that actually reads the result. Reuses
    test_analytic_jacobian's own real "plp" demo model (see that
    file's own docstring), continued via a named icu instead of the
    literal int 4, and checked against the int-based, finite-
    differenced run for numerical agreement - any misaligned scatter
    column would show up as a wrong Hopf point or outright divergence.
    """
    def func(state, parameters):
        s, a = state[0], state[1]
        s0, a0, al, rh, rk = parameters[0], parameters[1], parameters[2], parameters[3], parameters[4]
        d = 1 + s + rk * s ** 2
        r = s * a / d
        return [
            (s0 - s) - rh * r,
            al * (a0 - a) - rh * r,
        ]

    def jac(state, parameters):
        s, a = state[0], state[1]
        al, rh, rk = parameters[2], parameters[3], parameters[4]
        d = 1 + s + rk * s ** 2
        r = s * a / d
        drds = (a * d - s * a * (1 + 2 * rk * s)) / d ** 2
        drda = s / d

        d_equations_d_state = [
            [-1 - rh * drds, -rh * drda],
            [-rh * drds, -al - rh * drda],
        ]
        # icu=["rh"] (resolved to PAR(4)) here - only its own column is needed.
        d_equations_d_icu = [[-r], [-r]]
        return d_equations_d_state, d_equations_d_icu

    def stpnt(state, parameters, normalized_time):
        parameters[0] = 110.0
        parameters[1] = 500.0
        parameters[2] = 0.2
        parameters[3] = 2.021628
        parameters[4] = 0.1
        state[0] = 4.555974e1
        state[1] = 1.777987e2

    def settings(jac_flag):
        return dict(
            ips=auto.IPS_EQUILIBRIUM,
            ndim=2, nicu=1, npar=5, nmx=200,
            ntst=20, ncol=4, iad=3,
            ilp=1, isp=1, mxbf=10, iads=1, itmx=8, itnw=5, nwtn=3, jac=jac_flag,
            ds=0.1, dsmin=0.01, dsmax=3.0,
            rl0=-1e300, rl1=6.0, a0=-1e300, a1=1e300,
            epsl=1e-9, epsu=1e-9, epss=1e-7,
        )

    analytic_named = auto.run(
        func, stpnt, settings(jac_flag=1), icu=["rh"], jac=jac, parnames={4: "rh"},
    )
    differenced = auto.run(func, stpnt, settings(jac_flag=0), icu=[4])

    analytic_points = analytic_named.branches[0].points
    differenced_points = differenced.branches[0].points
    assert len(analytic_points) == len(differenced_points)
    for analytic_point, differenced_point in zip(analytic_points, differenced_points):
        assert math.isclose(analytic_point.parameters[0], differenced_point.parameters[0], rel_tol=1e-6)
        assert math.isclose(analytic_point.state[0], differenced_point.state[0], rel_tol=1e-6)
        assert math.isclose(analytic_point.state[1], differenced_point.state[1], rel_tol=1e-6)
        assert analytic_point.point_type == differenced_point.point_type

    hopf_points = [point for point in analytic_points if point.point_type == auto.PointType.HOPF_BIFURCATION]
    assert len(hopf_points) == 2


def test_named_icu_restart_traces_the_cusp_fold_locus():
    """Direct name-based counterpart of
    test_restart_continuation.test_restart_traces_the_cusp_fold_locus -
    checks that a name survives from the original run into a restart's
    own, typically-larger icu (a second name, "lam", not present in
    the original run's own icu at all)."""
    def func(state, parameters):
        x = state[0]
        mu, lam = parameters[0], parameters[1]
        return [mu + lam * x - x ** 3]

    def stpnt(state, parameters, normalized_time):
        state[0] = 0.0
        parameters[0] = 0.0
        parameters[1] = 1.0

    def default_settings():
        return dict(
            ips=auto.IPS_ALGEBRAIC_SYSTEM,
            ndim=1, nicu=1, npar=2, nmx=100,
            ntst=20, ncol=4, iad=3,
            ilp=1, isp=2, mxbf=10, iads=1, itmx=9, itnw=5, nwtn=3, jac=0,
            ds=0.1, dsmin=0.001, dsmax=0.5,
            rl0=-1.0, rl1=1.0, a0=-1e300, a1=1e300,
            epsl=1e-7, epsu=1e-7, epss=1e-5,
        )

    def predicted_fold_mu(lam):
        return (2 / (3 * math.sqrt(3))) * lam ** 1.5

    parnames = {1: "mu", 2: "lam"}
    settings = default_settings()
    result = auto.run(func, stpnt, settings, icu=["mu"], parnames=parnames)
    fold = next(point for point in result.branches[0].points if point.point_type == auto.PointType.FOLD)
    assert math.isclose(fold.parameters[0], predicted_fold_mu(1.0), rel_tol=1e-6)

    restart_settings = dict(settings, nicu=2, rl0=-100.0, rl1=100.0)
    locus = auto.restart(
        func, restart_settings, icu=["mu", "lam"], restart_point=fold, parnames=parnames,
    )
    assert len(locus.branches[0].points) > 1
    for point in locus.branches[0].points:
        mu, lam = point.parameters
        assert math.isclose(mu, predicted_fold_mu(lam), rel_tol=1e-4)


def test_period_special_case_needs_no_parnames_entry():
    """Auto-07p's own "PERIOD" fallback (NAMEIDX, auto/src/support.f90)
    resolves to bifpy.auto.PERIOD_INDEX directly, without needing any
    parnames entry at all - reused here verbatim (never reimplemented
    in Python), so icu=[..., "PERIOD"] must work even when parnames
    only names the model's own ordinary parameter.
    """
    starting_angular_frequency = 1.0
    ntst = 20

    def func(state, parameters):
        x, y = state[0], state[1]
        omega = parameters[0]
        return [
            x - omega * y - x * (x ** 2 + y ** 2),
            omega * x + y - y * (x ** 2 + y ** 2),
        ]

    def stpnt(state, parameters, normalized_time):
        parameters[0] = starting_angular_frequency
        parameters[auto.PERIOD_INDEX - 1] = 2 * math.pi / starting_angular_frequency
        state[0] = math.cos(2 * math.pi * normalized_time)
        state[1] = math.sin(2 * math.pi * normalized_time)

    def default_settings():
        return dict(
            ips=auto.IPS_PERIODIC_ORBIT,
            ndim=2, nicu=2, npar=1, nmx=30,
            ntst=ntst, ncol=4, iad=3,
            ilp=1, isp=2, mxbf=10, iads=1, itmx=9, itnw=5, nwtn=3, jac=0,
            ds=0.1, dsmin=0.001, dsmax=0.5,
            rl0=0.1, rl1=5.0, a0=-1e300, a1=1e300,
            epsl=1e-7, epsu=1e-7, epss=1e-5,
        )

    baseline = auto.run(func, stpnt, default_settings(), icu=[1, auto.PERIOD_INDEX])
    named = auto.run(
        func, stpnt, default_settings(), icu=["omega", "PERIOD"], parnames={1: "omega"},
    )

    baseline_points = baseline.branches[0].points
    named_points = named.branches[0].points
    assert len(baseline_points) == len(named_points)
    for b_point, n_point in zip(baseline_points, named_points):
        assert math.isclose(b_point.parameters[0], n_point.parameters[0], rel_tol=1e-9)
        assert math.isclose(b_point.state[0], n_point.state[0], rel_tol=1e-6)
        assert math.isclose(b_point.state[1], n_point.state[1], rel_tol=1e-6)


@pytest.mark.parametrize("kwargs", [
    dict(icu=["mu"], parnames={1: "way_too_long_a_name"}),
    dict(icu=["way_too_long_a_name"], parnames={1: "mu"}),
    dict(icu=["mu"], uzr={"way_too_long_a_name": 1.0}, parnames={1: "mu"}),
    dict(icu=["mu"], unames={1: "way_too_long_a_name"}, parnames={1: "mu"}),
])
def test_overlong_name_raises_before_starting_a_subprocess(kwargs):
    """Auto-07p's own name-table slot (auto/src/auto_constants.f90's
    INDEXSTR) is a fixed CHARACTER(13) - bifpy.auto._process._check_name_entries
    rejects anything longer immediately, before any subprocess starts,
    rather than letting Fortran silently truncate it.
    """
    with pytest.raises(ValueError, match="13 characters"):
        auto.run(_sqrt_branch_func, _sqrt_branch_stpnt, _sqrt_branch_settings(), **kwargs)


def test_non_ascii_name_raises_before_starting_a_subprocess():
    with pytest.raises(ValueError, match="ASCII"):
        auto.run(
            _sqrt_branch_func, _sqrt_branch_stpnt, _sqrt_branch_settings(),
            icu=["mu"], parnames={1: "μ"},
        )


def test_unrecognized_name_fails_via_autostop_like_a_bad_int_index_always_has():
    """bifpy does not check whether a name actually exists in
    parnames/unames itself (see _check_name_entries's own docstring) -
    that is Auto-07p's own real NAMEIDX's job, via its own AUTOSTOP()
    error path, exactly the same way an out-of-range int icu entry has
    always failed.
    """
    with pytest.raises(auto.AutoError):
        auto.run(
            _sqrt_branch_func, _sqrt_branch_stpnt, _sqrt_branch_settings(),
            icu=["unregistered"], parnames={1: "p"},
        )
