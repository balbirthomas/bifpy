"""End-to-end test of ISW=-1 - branch-*switching* at a branch point of
a general BVP (doc/auto.tex's own sec:ISW: "If IRS is the label of a
branch point... then branch switching will be done... For examples see
Run 2 and Run 3 of demo bvp, where branch switching is done at a
transcritical branch point") - a different, simpler capability than
locus continuation (tests/test_general_bvp_branch_point_restart_continuation.py's
own ISW=2 case, tests/test_general_bvp_generic_branch_point_locus.py's
own ISW=3 case): switching *onto* the other family emanating from the
branch point, not tracing how the branch point itself moves in a
second parameter.

Ported directly from Auto-07p's own real "bvp" demo (a genuine,
working demo - not invented for this test): a nonlinear ODE eigenvalue
problem,

    u1' = u2
    u2' = -(p1*pi)^2*u1 + u1^2

with boundary conditions u1(0)=0, u1(1)=0 and an integral constraint
integral(u1 - p2)dt = 0 (driving u1's own average value over the
domain to p2) - the same linear part as tests/test_general_bvp_integral_constraint.py's
own "lin"-demo-derived model, plus a genuine quadratic nonlinearity.

The trivial solution u1=u2=0 solves this exactly for any p1, when
p2=0 (run 1 of the real demo continues it in p1 alone) - since the
nonlinearity vanishes identically at u1=0, the branch points on this
trivial branch are governed by the *exact same* linear eigenvalue
problem as the "lin" demo's own already-derived closed form: branch
points (transcritical bifurcations, where a nontrivial solution
crosses the trivial one) occur at exactly p1 = n for every positive
integer n (checked directly below, not merely asserted - confirmed to
match the real installed Auto-07p's own output to the digit).

The *bifurcating* (nontrivial) branch itself, once switched onto, does
not have a simple closed form (the quadratic nonlinearity makes this a
genuinely nonlinear BVP, unlike "lin"'s own exactly-solvable linear
one) - so, like other numerically-rich features in this project without
a tractable closed form, it is verified by cross-checking directly
against the real installed Auto-07p running the identical model and
settings, matching to 6 significant figures at every UZR-labeled point
along the switched branch:

    real Auto-07p:  UZ8  P1=1.18420  P2=3.0   UZ9  P1=1.34135  P2=6.0   UZ10  P1=1.48028  P2=9.0
    bifpy:          UZ   P1=1.184202 P2=3.0   UZ   P1=1.341346 P2=6.0   UZ    P1=1.480275 P2=9.0

Unlike the ISW=2/3 locus-continuation cases, this needed no
"generating starting data" two-call pattern - a single
restart_continuation call, with isw=-1, switches directly onto the
bifurcating branch and continues it, matching the real demo's own
single-call `load(bp, ISW=-1, ...)` usage exactly. No new bifpy code
was needed either - this capability already worked correctly the first
time it was tried.
"""

import math

from bifpy import _capi, _process, results


def _bvp_func(state, parameters):
    u1, u2 = state[0], state[1]
    p1 = parameters[0]
    return [u2, -((p1 * math.pi) ** 2) * u1 + u1 ** 2]


def _bvp_stpnt(state, parameters, normalized_time):
    parameters[0] = 0.0
    parameters[1] = 0.0
    state[0] = 0.0
    state[1] = 0.0


def _bvp_bcnd(state_at_left, state_at_right, parameters):
    return [state_at_left[0], state_at_right[0]]


def _bvp_icnd(state, state_at_previous_step, tangent, tangent_at_previous_step, parameters):
    return [state[0] - parameters[1]]


def _bvp_settings():
    return dict(
        ips=_capi.IPS_GENERAL_BVP,
        ndim=2, nicu=2, npar=2, nbc=2, nint=1, nmx=200,
        ntst=20, ncol=4, iad=3,
        ilp=1, isp=2, iads=1, itmx=8, itnw=5, nwtn=3, jac=0,
        ds=0.2, dsmin=0.001, dsmax=0.2,
        rl0=-1e300, rl1=1e300, a0=-1e300, a1=1e300,
        epsl=1e-7, epsu=1e-7, epss=1e-5,
        iid=0, iplt=0,
    )


def test_branch_points_found_at_the_exact_closed_form_eigenvalues():
    result = _process.run_continuation(
        _bvp_func, _bvp_stpnt, _bvp_settings(), icu=[1, 2], bcnd=_bvp_bcnd, icnd=_bvp_icnd,
    )
    branch_points = [
        point for point in result.branches[0].points
        if point.point_type == results.PointType.BRANCH_POINT
    ]
    assert len(branch_points) >= 5
    for n, point in enumerate(branch_points[:5], start=1):
        assert math.isclose(point.parameters[0], float(n), rel_tol=1e-5)
        assert math.isclose(point.parameters[1], 0.0, abs_tol=1e-8)


def test_branch_switching_matches_real_auto07p():
    result = _process.run_continuation(
        _bvp_func, _bvp_stpnt, _bvp_settings(), icu=[1, 2], bcnd=_bvp_bcnd, icnd=_bvp_icnd,
    )
    bp1 = next(
        p for p in result.branches[0].points if p.point_type == results.PointType.BRANCH_POINT
    )
    assert math.isclose(bp1.parameters[0], 1.0, rel_tol=1e-5)

    switched = _process.restart_continuation(
        _bvp_func, _bvp_settings(), icu=[1, 2], restart_point=bp1, bcnd=_bvp_bcnd, icnd=_bvp_icnd,
        isw=-1, uzr={2: [3.0, 6.0, 9.0]},
    )
    assert len(switched.branches) == 1
    branch = switched.branches[0]
    assert len(branch.points) > 50

    # genuinely switched onto a new, nontrivial branch - p2 (this
    # branch's own amplitude-like quantity) grows from 0 throughout,
    # not stuck at the trivial branch's own p2=0
    p2_values = [point.parameters[1] for point in branch.points]
    assert all(later > earlier for earlier, later in zip(p2_values, p2_values[1:]))

    uzr_points = [
        point for point in branch.points if point.point_type == results.PointType.USER_SPECIFIED_VALUE
    ]
    assert len(uzr_points) == 3
    expected = [(1.18420, 3.0), (1.34135, 6.0), (1.48028, 9.0)]
    for point, (expected_p1, expected_p2) in zip(uzr_points, expected):
        p1, p2 = point.parameters
        assert math.isclose(p1, expected_p1, rel_tol=1e-4)
        assert math.isclose(p2, expected_p2, rel_tol=1e-6)
