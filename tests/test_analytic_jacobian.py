"""End-to-end test of Auto-07p's own JAC=1 analytic-derivative
support: the jac= callback in bifpy.auto._worker, its trampoline's writes
into Auto-07p's own DFDU/DFDP buffers, and bifpy.auto._process's fail-fast
validation when settings["jac"] requires a callback that was not
supplied.

The model is Auto-07p's own real "plp" demo (a one-cell, two-substrate
enzyme model - demos/plp/plp.f90 in the Auto-07p git clone), continued
in PAR(4) (RH) exactly as its own c.plp.ss constants file does, with
JAC=1: func and jac below are a direct Python port of plp.f90's own
FUNC, equations and analytic derivatives alike.

Run under bifpy.auto.IPS_EQUILIBRIUM rather than plp's own real
IPS_ALGEBRAIC_SYSTEM (IPS=1) - both dispatch through the exact same
AUTOAE-family driver (see bifpy.auto.run's own comment on
this), so this makes no difference to the actual computation. This
substitution is necessary because Hopf/branch-point detection is never
attempted at all for IPS_ALGEBRAIC_SYSTEM: Auto-07p's own CHECKSP
(auto/src/support.f90) only checks for HB/BT/ZH/GH/CP when IPS is -1
(maps), 1 (equilibria), or 11 (parabolic waves) - never IPS=0, plain
algebraic systems, which have no associated notion of dynamics or
stability at all. Two things are checked against each other here:

- jac=1 (this module's own analytic jac) must reach the same branch,
  to a tight tolerance, as jac=0 (finite differencing) on the exact
  same model - since both are finding the same mathematical curve, any
  bug in how a derivative gets written into Auto-07p's own column-major
  DFDU/DFDP buffers would show up as numerical disagreement, a missing
  bifurcation point, or a different number of points found.
- Both must match the real, separately-installed Auto-07p binary
  (invoked directly against demos/plp/plp.f90, not through bifpy) run
  with its own real c.plp.ss constants file (JAC=1), reproduced in the
  assertions below.
"""

import math

import pytest

from bifpy import auto


def _func(state, parameters):
    s, a = state[0], state[1]
    s0, a0, al, rh, rk = parameters[0], parameters[1], parameters[2], parameters[3], parameters[4]
    d = 1 + s + rk * s ** 2
    r = s * a / d
    return [
        (s0 - s) - rh * r,
        al * (a0 - a) - rh * r,
    ]


def _jac(state, parameters):
    s, a = state[0], state[1]
    al, rh, rk = parameters[2], parameters[3], parameters[4]
    d = 1 + s + rk * s ** 2
    r = s * a / d
    drds = (a * d - s * a * (1 + 2 * rk * s)) / d ** 2
    drda = s / d
    drdk = -s ** 3 * a / d ** 2

    d_equations_d_state = [
        [-1 - rh * drds, -rh * drda],
        [-rh * drds, -al - rh * drda],
    ]
    # icu=[4] here (continuing in RH alone), so only its own column is needed.
    d_equations_d_icu = [
        [-r],
        [-r],
    ]
    return d_equations_d_state, d_equations_d_icu


def _stpnt(state, parameters, normalized_time):
    parameters[0] = 110.0
    parameters[1] = 500.0
    parameters[2] = 0.2
    parameters[3] = 2.021628
    parameters[4] = 0.1
    state[0] = 4.555974e1
    state[1] = 1.777987e2


def _settings(jac):
    """Mirrors demos/plp/c.plp.ss directly (ICP=[4], NPAR=5, ISP=1,
    ITNW=5, NWTN=3, ITMX=8, EPSL=EPSU=1e-9, EPSS=1e-7, DS=0.1,
    DSMIN=0.01, DSMAX=3.0) - only rl1 differs, standing in here for
    that file's own UZSTOP={4: 6.0}: a plain upper bound on PAR(4)
    reaches the same stopping point, though not at the exact same
    value (see _assert_matches_real_auto07p's own comment on this).
    """
    return dict(
        ips=auto.IPS_EQUILIBRIUM,
        ndim=2, npar=5, nmx=200,
        ntst=20, ncol=4, iad=3,
        ilp=1, isp=1, mxbf=10, iads=1, itmx=8, itnw=5, nwtn=3, jac=jac,
        ds=0.1, dsmin=0.01, dsmax=3.0,
        rl0=-1e300, rl1=6.0, a0=-1e300, a1=1e300,
        epsl=1e-9, epsu=1e-9, epss=1e-7,
    )


# Reference numbers from the real, separately-installed Auto-07p binary
# (AUTO_DIR=/usr/lib/auto-07p /usr/bin/auto), run directly against
# demos/plp/plp.f90 with its own real c.plp.ss (JAC=1):
#
#   BR    PT  TY  LAB    PAR(4)        L2-NORM         U(1)          U(2)
#    1     1  EP    1   2.02163E+00   1.83543E+02   4.55597E+01   1.77799E+02
#    1    38  HB    2   3.49995E+00   9.40760E+01   2.79647E+01   8.98235E+01
#    1    48  HB    3   4.65046E+00   6.57556E+01   2.23669E+01   6.18346E+01
#    1    54  UZ    4   6.00000E+00   4.85751E+01   1.89456E+01   4.47281E+01
_REAL_AUTO07P_HOPF_POINTS = [
    (3.49995, 27.9647, 89.8235),
    (4.65046, 22.3669, 61.8346),
]
_REAL_AUTO07P_END_PAR4 = 6.0


def _assert_matches_real_auto07p(branch):
    hopf_points = [point for point in branch.points if point.point_type == auto.PointType.HOPF_BIFURCATION]
    assert len(hopf_points) == len(_REAL_AUTO07P_HOPF_POINTS)
    for point, (par4, u1, u2) in zip(hopf_points, _REAL_AUTO07P_HOPF_POINTS):
        assert math.isclose(point.all_parameters[3], par4, rel_tol=1e-4)
        assert math.isclose(point.state[0], u1, rel_tol=1e-4)
        assert math.isclose(point.state[1], u2, rel_tol=1e-4)

    # rl1=6.0 is a plain upper bound, not the exact stopping value the
    # real c.plp.ss's own UZSTOP={4: 6.0} is - so the run overshoots it
    # somewhat before stopping, unlike the real reference run's own
    # exact PAR(4)=6.0 - only checked loosely here for that reason.
    end_point = branch.points[-1]
    assert end_point.all_parameters[3] > _REAL_AUTO07P_END_PAR4
    assert end_point.all_parameters[3] < _REAL_AUTO07P_END_PAR4 * 1.1


def test_analytic_jacobian_matches_real_auto07p():
    result = auto.run(_func, _stpnt, _settings(jac=1), icu=[4], jac=_jac)
    assert len(result.branches) == 1
    _assert_matches_real_auto07p(result.branches[0])


def test_analytic_jacobian_matches_finite_differencing():
    """jac=1 (this test file's own analytic jac) and jac=0 (Auto-07p's
    default finite differencing) must reach the same branch - both are
    finding the same mathematical curve, so any bug in how a derivative
    gets written into Auto-07p's own column-major DFDU/DFDP buffers
    would show up as numerical disagreement here.
    """
    analytic = auto.run(_func, _stpnt, _settings(jac=1), icu=[4], jac=_jac)
    differenced = auto.run(_func, _stpnt, _settings(jac=0), icu=[4])

    assert len(analytic.branches) == 1
    assert len(differenced.branches) == 1
    analytic_points = analytic.branches[0].points
    differenced_points = differenced.branches[0].points
    assert len(analytic_points) == len(differenced_points)
    for analytic_point, differenced_point in zip(analytic_points, differenced_points):
        # parameters (not all_parameters) here: it has one entry per
        # icu, in order - icu=[4] means parameters[0] is PAR(4) (RH),
        # and unlike all_parameters, it is populated for every point,
        # not just labeled ones.
        assert math.isclose(analytic_point.parameters[0], differenced_point.parameters[0], rel_tol=1e-6)
        assert math.isclose(analytic_point.state[0], differenced_point.state[0], rel_tol=1e-6)
        assert math.isclose(analytic_point.state[1], differenced_point.state[1], rel_tol=1e-6)
        assert analytic_point.point_type == differenced_point.point_type


def test_missing_jac_callback_raises_before_starting_subprocess():
    """settings["jac"]=1 without a jac= callback must be rejected
    immediately (bifpy.auto._process._check_jac_callbacks), not silently
    left to hand Auto-07p's own Newton corrector uninitialized
    derivative memory.
    """
    with pytest.raises(ValueError, match="jac"):
        auto.run(_func, _stpnt, _settings(jac=1), icu=[4])


def test_nicu_in_settings_raises_before_starting_subprocess():
    """settings["nicu"] must be rejected immediately
    (bifpy.auto._process._check_no_nicu) - bifpy.auto always derives it
    from len(icu) itself, matching Auto-07p's own real
    AP%NICP=SIZE(ICU) (auto/src/main.f90), which has no user-settable
    NICP AUTO-constant at all.
    """
    settings = dict(_settings(jac=0), nicu=1)
    with pytest.raises(ValueError, match="nicu"):
        auto.run(_func, _stpnt, settings, icu=[4])


# The oscillator model and analytic Jacobian below are a direct port of
# Auto-07p's own real "tor" demo (demos/tor/tor.f90) - see
# examples/auto/torus_bifurcation_electronic_oscillator.py's own module
# docstring for the full model. Only enough of the real demo's own six
# runs to reach and continue its own torus-bifurcation locus is
# reproduced here; reference numbers are the real, separately-installed
# Auto-07p binary's own output running tor.auto unmodified.
def _oscillator_func(state, parameters):
    x, y, z = state[0], state[1], state[2]
    rn, be, ga, r, a3, b3 = parameters[0], parameters[1], parameters[2], parameters[3], parameters[4], parameters[5]
    return [
        (-(be + rn) * x + be * y - a3 * x ** 3 + b3 * (y - x) ** 3) / r,
        be * x - (be + ga) * y - z - b3 * (y - x) ** 3,
        y,
    ]


def _make_oscillator_jac(icu):
    def jac(state, parameters):
        x, y = state[0], state[1]
        rn, be, ga, r, a3, b3 = parameters[0], parameters[1], parameters[2], parameters[3], parameters[4], parameters[5]
        f1 = (-(be + rn) * x + be * y - a3 * x ** 3 + b3 * (y - x) ** 3) / r
        d_equations_d_state = [
            [(-(be + rn) - 3 * a3 * x ** 2 - 3 * b3 * (y - x) ** 2) / r, (be + 3 * b3 * (y - x) ** 2) / r, 0.0],
            [be + 3 * b3 * (y - x) ** 2, -(be + ga) - 3 * b3 * (y - x) ** 2, -1.0],
            [0.0, 1.0, 0.0],
        ]
        column_by_index = {
            1: (-x / r, 0.0, 0.0),
            2: ((-x + y) / r, x - y, 0.0),
            3: (0.0, -y, 0.0),
            4: (-f1 / r, 0.0, 0.0),
            6: ((y - x) ** 3 / r, -(y - x) ** 3, 0.0),
        }
        zero = (0.0, 0.0, 0.0)
        d_equations_d_icu = [
            [column_by_index.get(index, zero)[row] for index in icu]
            for row in range(3)
        ]
        return d_equations_d_state, d_equations_d_icu
    return jac


def _oscillator_stpnt(state, parameters, normalized_time):
    parameters[0] = -0.9
    parameters[1] = 0.5
    parameters[2] = -0.6
    parameters[3] = 0.6
    parameters[4] = 0.328578
    parameters[5] = 0.933578
    state[0] = 0.0
    state[1] = 0.0
    state[2] = 0.0


def test_torus_locus_start_with_ijac_equal_one_does_not_corrupt_the_stack():
    """periodic.f90's own FNTR (torus-locus continuation) calls Auto-07p's
    own FUNI with IJAC==1 (state derivatives only) through a one-element
    placeholder parameter-derivative buffer, while restarting a torus
    bifurcation as its own two-parameter locus (Auto-07p's own ISW=2) -
    unlike every jac=1 call another already-ported demo happens to
    exercise, which are all IJAC==0 or IJAC==2. Writing this callback's
    own icu-derivative half into that placeholder regardless of ijac was
    a real, previously-shipped bug: a genuine SIGSEGV inside Auto-07p's
    own real FUNI, not the silently-swallowed-exception pitfall these
    callbacks are otherwise prone to (see bifpy.auto._worker's own
    module docstring). This reproduces exactly that call path (run 4 of
    examples/auto/torus_bifurcation_electronic_oscillator.py) and checks
    the result against the real installed Auto-07p's own output.
    """
    base = dict(
        npar=6, ncol=4, iad=3, iads=1, itmx=8, nwtn=3, jac=1,
        rl0=-1e300, rl1=1e300, a0=-1e300, a1=1e300,
        epsl=1e-7, epsu=1e-7, epss=1e-5, iid=0, iplt=0,
    )
    thl = {auto.PERIOD_INDEX: 0.0}

    settings_1 = dict(base, ips=auto.IPS_EQUILIBRIUM, ndim=3, ntst=25,
                       ilp=1, isp=2, isw=1, mxbf=10, itnw=5, nmx=125,
                       ds=0.001, dsmin=0.00001, dsmax=0.01)
    result_1 = auto.run(
        _oscillator_func, _oscillator_stpnt, settings_1, icu=[1],
        jac=_make_oscillator_jac([1]), uzstop={1: [-0.9, -0.4]}, thl=thl,
    )
    hopf = next(
        p for branch in result_1.branches for p in branch.points
        if p.point_type == auto.PointType.HOPF_BIFURCATION
    )

    settings_2 = dict(settings_1, ips=auto.IPS_PERIODIC_ORBIT, ndim=3)
    result_2 = auto.restart(
        _oscillator_func, settings_2, icu=[1, auto.PERIOD_INDEX],
        jac=_make_oscillator_jac([1, auto.PERIOD_INDEX]),
        restart_point=hopf, isw=auto.ISW_HOPF_TO_PERIODIC_ORBIT, thl=thl,
    )
    branch_point = next(p for p in result_2.branches[0].points if p.point_type == auto.PointType.BRANCH_POINT)

    settings_3 = dict(settings_2, nmx=90)
    result_3 = auto.restart(
        _oscillator_func, settings_3, icu=[1, auto.PERIOD_INDEX],
        jac=_make_oscillator_jac([1, auto.PERIOD_INDEX]),
        restart_point=branch_point, isw=-1, thl=thl,
    )
    torus = next(p for p in result_3.branches[0].points if p.point_type == auto.PointType.TORUS)
    assert math.isclose(torus.parameters[0], -0.591650, rel_tol=1e-4)

    settings_4 = dict(settings_2, ilp=0, isp=0, nmx=100, ds=0.05, dsmax=0.1)
    starting_data = auto.restart(
        _oscillator_func, settings_4, icu=[1, 2, auto.PERIOD_INDEX],
        jac=_make_oscillator_jac([1, 2, auto.PERIOD_INDEX]),
        restart_point=torus, isw=auto.ISW_SPECIAL_POINT_LOCUS, thl=thl,
    )
    seed = starting_data.branches[0].points[-1]
    # Real Auto-07p's own reference: "EP 24  rn=-5.91650E-01
    # max(x,y,z)=(2.29871E-01,1.42218E-01,2.22379E-01) be=5.00000E-01".
    assert math.isclose(seed.parameters[0], -0.591650, rel_tol=1e-4)
    assert math.isclose(seed.parameters[1], 0.5, rel_tol=1e-4)
    assert math.isclose(seed.state[0], 0.229871, rel_tol=1e-4)
