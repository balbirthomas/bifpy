"""End-to-end test of switching HomCont-specific settings (IEQUIB,
NSTAB) between an original run and a restart - the last item in
docs/TODO.md's "Sub-feature gaps" section, HomCont entry: "the
underlying mechanism (a restart's own settings dict is always fresh,
never inherited from the original run) should already support this
with zero new code, but it has never been independently exercised end
to end."

Confirmed here: it does, with genuinely zero new bifpy code (no
changes to _process.py/_worker.py/bifpy_capi.f90 were needed for this
test to pass) - restart_continuation's own settings argument was
already a fresh dict for every call, so passing one with a different
iequib/nstab than the original run's own settings just works, the same
way a real multi-run Auto-07p demo chain's own restart already relies
on.

This is a direct continuation of tests/test_dat_input_saddle_node_homoclinic.py's
own mtn demo port: real Auto-07p's own mtn.auto restarts its third run
(c.mtn.3) from the first run's own first UZR-labeled point (r1('UZ1')),
switching IEQUIB from 2 (homoclinic to a saddle-node, solved for) to 1
(ordinary homoclinic to a hyperbolic equilibrium, solved for), adding
NSTAB=1 (not needed in run 1), and switching from test functions 15/16
(IPSI=[15,16], monitored via PAR(35)/PAR(36)) to test functions 9/10
(IPSI=[9,10], PAR(29)/PAR(30)) - exactly the scenario this test
reproduces, restarting from the *same* UZR point
tests/test_dat_input_saddle_node_homoclinic.py already found and
verified.

Cross-checked against the real installed Auto-07p running the
identical restart (mtn.auto's own third run, from mtn's own bundled
mtn.dat) completely independently of bifpy - matches to 6 significant
figures at both an intermediate point and the run's own end point:

    real Auto-07p:  PT10 (LAB12)  PAR(1)=7.11455   PAR(2)=0.0708176  PAR(29)=-0.464986  PAR(30)=0.00318361
                     EP15         PAR(1)=15.0379   PAR(2)=0.0942805  PAR(29)=-0.474379  PAR(30)=0.0414457

    bifpy restart:  point[9]      PAR(1)=7.1145450 PAR(2)=0.0708176  PAR(29)=-0.464986  PAR(30)=0.0031836
                     END_POINT    PAR(1)=15.037887 PAR(2)=0.0942804  PAR(29)=-0.474379  PAR(30)=0.0414456

The manual's own note about this run confirms no further UZR crossing
is expected here ("PAR(29) and PAR(30) do not change sign... no
further non-hyperbolic equilibria along this family"), matching what
both bifpy and the real installed Auto-07p report: every point but the
last is REGULAR, with the run ending only because nmx=40 was reached.

**A genuine usage detail confirmed along the way, not a bug**: the
restart's own settings["npar"] must be at least as large as the
restart_point's own all_parameters length (36 here, since IEQUIB=2's
own UZR reached PAR(36)) - Auto-07p's own restart-file reader requires
the target run's own NPAR to accommodate every parameter slot the
original run's restart record actually wrote, the same general
"widen npar/nicu to fit the extended system" pattern already
established elsewhere in this project (e.g. IFIXED's own nicu
widening).
"""

import math
import pathlib

from bifpy import _capi, _process, results


def _mtn_func(state, parameters):
    u1, u2 = state[0], state[1]
    k, gf, d, hz = parameters[0], parameters[1], parameters[2], parameters[3]
    dem = u2 ** 2 + hz ** 2
    psiz = 0.4 * u1 / (0.6 + u1)
    psif = gf * u2 ** 2 / dem
    return [
        0.5 * u1 * (1.0 - u1 / k) - u2 * psiz + d * k,
        0.6 * psiz * u2 - 0.15 * u2 - psif,
    ]


def _mtn_stpnt(state, parameters, normalized_time):
    parameters[0] = 6.0
    parameters[1] = 0.06729762
    parameters[2] = 0.01
    parameters[3] = 0.5
    parameters[_capi.HOMCONT_ORBIT_LENGTH_INDEX - 1] = 1046.178
    equilibrium_index = _capi.HOMCONT_EQUILIBRIUM_STATE_INDEX - 1
    parameters[equilibrium_index] = 5.738626
    parameters[equilibrium_index + 1] = 0.5108401


def _mtn_settings():
    return dict(
        ips=_capi.IPS_HOMCONT,
        ndim=2, nicu=4, npar=_capi.HOMCONT_EQUILIBRIUM_STATE_INDEX + 1,
        nbc=0, nint=0, nmx=30,
        ntst=100, ncol=4, iad=1,
        ilp=0, isp=0, iads=1, itmx=10, itnw=7, nwtn=3, jac=0,
        ds=0.01, dsmin=0.001, dsmax=0.05,
        rl0=-1e300, rl1=1e300, a0=-1e300, a1=1e300,
        epsl=1e-7, epsu=1e-7, epss=1e-5,
        iid=2, iplt=0,
        nunstab=-1, nstab=-1,
        iequib=2, itwist=0, istart=1,
    )


def test_iequib_switch_restart_matches_real_auto07p():
    mtn_dat_path = pathlib.Path(__file__).parent / "data" / "mtn.dat"

    result = _process.run_continuation(
        _mtn_func, _mtn_stpnt, _mtn_settings(),
        icu=[1, 2, 35, 36], uzr={35: 0.0, 36: 0.0}, ipsi=[15, 16],
        dat=mtn_dat_path,
    )
    uz_point = next(
        p for p in result.branches[0].points if p.point_type == results.PointType.USER_SPECIFIED_VALUE
    )
    assert uz_point.homoclinic_orbit is not None
    assert uz_point.homoclinic_orbit.tangent is not None

    restart_settings = dict(_mtn_settings())
    # settings genuinely different from the original run's own: a
    # wider npar (see this module's own docstring for why), NSTAB
    # newly specified, and IEQUIB switched from 2 to 1 - matching real
    # Auto-07p's own c.mtn.3 relative to c.mtn.1
    restart_settings["npar"] = len(uz_point.all_parameters)
    restart_settings["nstab"] = 1
    restart_settings["iequib"] = 1
    restart_settings["nmx"] = 40
    restart_settings["ntst"] = 50
    restart_settings["dsmax"] = 0.5
    restart_settings["ds"] = 0.02

    restarted = _process.restart_continuation(
        _mtn_func, restart_settings, icu=[1, 2, 29, 30], restart_point=uz_point,
        uzr={29: 0.0, 30: 0.0}, ipsi=[9, 10], isw=1,
    )

    branch = restarted.branches[0]
    assert len(branch.points) == 40

    # genuine continuation happened (K grows monotonically throughout)
    k_values = [point.parameters[0] for point in branch.points]
    assert all(later > earlier for earlier, later in zip(k_values, k_values[1:]))

    mid_point = branch.points[9]
    k, gf, psi9, psi10 = mid_point.parameters
    assert math.isclose(k, 7.1145450, rel_tol=1e-4)
    assert math.isclose(gf, 0.0708176, rel_tol=1e-4)
    assert math.isclose(psi9, -0.464986, rel_tol=1e-3)
    assert math.isclose(psi10, 0.0031836, rel_tol=1e-2)

    end_point = branch.points[-1]
    assert end_point.point_type == results.PointType.END_POINT
    final_k, final_gf, final_psi9, final_psi10 = end_point.parameters
    assert math.isclose(final_k, 15.0379, rel_tol=1e-4)
    assert math.isclose(final_gf, 0.0942805, rel_tol=1e-4)
    assert math.isclose(final_psi9, -0.474379, rel_tol=1e-4)
    assert math.isclose(final_psi10, 0.0414457, rel_tol=1e-3)

    # matches the manual's own note about this run: PSI_9/PSI_10 never
    # change sign, so no further UZR crossing is expected - confirmed
    # directly rather than assumed, the same way real Auto-07p and
    # bifpy both only ever report an END_POINT here, never a UZ one
    assert all(
        point.point_type != results.PointType.USER_SPECIFIED_VALUE for point in branch.points
    )
