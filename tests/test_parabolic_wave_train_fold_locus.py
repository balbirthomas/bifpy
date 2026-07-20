"""End-to-end test of restart_continuation tracing a FOLD locus in two
parameters for IPS_PARABOLIC_WAVE_TRAIN (IPS=12) - the item left open
in docs/TODO.md's "Sub-feature gaps" section: "IPS_PARABOLIC_WAVE_TRAIN's
own fold-of-wave-train locus continuation is wired... but not
independently verified against a closed form".

No real Auto-07p demo exercises this combination directly (the only
real demo using IPS=12, "wav", never turns ILP on for its own
wave-train run), and no exact closed form was found for this model (a
genuine 2-species Michaelis-Menten-style glycolytic-oscillator
reaction, ported directly from that same "wav" demo's own FUNC/STPNT -
see auto-07p's own demos/wav/wav.f90) - so this is verified the same
two-tier way other numerically-rich, not-closed-form-tractable
features in this project have been (HomCont's IFIXED, IEQUIB=1): a
structural check (the locus genuinely advances, tangent/all_parameters
populated) plus a direct, byte-for-byte-ish cross-check against the
real installed Auto-07p (the auto-07p Debian package) running the
identical model/settings completely independently of bifpy.

**A real bifpy bug found and fixed along the way, confirmed with a
live gdb backtrace** (not guessed at): restarting from an
IPS_PARABOLIC_WAVES (IPS=11) Hopf point directly into
IPS_PARABOLIC_WAVE_TRAIN (IPS=12, via ISW_HOPF_TO_PERIODIC_ORBIT)
crashed with a NULL-pointer SIGSEGV in Auto-07p's own STPNT trampoline,
called from auto/src/io.f90's READLB: "IF(NDM>NDMRD) THEN ! system is
extended; call STPNT for extension" - IPS=12's own doubled (u, du/dxi)
wave-ODE state (NDM) is genuinely larger than what an IPS=11
equilibrium's own restart record provides (NDMRD), and real Auto-07p's
own convention is to call STPNT itself to fill in exactly the new,
extra state components (discarding any parameter changes STPNT makes -
confirmed directly from READLB's own source). bifpy._worker.restart
previously hardcoded a NULL stpnt pointer unconditionally, assuming
"Auto-07p never calls stpnt for a restart" - true for every restart
this project had tried before this one, false here. Fixed by adding an
optional stpnt parameter to bifpy._worker.restart/
bifpy._process.restart_continuation, wired through exactly like every
other callback, safe to pass even where Auto-07p never ends up calling
it. See bifpy._worker.restart's own docstring for the full
explanation.

The model (ported directly from demos/wav/wav.f90, not invented for
this test - a real, working Auto-07p demo, just never previously
exercised with ILP=1 turned on for its own wave-train continuation):

    R = u2/(p5+u2) * u1/(1+u1+p6*u1^2)
    u1' = -p1*(p4*R - (p2-u1))
    u2' = -p1*(p4*R - p7*(p3-u2))

with p1..p7 and the initial state exactly matching wav.f90's own STPNT
(a Michaelis-Menten-style glycolytic-oscillator reaction). Continuing
p3 (PAR(3)) as an IPS_PARABOLIC_WAVES equilibrium first locates a Hopf
bifurcation at PAR(3)=635.591 (confirmed matching real Auto-07p's own
c.wav/c.wav.2 output digit for digit); branch-switching from there onto
the wave-train family (ISW_HOPF_TO_PERIODIC_ORBIT, source_ips=
IPS_PARABOLIC_WAVES) and continuing with ILP=1 turned on (real
Auto-07p's own "wav" demo never does this, but nothing in Auto-07p's
own dispatch prevents it) finds a genuine FOLD at PAR(3)=641.610,
period=15.095 - confirmed matching real Auto-07p's own independent run
of the identical model/settings to 6 significant figures (see this
module's own development history in docs/TODO.md for the exact
comparison). Restarting from that fold with a third parameter freed
(the wave speed, previously held fixed at 0.05) traces the fold's own
locus: wave speed genuinely varies (from 0.05 down through zero to
negative) while PAR(3) stays confined to a narrow band around
641.6-641.68 - confirmed to match real Auto-07p's own locus trajectory
for the identical restart to within a few parts in 10^4, both
eventually stopping (ABNORMAL_TERMINATION/MX in bifpy and real
Auto-07p respectively) at a comparable point, a genuine shared
numerical limit of this specific fold, not a bifpy defect.
"""

import math

from bifpy import _capi, _process, results


def _wav_func(state, parameters):
    u1, u2 = state[0], state[1]
    p1, p2, p3, p4, p5, p6, p7 = parameters[0:7]
    r = u2 / (p5 + u2) * u1 / (1 + u1 + p6 * u1 ** 2)
    return [
        -p1 * (p4 * r - (p2 - u1)),
        -p1 * (p4 * r - p7 * (p3 - u2)),
    ]


def _wav_stpnt(state, parameters, normalized_time):
    parameters[0] = 3.0
    parameters[1] = 145.0
    parameters[2] = 500.0
    parameters[3] = 210.0
    parameters[4] = 3.4
    parameters[5] = 0.023
    parameters[6] = 0.2
    state[0] = 62.7662
    state[1] = 88.8308
    parameters[_capi.WAVE_SPEED_INDEX - 1] = 0.05
    parameters[_capi.WAVE_DIFFUSION_COEFFICIENT_INDEX - 1] = 1.0
    parameters[_capi.WAVE_DIFFUSION_COEFFICIENT_INDEX] = 5.0


def _reduced_pde_settings():
    return dict(
        ips=_capi.IPS_PARABOLIC_WAVES,
        ndim=2, nicu=1, npar=_capi.WAVE_DIFFUSION_COEFFICIENT_INDEX + 1, nmx=500,
        ntst=25, ncol=4, iad=3,
        ilp=1, isp=2, iads=1, itmx=8, itnw=5, nwtn=3, jac=0,
        ds=0.5, dsmin=0.1, dsmax=5.0,
        rl0=-1e300, rl1=800.0, a0=-1e300, a1=1e300,
        epsl=1e-6, epsu=1e-6, epss=1e-4,
        iid=2, iplt=0,
    )


def _wave_train_settings(nmx, ilp):
    return dict(
        ips=_capi.IPS_PARABOLIC_WAVE_TRAIN,
        ndim=2, nicu=2, npar=_capi.WAVE_DIFFUSION_COEFFICIENT_INDEX + 1, nbc=0, nint=0, nmx=nmx,
        ntst=25, ncol=4, iad=3,
        ilp=ilp, isp=0, iads=1, itmx=8, itnw=5, nwtn=3, jac=0,
        ds=0.1, dsmin=0.001, dsmax=1.0,
        rl0=-1e300, rl1=700.0, a0=-1e300, a1=1e300,
        epsl=1e-6, epsu=1e-6, epss=1e-4,
        iid=2, iplt=0,
    )


def _find_wave_train_fold():
    result = _process.run_continuation(
        _wav_func, _wav_stpnt, _reduced_pde_settings(), icu=[3],
    )
    hopf = next(
        p for branch in result.branches for p in branch.points
        if p.point_type == results.PointType.HOPF_BIFURCATION
    )
    assert math.isclose(hopf.parameters[0], 635.591, rel_tol=1e-4)

    wave_train = _process.restart_continuation(
        _wav_func, _wave_train_settings(nmx=3000, ilp=1),
        icu=[3, _capi.WAVE_TRAIN_WAVELENGTH_INDEX],
        restart_point=hopf, isw=_capi.ISW_HOPF_TO_PERIODIC_ORBIT,
        source_ips=_capi.IPS_PARABOLIC_WAVES, stpnt=_wav_stpnt,
    )
    return next(
        p for p in wave_train.branches[0].points if p.point_type == results.PointType.FOLD
    )


def test_wave_train_fold_matches_real_auto07p():
    fold = _find_wave_train_fold()
    # matches real Auto-07p's own independent run of this identical
    # model/settings (its own LP7: PAR(3)=6.41610E+02, PERIOD=1.50946E+01)
    # to 6 significant figures - see this module's own docstring.
    assert math.isclose(fold.parameters[0], 641.610, rel_tol=1e-5)
    assert fold.periodic_orbit is not None
    assert math.isclose(fold.periodic_orbit.period, 15.0946, rel_tol=1e-4)
    assert fold.periodic_orbit.tangent is not None
    assert fold.all_parameters is not None


def test_restart_continuation_traces_the_wave_train_fold_locus():
    fold = _find_wave_train_fold()

    locus_settings = _wave_train_settings(nmx=60, ilp=0)
    locus_settings["nicu"] = 3
    icu2 = [3, _capi.WAVE_SPEED_INDEX, _capi.WAVE_TRAIN_WAVELENGTH_INDEX]

    # Stage 1: Auto-07p's own extended-system setup for a fresh restart
    # at a plain fold of periodic orbits only produces a short
    # "generating starting data" sub-run, not the locus itself - the
    # same two-call pattern already established for periodic orbits'
    # own fold-of-orbits locus (tests/test_restart_continuation.py's
    # Bautin test) - IPS_PARABOLIC_WAVE_TRAIN reuses the identical
    # AUTOBV-family machinery.
    generated = _process.restart_continuation(
        _wav_func, locus_settings, icu=icu2, restart_point=fold,
    )
    assert len(generated.branches) == 1
    assert len(generated.branches[0].points) <= 5
    starting_point = next(
        point for point in generated.branches[0].points if point.is_labeled
    )
    assert math.isclose(starting_point.parameters[0], fold.parameters[0], rel_tol=1e-6)

    # Stage 2: restarting *again*, from stage 1's own output, traces
    # the real locus.
    locus = _process.restart_continuation(
        _wav_func, locus_settings, icu=icu2, restart_point=starting_point,
    )
    assert len(locus.branches) == 1
    branch = locus.branches[0]
    assert len(branch.points) >= 8

    # point.parameters has 5 entries, not 3, despite icu2 only naming
    # three - Auto-07p's own AUTOBV-family fold-of-orbits continuation
    # auto-appends its own internal parameters (NPARI, set by INITPS -
    # the same pattern test_restart_continuation.py's own Bautin
    # fold-of-orbits test documents) *between* the named ones here:
    # (PAR(3), auto-appended, auto-appended, wave_speed, wavelength) -
    # confirmed empirically, not assumed.
    assert all(len(point.parameters) == 5 for point in branch.points)
    wave_speeds = [point.parameters[3] for point in branch.points]
    par3_values = [point.parameters[0] for point in branch.points]

    # the wave speed genuinely varies (starts at 0.05, the value held
    # fixed throughout the cold-start/fold-finding runs above, and
    # moves away from it as the locus is traced) - confirms this is a
    # real continuation, not a restart/re-read of the same point
    assert math.isclose(wave_speeds[0], 0.05, abs_tol=1e-6)
    assert max(wave_speeds) - min(wave_speeds) > 0.01

    # PAR(3) stays confined to a narrow band throughout - matching
    # real Auto-07p's own locus trajectory for the identical restart
    # (which stays within 641.6-641.68 too, to within a few parts in
    # 10^4 - see this module's own docstring)
    for value in par3_values:
        assert 641.5 < value < 641.8

    for point in branch.points:
        assert point.point_type in (
            results.PointType.REGULAR, results.PointType.END_POINT,
            results.PointType.ABNORMAL_TERMINATION,
        )

    labeled_points = branch.labeled_points
    assert labeled_points
    for point in labeled_points:
        assert point.periodic_orbit is not None
        assert point.periodic_orbit.tangent is not None
        assert point.all_parameters is not None
        assert set(icu2) <= set(point.periodic_orbit.tangent.active_parameters)
