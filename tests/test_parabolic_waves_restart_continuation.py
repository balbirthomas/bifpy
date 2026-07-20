"""End-to-end test of restart_continuation for IPS_PARABOLIC_WAVES
(IPS=11) - continuing the *locus* of a fold in two parameters, the
same idea already verified for algebraic, equilibrium, periodic-orbit,
general-BVP and maps continuations elsewhere (see
tests/test_restart_continuation.py,
tests/test_general_bvp_restart_continuation.py,
tests/test_maps_restart_continuation.py), now extended to a parabolic
PDE's own travelling-wave equilibria.

Two earlier attempts at this (docs/TODO.md's "Eighteenth milestone")
both hit what looked like genuine Auto-07p failures and were reverted
- re-investigated this session and found to both be avoidable setup
mistakes rather than real limitations: one targeted a *branch-point*
locus, something Auto-07p's own real dispatch (auto/src/parabolic.f90's
AUTOPE, CASE(11)) never supports at all for this problem type -
confirmed directly by reading its own ITP branches, which only
recognize FOLD (ITP==2/7) and Hopf/Neimark-Sacker (ITP==3/8) loci, no
branch-point case; the other likely tripped on an unrelated setup
detail (settings["nicu"] must match icu's own actual length for the
restart call, same as every other problem type - easy to get wrong,
not itself evidence of a deeper issue).

IPS_PARABOLIC_WAVES dispatches through the same AUTOAE/AUTODS-family
machinery equilibria and maps use (see
tests/test_parabolic_wave_equilibrium_continuation... - actually see
examples/auto/parabolic_wave_equilibrium_continuation.py's own
docstring), so - like maps, unlike periodic orbits/general BVP - this
needs only a single restart_continuation call, no "generating starting
data" sub-run first.

The model is deliberately simple and exactly solvable: a reaction
f(u) = r - u**2 (the standard saddle-node/fold normal form), whose
spatially-homogeneous solutions are just u = +/-sqrt(r) for r >= 0 -
these are the wave ODE's own algebraic equilibria (see
examples/auto/parabolic_wave_equilibrium_continuation.py's own
docstring for why: Auto-07p continues the wave ODE's own equilibria,
independent of the wave speed c or diffusion D, since neither enters
this reaction at all). The fold - where the two branches merge - is
at u=0, r=0 (f(0)=0 and df/du(0)=-2*0=0) for *every* value of the wave
speed c, since c never appears in f: the fold's own locus in the
(r, c) plane is the exact line r=0, independent of c - checked
directly at every restarted point below, not just the first.
"""

import math

from bifpy import _capi, _process, results


_DIFFUSION_COEFFICIENT = 1.0
_WAVE_SPEED = 1.0


def _saddle_node_reaction_func(state, parameters):
    u = state[0]
    r = parameters[0]
    return [r - u ** 2]


def _saddle_node_reaction_stpnt(state, parameters, normalized_time):
    parameters[0] = 1.0
    parameters[_capi.WAVE_SPEED_INDEX - 1] = _WAVE_SPEED
    parameters[_capi.WAVE_DIFFUSION_COEFFICIENT_INDEX - 1] = _DIFFUSION_COEFFICIENT
    state[0] = -1.0  # u = -sqrt(r), the branch approaching the fold from r=1 downward
    state[1] = 0.0


def _settings(nmx, nicu):
    return dict(
        ips=_capi.IPS_PARABOLIC_WAVES,
        ndim=1, nicu=nicu, npar=_capi.WAVE_DIFFUSION_COEFFICIENT_INDEX,
        nbc=0, nint=0, nmx=nmx,
        ntst=20, ncol=4, iad=3,
        ilp=1, isp=2, iads=1, itmx=8, itnw=7, nwtn=3, jac=0,
        ds=-0.05, dsmin=0.001, dsmax=0.1,
        rl0=-1e300, rl1=1e300, a0=-1e300, a1=1e300,
        epsl=1e-7, epsu=1e-7, epss=1e-5,
        iid=0, iplt=0,
    )


def _find_fold():
    result = _process.run_continuation(
        _saddle_node_reaction_func, _saddle_node_reaction_stpnt, _settings(nmx=30, nicu=1),
        icu=[1],
    )
    return next(p for p in result.branches[0].points if p.point_type == results.PointType.FOLD)


def test_fold_is_found_at_the_exact_closed_form_value():
    fold = _find_fold()
    assert math.isclose(fold.parameters[0], 0.0, abs_tol=1e-8)


def test_fold_locus_stays_exactly_at_r_equals_zero_as_wave_speed_varies():
    fold = _find_fold()
    locus = _process.restart_continuation(
        _saddle_node_reaction_func, _settings(nmx=20, nicu=2),
        icu=[1, _capi.WAVE_SPEED_INDEX], restart_point=fold, isw=2,
    )
    points = locus.branches[0].points
    assert len(points) > 5

    # point.parameters has 3 entries, not 2, despite icu only naming
    # two - Auto-07p's own AUTOAE-family fold-locus continuation
    # auto-appends one further parameter (a reference/norm quantity
    # its own extended system needs), inserted between the two named
    # ones: (r, auto-appended, wave_speed) - confirmed empirically,
    # the same auto-appending pattern already established elsewhere in
    # this project for equilibrium/general-BVP fold-locus continuations.
    seen_distinct_wave_speeds = set()
    for point in points:
        r, _auto_appended, wave_speed = point.parameters
        assert math.isclose(r, 0.0, abs_tol=1e-6)
        seen_distinct_wave_speeds.add(round(wave_speed, 3))
    # confirms the locus genuinely moved in wave_speed, not just
    # re-reading the same restart point over and over
    assert len(seen_distinct_wave_speeds) > 3
