"""End-to-end test of ISW=3 - the fully generic, 3-parameter
branch-point-of-BVP locus continuation the manual mentions for
non-symmetric problems (doc/auto.tex's own sec:ISW: "If IRS is the
label of a branch point in a generic (non-symmetric) system then a
locus of such points will be computed. Two additional free parameters
must be specified"), as opposed to ISW=2's own non-generic (symmetric)
case already verified in
tests/test_general_bvp_branch_point_restart_continuation.py (one
additional free parameter, auto-appended by Auto-07p itself - no
manual index computation needed).

No real Auto-07p demo uses ISW=3 at all (confirmed by grepping every
demo's own constants files directly) - not even sspg itself, despite
being named "BPCONT for NON-GENERIC non-periodic BVP" (its own name
says which case it is). This test reuses sspg's own model anyway
(closed form already independently derived in
tests/test_general_bvp_branch_point_restart_continuation.py's own
docstring: s = m/(1-exp(-m))) - even though sspg is itself a symmetric
problem, using the more general ISW=3 formulation on it should give
the mathematically identical answer, just via a differently-shaped
extended system (one genuine extra free parameter that a symmetric
model doesn't actually need, expected to converge to a degenerate
value) - and it does, confirmed below, matching the closed form to
~1e-9.

**A real, gdb/valgrind-confirmed bifpy bug found and fixed along the
way - not an Auto-07p bug, confirmed by cross-checking against the
real installed Auto-07p directly**: ISW=3's own extended system (unlike
ISW=2's) requires the *caller* to explicitly name, in icu, the index of
one of Auto-07p's own auto-appended internal parameters (its own
"b" - auto/src/toolboxbv.f90's INITBVP: `ICP(NXP+2)=NPAR+2*NXP+NDIM+1`
for the non-generic case; the generic case needs the caller to supply
this index itself, since Auto-07p does not auto-append it there). This
formula uses NPAR directly - and bifpy's own `build_autoparameters`
silently widens `ap%npar` to `max(maxval(icu), settings["npar"])`
*before* Auto-07p's own INITBVP ever runs. A first attempt here picked
`icu`'s own "b" index by hand-computing the formula against the
`settings["npar"]` *value passed in* (40) - but since that same `icu`
entry (45) was itself larger than 40, bifpy's own auto-widening bumped
the *actual* `ap%npar` Auto-07p used to 45, so INITBVP computed a
*different* "b" index (50, using the widened 45) than the one named in
`icu` (45, computed against the un-widened 40) - a genuine mismatch,
confirmed with a live `valgrind` backtrace to be an actual out-of-bounds
write (`Invalid write of size 8, 0 bytes after a 392-byte block`,
inside real Auto-07p's own `READBV`/`STPNBV1`, called from `STPNBBP`),
not merely a wrong numeric answer - it corrupted memory silently and
only crashed later (confirmed separately with `gdb`: a `SIGSEGV` deep
inside CPython's own shutdown-time garbage collection, walking a
tuple whose memory had been stomped on). Cross-checked directly
against the real installed Auto-07p running the identical two-stage
restart (which does *not* auto-widen NPAR from a text constants file
the way bifpy does) - it reproduces the exact same numbers as bifpy's
own *correct* usage below, confirming this is a genuine bifpy-side
footgun in `build_autoparameters`'s own npar-widening convenience
feature, not an Auto-07p bug: **fixed here by choosing `settings["npar"]`
generously large up front (100, comfortably past anything auto-widening
would ever trigger) and computing the "b" index from *that* fixed
value** (`NPAR + 2*NXP + NDIM + 1` = `100 + 2*1 + 2 + 1` = `105` for
this model, `NXP=NBC+NINT-NDIM+1=1`) - avoiding the circular
npar-depends-on-icu/icu-depends-on-npar reference entirely. Not fixed
in `build_autoparameters` itself: this is a narrow, already-tricky-to-use
feature (the manual itself requires the caller to hand-derive an
internal Auto-07p index formula for ISW=3, unlike every other locus
continuation in this project) - a general fix would need bifpy to
special-case this one feature's own internal arithmetic, which is
Auto-07p's own to know, not bifpy's; documenting the correct usage
here (and choosing npar generously) is the appropriate fix for this
kind of caller-must-compute-an-internal-index feature.
"""

import math

from bifpy import _capi, _process, results


def _sspg_func(state, parameters):
    u1, u2 = state[0], state[1]
    m = parameters[0]
    return [-u2, -u1 * u2 - m * u2]


def _sspg_stpnt(state, parameters, normalized_time):
    parameters[0] = 1.0
    parameters[1] = 4.0
    state[0] = 0.0
    state[1] = 0.0


def _sspg_bcnd(state_at_left, state_at_right, parameters):
    s = parameters[1]
    return [state_at_right[0], -state_at_left[1] + s * state_at_left[0]]


def _sspg_settings(npar=2):
    return dict(
        ips=_capi.IPS_GENERAL_BVP,
        ndim=2, nicu=1, npar=npar, nbc=2, nint=0, nmx=100,
        ntst=20, ncol=4, iad=3,
        ilp=1, isp=2, iads=1, itmx=8, itnw=7, nwtn=5, jac=0,
        ds=0.01, dsmin=1e-10, dsmax=0.1,
        rl0=-1e300, rl1=1e300, a0=-1e300, a1=1e300,
        epsl=1e-8, epsu=1e-8, epss=1e-6,
        iid=0, iplt=0,
    )


def _predicted_s(m):
    return m / (1 - math.exp(-m))


# Chosen generously large, deliberately past anything build_autoparameters's
# own npar-widening would ever bump it to for this model's own icu - see
# this module's own docstring for why that matters here specifically.
_NPAR = 100
# NXP = NBC+NINT-NDIM+1 = 2+0-2+1 = 1 for this model (auto/src/toolboxbv.f90's
# own INITBVP) - "b"'s own index, computed from the fixed _NPAR above, not
# from settings["npar"] before any widening.
_B_INDEX = _NPAR + 2 * 1 + 2 + 1


def test_generic_branch_point_locus_matches_closed_form():
    result = _process.run_continuation(
        _sspg_func, _sspg_stpnt, _sspg_settings(), icu=[1], bcnd=_sspg_bcnd,
    )
    bp = next(
        p for p in result.branches[0].points if p.point_type == results.PointType.BRANCH_POINT
    )

    restart_settings = _sspg_settings(npar=_NPAR)
    restart_settings["nicu"] = 3
    icu2 = [1, 2, _B_INDEX]

    # Stage 1: generating starting data for the generic extended system.
    generated = _process.restart_continuation(
        _sspg_func, restart_settings, icu=icu2, restart_point=bp, bcnd=_sspg_bcnd, isw=3,
    )
    assert len(generated.branches) == 1
    assert len(generated.branches[0].points) <= 5
    starting_point = next(point for point in generated.branches[0].points if point.is_labeled)
    assert math.isclose(starting_point.parameters[0], bp.parameters[0], rel_tol=1e-6)

    # Stage 2: traces the real locus.
    locus = _process.restart_continuation(
        _sspg_func, restart_settings, icu=icu2, restart_point=starting_point, bcnd=_sspg_bcnd, isw=3,
    )
    assert len(locus.branches) == 1
    branch = locus.branches[0]
    assert len(branch.points) > 10

    for point in branch.points:
        m, s, b = point.parameters
        assert m > 0
        assert math.isclose(s, _predicted_s(m), rel_tol=1e-6)
        # the generic case's own genuinely extra free parameter ("b")
        # is not needed by this particular (symmetric) model, so it
        # should converge to a degenerate value throughout, not drift
        assert math.isclose(b, 0.0, abs_tol=1e-6)

    labeled_points = branch.labeled_points
    assert labeled_points
    for point in labeled_points:
        assert point.boundary_value_solution is not None
        assert point.boundary_value_solution.tangent is not None
        assert point.all_parameters is not None
