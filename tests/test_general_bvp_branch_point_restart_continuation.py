"""End-to-end test of restart_continuation for the *other* half of
general BVP's own extended-system locus continuation: a curve of
branch points, not folds (see
tests/test_general_bvp_restart_continuation.py for the fold-of-BVP
case already verified). Auto-07p's own manual is explicit these are a
documented capability: "Determine folds and branch points along
solution families to [a general] boundary value problem... Curves of
folds and branch points can be computed" (section "Ordinary
Differential Equations"), naming demos bvp/int/sspg - sspg
("BPCONT for non-generic non-periodic BVP", by F. Dercole) is the one
that actually exercises branch-point-of-BVP locus continuation, and is
the model this test's own closed form is derived from.

This genuinely needed research and two real fixes (both in bifpy's own
wrapping layer, not in vendored Auto-07p source or this test's own
model) rather than "just settings", unlike the fold-of-BVP case:

1. **`auto/capi/bifpy_capi.f90`'s own `allocate_icp` under-allocated
   `icp`** for this specific extended system. Branch-point-of-BVP
   continuation (`auto/src/toolboxbv.f90`'s `INITBVP`, `ITP==6`,
   Dercole's own BPCONT algorithm) auto-appends far more ICP entries
   than the fold case's own doubling - confirmed directly by reading
   `INITBVP`'s own index arithmetic (`ICP(NXP+I+2)=...`,
   `ICP(2*NXP+NDIM+I+1)=...`, etc.), and confirmed empirically: this
   model's own second restart call needed `AP%NPAR>=29` just to avoid
   Auto-07p's own explicit "NPAR should be at least 29" error, and
   `allocate_icp`'s own existing headroom (sized for the much smaller
   fold-locus case) was not enough - a genuine out-of-bounds write,
   confirmed with a live `gdb` backtrace, not a guess. Fixed by adding
   an `AP%NPAR`-proportional headroom term to `allocate_icp`'s own
   sizing formula (see its own comment for the fix).
2. **A real CPython bug**, also found and confirmed via `gdb`, not
   guessed: this problem type's own Dercole-algorithm equations
   (`FIBBP`/`ICBBP`) call the model's `func` callback (via `FUNI`'s
   own `jac=0` finite-difference fallback) far more densely than any
   other problem type this project has exercised - densely enough to
   trigger a genuine CPython garbage-collector reentrancy crash
   (`SIGSEGV`, inside the GC's own object-graph traversal, invoked
   opportunistically mid-bytecode while a ctypes callback several
   Fortran stack frames deep was executing). Fixed in
   `bifpy._worker`'s own `run`/`restart` entry points by disabling the
   garbage collector for the (short-lived, single-run) subprocess's
   own lifetime - safe, not a workaround with a real downside, since
   whatever the GC would have collected is freed when that process
   exits regardless.

No changes were needed to the restart dispatch itself
(`_RESTART_SUPPORTED_IPS_VALUES`, `restart_continuation`'s own post-
processing): `IPS_GENERAL_BVP` was already listed (for the fold case),
and the existing `write_boundary_value_solution_restart_record`/
`parse_fort8_boundary_value_solutions` machinery is fully generic
(derives every size from the actual data, not from an assumed extended
shape) - it worked for this much larger extended system unmodified,
once the two fixes above let Auto-07p's own computation actually run
to completion.

The model, "Demo sspg: Size-structured plant growth" (from the real
`sspg` Auto-07p demo, `/usr/lib/auto-07p/demos/sspg`), is a linear
boundary eigenvalue problem in disguise:

    u1' = -u2
    u2' = -u1*u2 - m*u2,     u2(0) = s*u1(0),   u1(1) = 0

The trivial solution u1=u2=0 solves this exactly for any (m, s) (run 1
of the real demo continues it in m alone). Linearizing around it
(u1=0 makes the u1*u2 term vanish from the Jacobian, so this is exact,
not approximate): v2' = -m*v2 gives v2(x) = v2(0)*exp(-m*x), and
v1' = -v2 gives v1(x) = v1(0) + (v2(0)/m)*(exp(-m*x)-1). A nontrivial
solution satisfying both linearized boundary conditions (v2(0) =
s*v1(0), v1(1) = 0) exists exactly when

    s = m / (1 - exp(-m))

- a curve of branch points on the trivial solution, in the (m, s)
plane, checked directly below (not merely asserted) against every
point Auto-07p's own restarted locus computes, to within its own
solver tolerance (~1e-6, matching this test's own epsl/epsu/epss).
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


def test_branch_point_is_found_at_the_exact_closed_form_value():
    result = _process.run_continuation(
        _sspg_func, _sspg_stpnt, _sspg_settings(), icu=[1], bcnd=_sspg_bcnd,
    )
    bp = next(
        p for p in result.branches[0].points if p.point_type == results.PointType.BRANCH_POINT
    )
    m, s = bp.parameters[0], 4.0
    assert math.isclose(s, _predicted_s(m), rel_tol=1e-6)
    assert bp.boundary_value_solution is not None
    assert bp.boundary_value_solution.tangent is not None


def test_restart_continuation_traces_the_branch_point_locus():
    result = _process.run_continuation(
        _sspg_func, _sspg_stpnt, _sspg_settings(), icu=[1], bcnd=_sspg_bcnd,
    )
    bp = next(
        p for p in result.branches[0].points if p.point_type == results.PointType.BRANCH_POINT
    )

    restart_settings = _sspg_settings(npar=40)
    restart_settings["nicu"] = 2
    icu2 = [1, 2]

    # first call: only generates starting data for the locus (a short
    # sub-run - the same "generating starting data" two-call pattern
    # already established for fold-of-BVP continuation)
    generated = _process.restart_continuation(
        _sspg_func, restart_settings, icu=icu2, restart_point=bp, bcnd=_sspg_bcnd,
    )
    starting_point = next(point for point in generated.branches[0].points if point.is_labeled)

    # second call, from that new point: traces the real locus
    locus = _process.restart_continuation(
        _sspg_func, restart_settings, icu=icu2, restart_point=starting_point, bcnd=_sspg_bcnd,
    )

    assert len(locus.branches) == 1
    branch = locus.branches[0]
    assert len(branch.points) > 10

    for point in branch.points:
        m, s = point.parameters
        assert m > 0
        assert math.isclose(s, _predicted_s(m), rel_tol=1e-5)

    labeled_points = branch.labeled_points
    assert labeled_points
    for point in labeled_points:
        assert point.boundary_value_solution is not None
        assert point.boundary_value_solution.tangent is not None
        assert point.all_parameters is not None
