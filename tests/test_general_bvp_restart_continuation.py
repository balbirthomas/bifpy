"""End-to-end test of restart_continuation for a general boundary
value problem (IPS_GENERAL_BVP, IPS=4) - continuing the *locus* of a
fold in two parameters, the same idea already verified for algebraic,
equilibrium and periodic-orbit continuations in
tests/test_restart_continuation.py, now extended to general BVP.

This did not work out of the box, and needed two real, distinct fixes
along the way (both in bifpy._process/_parsing, not in this test's own
model):

  - restart_continuation itself never exposed bcnd/icnd/fopt-style
    callback arguments at all before this - general BVP's own restart
    needed bcnd specifically (a restarted run re-evaluates the same
    boundary conditions the original run did; there is nothing for
    bifpy to remember them from), so bcnd/icnd were added to
    restart_continuation's own signature (fopt was already added for
    IPS_OPTIMIZATION_OF_PERIODIC_SOLUTIONS's own restart-only support).
  - bifpy._parsing.parse_fort8_periodic_orbits could not be reused
    as-is for a general BVP's own fort.8 (in the identical WRTBV8
    format IPS_PERIODIC_ORBIT's own is) the way it already was for
    IPS_HOMCONT: it unconditionally reads each record's own "period"
    from a reserved PAR slot (bifpy._capi.PERIOD_INDEX) every other
    reused caller happens to always have populated (HomCont's own npar
    floor already guarantees at least 11+ndim slots) - but a general
    BVP has no such reserved slot or floor at all, and Bratu's
    equation (the model used here) only ever needs 1-2 parameters,
    crashing with an IndexError the first time this was tried. Fixed
    by splitting the shared low-level record reader
    (_read_fort8_bvp_family_record) away from the PeriodicOrbit-
    specific "read the period" step, and adding a genuinely separate
    bifpy.results.BoundaryValueSolution type (deliberately not reusing
    PeriodicOrbit - a general BVP is not periodic in any universal
    sense, the same reasoning bifpy.results.HomoclinicOrbit already
    has) with no period-equivalent field at all.

The model is Bratu's equation, already used and verified (a fold at
lambda = lambda_c ~= 3.513830719, for a domain of length 1) in
tests/test_general_bvp.py, extended here with a second parameter, the
domain's own length L:

    u''(t) = -lambda * L^2 * exp(u(t)),  t in [0, 1],  u(0) = u(1) = 0

Rescaling the true, physical Bratu equation u_xx + lambda*exp(u) = 0
on x in [0, L] to Auto-07p's own normalized t = x/L in [0, 1] gives
exactly this equation, with an effective lambda of lambda*L^2 in
place of the original lambda - so the exact same closed-form fold
condition already verified for the unscaled equation becomes a
genuine 2-parameter LOCUS:

    lambda * L^2 = lambda_c

checked directly against Auto-07p's own computed locus below, not
just asserted from the derivation.

A real wrinkle, discovered by driving a real restart and reading
Auto-07p's own stdout ("Generating starting data : Restart..."), not
assumed: exactly the same "generating starting data" two-call pattern
tests/test_restart_continuation.py's own periodic-orbit locus test
already documents turns out not to be specific to periodic orbits at
all - it is a property of Auto-07p's own extended-system machinery in
general (auto/src/toolboxbv.f90's own INITBVP: ITP==5 means "start a
new fold-of-BVP locus", producing only a short "generating starting
data" sub-run ending in one new labeled point; ABS(ITP)/10==5 means
"continue an already-started one", which actually traces the locus).
Restarting fresh from a plain FOLD point needs a first call to
generate that starting point, then a second call from it to trace the
real locus - the exact same two-call shape already established for
periodic orbits, now confirmed general across every AUTOBV-family
problem type this project has tried it for.
"""

import math

from bifpy import _capi, _process, results

_BRATU_CRITICAL_LAMBDA = 3.513830719


def _bratu_func(state, parameters):
    u, v = state[0], state[1]
    lam, length = parameters[0], parameters[1]
    return [v, -lam * (length ** 2) * math.exp(u)]


def _bratu_stpnt(state, parameters, normalized_time):
    parameters[0] = 0.0
    parameters[1] = 1.0
    state[0] = 0.0
    state[1] = 0.0


def _bratu_bcnd(state_at_left, state_at_right, parameters):
    return [state_at_left[0], state_at_right[0]]


def _bratu_settings():
    return dict(
        ips=_capi.IPS_GENERAL_BVP,
        ndim=2, nicu=1, npar=2, nbc=2, nint=0, nmx=100,
        ntst=10, ncol=4, iad=3,
        ilp=1, isp=2, iads=1, itmx=8, itnw=5, nwtn=3, jac=0,
        ds=0.01, dsmin=0.001, dsmax=0.2,
        rl0=-1e300, rl1=1e300, a0=-1e300, a1=1e300,
        epsl=1e-7, epsu=1e-7, epss=1e-4,
        iid=0, iplt=0,
    )


def _predicted_length(lam):
    return math.sqrt(_BRATU_CRITICAL_LAMBDA / lam)


def test_restart_continuation_traces_the_bratu_fold_of_bvp_locus():
    settings = _bratu_settings()
    result = _process.run_continuation(_bratu_func, _bratu_stpnt, settings, icu=[1], bcnd=_bratu_bcnd)

    fold = next(
        point for point in result.branches[0].points
        if point.point_type == results.PointType.FOLD
    )
    assert math.isclose(fold.parameters[0], _BRATU_CRITICAL_LAMBDA, rel_tol=1e-6)
    assert fold.boundary_value_solution is not None
    assert fold.boundary_value_solution.tangent is not None
    assert fold.all_parameters is not None

    restart_settings = dict(settings)
    restart_settings["nicu"] = 2
    icu2 = [1, 2]

    # first call: only generates starting data for the locus (a short
    # sub-run - see this module's own docstring for why)
    generated = _process.restart_continuation(
        _bratu_func, restart_settings, icu=icu2, restart_point=fold, bcnd=_bratu_bcnd,
    )
    starting_point = next(point for point in generated.branches[0].points if point.is_labeled)

    # second call, from that new point: traces the real locus
    locus = _process.restart_continuation(
        _bratu_func, restart_settings, icu=icu2, restart_point=starting_point, bcnd=_bratu_bcnd,
    )

    assert len(locus.branches) == 1
    branch = locus.branches[0]
    assert len(branch.points) > 10

    for point in branch.points:
        lam, length = point.parameters
        assert lam > 0
        assert math.isclose(lam * length ** 2, _BRATU_CRITICAL_LAMBDA, rel_tol=1e-6)
        assert math.isclose(length, _predicted_length(lam), rel_tol=1e-6)

    labeled_points = branch.labeled_points
    assert labeled_points
    for point in labeled_points:
        assert point.boundary_value_solution is not None
        assert point.boundary_value_solution.tangent is not None
        assert point.all_parameters is not None
        assert set(icu2) <= set(point.boundary_value_solution.tangent.active_parameters)
        assert len(point.boundary_value_solution.tangent.state) == len(point.boundary_value_solution.state)
