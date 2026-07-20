"""End-to-end test of Auto-07p's own branch-switching from a located
extremum onto the family with nonzero adjoint variables - the manual's
own "ops" demo Run 4 (bifpy._capi.IPS_OPTIMIZATION_OF_PERIODIC_SOLUTIONS's
own docstring; see also tests/test_optimization_of_periodic_solutions.py
for Run 3, locating a single-parameter extremum, verified separately
and earlier).

This needed a real, previously-missing piece of bifpy, not just
settings: bifpy._parsing never attached a labeled IPS=15 point's own
full (primal, adjoint) shape or tangent data at all (a deliberate
choice when this problem type first landed, since a general
BoundaryValueSolution would have silently misrepresented the doubled
state - see bifpy.results.OptimalityOrbit's own docstring for the full
reasoning and the new type that fixes this) - without that tangent
data, restarting from an IPS=15 point (needed for branch-switching, or
for continuing the resulting locus further, the manual's own Runs 4-6)
was not possible at all. Added OptimalityOrbit/OptimalityOrbitTangent
and the matching bifpy._parsing/bifpy._process wiring, the same
pattern already established for HomoclinicOrbit and
BoundaryValueSolution.

The model, "Demo ops: Optimization of periodic solutions"
(auto-07p Debian package, `/usr/lib/auto-07p/demos/ops`), is the FHN-
type relaxation oscillator the real demo itself uses - chosen
deliberately here, rather than a simpler self-derived model, because
this is the one place in this project's own optimization-of-periodic-
solutions research where a *self-derived* model (the extended Bautin
model tests/test_optimization_of_periodic_solutions.py already uses,
its own objective functional trivially equal to a continuation
parameter) turned out NOT to exhibit the phenomenon being tested: its
own extremum is an ordinary FOLD, not a genuine BRANCH_POINT, so there
is no "other branch" to switch onto (confirmed empirically while
researching this test, not assumed) - the real ops model's own richer
bifurcation structure is what actually produces a branch point at its
own extremum, matching the real demo's own reported "BP1".

No exact closed form exists for this model's own extremum or its own
adjoint-variable growth rate (an FHN oscillator's own periodic-orbit
family, and the integral objective functional's own extremum along
it, are not algebraically tractable) - verified instead against the
qualitative, structural signature Auto-07p's own manual documents this
feature by, cross-checked directly against the real, installed Auto-07p
running this exact model (`/usr/lib/auto-07p/demos/ops/ops.auto`, via
the auto-07p Debian package - see docs/TODO.md): before branch-
switching, the adjoint system's own norm (PAR(12), bifpy's own
icu[2]=12 here) is identically zero along the entire extremum-locating
branch (Run 3); after switching (isw=-1, Run 4), PAR(12) becomes
genuinely nonzero and grows monotonically away from the branch point,
while the objective parameter (PAR(3), p3) stays close to its own
value at the branch point - exactly Auto-07p's own real output shows
for this same real model (BP1 at PAR(3)~=0.921972, PAR(12)=0 there;
after Run 4, PAR(3) still ~=0.921972 but PAR(12)=8.17565E-02, nonzero).

One real settings wrinkle, found empirically: the real demo's own
c.ops.4 uses JAC=1 (an analytic Jacobian) - bifpy's func callback never
supplies one (jac=0 is mandatory throughout this project, the same
constraint already established for HomCont - see
tests/test_homcont.py's own docstring), and with jac=0's own finite-
difference derivatives, this specific branch-switching corrector step
needs gentler settings than the real demo's own more aggressive ones
to converge cleanly (a smaller ds/dsmax and more Newton iterations) -
otherwise Auto-07p reports ABNORMAL_TERMINATION rather than a clean
END_POINT. This is a tuning difference, not a correctness one: the
same qualitative signature (PAR(12) growing monotonically from zero)
is what is actually checked below, not any specific numeric endpoint.

A SECOND real wrinkle, found while verifying that the resulting locus
can be continued further (the manual's own Run 5, "a 2-parameter
branch of 1-parameter extrema"): naively restarting again with the
*same* icu used for the branch-switch (Run 4) does not work - Auto-07p
reports a clean run, but the adjoint norm snaps back to exactly zero
immediately, as if landing back on the trivial branch. This is not a
bifpy bug: reading the real demo's own `ops.auto` script line by line
shows Run 5 does not reuse Run 4's own icu at all - it genuinely
reconfigures which parameters are free (`icp[1:3]=[2,11]`, dropping
the adjoint norm PAR(12) as an explicitly continued parameter and
adding a genuine second model parameter, p2, in its place - "a
2-parameter branch", not "the same 1-parameter branch continued").
Once the icu is corrected to match (`[3, 2, PERIOD_INDEX, 22, -22,
-23, -31]`, exactly `ops.auto`'s own `icp[1:3]=[2,11]` transformation),
the exact same restart_continuation machinery traces the further
locus correctly - genuinely varying both p2 and p3, matching the real
demo's own qualitative behavior (both grow together, moving away from
the branch point) - with no further code changes needed anywhere.
"""

from bifpy import _capi, _process, results


def _ops_func(state, parameters):
    x, y, z = state[0], state[1], state[2]
    p1, p2, p3, p4 = parameters[0], parameters[1], parameters[2], parameters[3]
    return [
        (-p4 * (x ** 3 / 3 - x) + (z - x) / p2 - y) / p1,
        x - p3,
        -(z - x) / p2,
    ]


def _ops_stpnt_equilibrium(state, parameters, normalized_time):
    p1, p2, p3, p4 = 0.5, 4.0, 0.9, 2.0
    state[0] = p3
    state[1] = -p4 * (p3 ** 3 / 3 - p3)
    state[2] = p3
    parameters[0] = p1
    parameters[1] = p2
    parameters[2] = p3
    parameters[3] = p4


def _equilibrium_settings():
    return dict(
        ips=_capi.IPS_EQUILIBRIUM,
        ndim=3, nicu=1, npar=4, nbc=0, nint=0, nmx=25,
        ntst=15, ncol=4, iad=3,
        ilp=1, isp=1, iads=1, itmx=8, itnw=5, nwtn=3, jac=0,
        ds=0.01, dsmin=0.001, dsmax=0.5,
        rl0=-1e300, rl1=0.95, a0=-1e300, a1=1e300,
        epsl=1e-7, epsu=1e-7, epss=1e-4,
        iid=0, iplt=0,
    )


def _periodic_settings():
    return dict(
        ips=_capi.IPS_PERIODIC_ORBIT,
        ndim=3, nicu=2, npar=4, nbc=0, nint=0, nmx=150,
        ntst=15, ncol=4, iad=3,
        ilp=1, isp=1, iads=1, itmx=8, itnw=5, nwtn=3, jac=0,
        ds=0.01, dsmin=0.001, dsmax=0.5,
        rl0=0.9, rl1=1e300, a0=-1e300, a1=1e300,
        epsl=1e-7, epsu=1e-7, epss=1e-4,
        iid=0, iplt=0,
    )


def _fopt(state, parameters):
    # The objective functional, matching the real ops.f90's own FOPT
    # exactly: just p3 itself.
    return parameters[2]


def _optimization_settings():
    return dict(
        ips=_capi.IPS_OPTIMIZATION_OF_PERIODIC_SOLUTIONS,
        ndim=3, nicu=7, npar=31, nbc=0, nint=0, nmx=25,
        ntst=15, ncol=4, iad=3,
        ilp=0, isp=2, iads=1, itmx=8, itnw=7, nwtn=3, jac=0,
        ds=-0.05, dsmin=0.001, dsmax=0.5,
        rl0=-1e300, rl1=1e300, a0=-1e300, a1=1e300,
        epsl=1e-7, epsu=1e-7, epss=1e-4,
        iid=0, iplt=0,
    )


_ICU_OPTIMIZATION = [3, _capi.PERIOD_INDEX, 12, 22, -22, -23, -31]


def _locate_branch_point():
    equilibrium_result = _process.run_continuation(
        _ops_func, _ops_stpnt_equilibrium, _equilibrium_settings(), icu=[3],
    )
    hopf = next(
        p for p in equilibrium_result.branches[0].points
        if p.point_type == results.PointType.HOPF_BIFURCATION
    )

    periodic_orbit_result = _process.restart_continuation(
        _ops_func, _periodic_settings(), icu=[3, _capi.PERIOD_INDEX], restart_point=hopf,
        source_ips=_capi.IPS_EQUILIBRIUM, isw=_capi.ISW_HOPF_TO_PERIODIC_ORBIT,
    )
    # any labeled point works as a restart point for locating the
    # extremum (see tests/test_optimization_of_periodic_solutions.py's
    # own docstring) - a fold of the periodic-orbit family itself is
    # used here since bifpy does not yet support Auto-07p's own UZR
    # (user-defined stopping/labeling) the real demo relies on to pick
    # a specific point.
    restart_point = next(
        p for p in periodic_orbit_result.branches[0].points
        if p.is_labeled and p.point_type == results.PointType.FOLD
    )

    extremum_result = _process.restart_continuation(
        _ops_func, _optimization_settings(), icu=_ICU_OPTIMIZATION, restart_point=restart_point,
        source_ips=_capi.IPS_PERIODIC_ORBIT, isw=1, fopt=_fopt,
    )
    return next(
        p for p in extremum_result.branches[0].points
        if p.point_type == results.PointType.BRANCH_POINT
    )


def test_branch_point_has_zero_adjoint_norm():
    branch_point = _locate_branch_point()
    assert branch_point.optimality_orbit is not None
    assert branch_point.optimality_orbit.tangent is not None
    # PAR(12), icu[2] here - the adjoint system's own norm - is
    # identically zero everywhere along the extremum-locating branch,
    # including at the branch point itself, before switching.
    assert branch_point.parameters[2] == 0.0


def _switched_settings():
    settings = dict(_optimization_settings())
    settings["isp"] = 0
    settings["nmx"] = 5
    settings["itnw"] = 15
    settings["itmx"] = 15
    settings["epsl"] = 1e-5
    settings["epsu"] = 1e-5
    settings["dsmax"] = 0.05
    settings["ds"] = 0.005
    return settings


def _switch_branches(branch_point):
    result = _process.restart_continuation(
        _ops_func, _switched_settings(), icu=_ICU_OPTIMIZATION, restart_point=branch_point,
        source_ips=_capi.IPS_OPTIMIZATION_OF_PERIODIC_SOLUTIONS, isw=-1, fopt=_fopt,
    )
    return result.branches[0].points


def test_branch_switching_generates_a_genuinely_nonzero_adjoint():
    branch_point = _locate_branch_point()
    objective_parameter_at_branch_point = branch_point.parameters[0]

    points = _switch_branches(branch_point)
    assert len(points) > 2

    adjoint_norms = [point.parameters[2] for point in points]
    # matches real Auto-07p's own qualitative behaviour for this exact
    # model (see this module's own docstring): the adjoint norm starts
    # at zero and grows monotonically away from the branch point,
    # while the objective parameter itself stays close to its own
    # value there.
    assert adjoint_norms[0] == 0.0
    assert all(later > earlier for earlier, later in zip(adjoint_norms, adjoint_norms[1:]))
    assert adjoint_norms[-1] > 0.0

    for point in points:
        assert abs(point.parameters[0] - objective_parameter_at_branch_point) < 0.01


def test_locus_continues_further_with_a_reconfigured_icu():
    # See this module's own docstring for why the icu below is not the
    # same one _switch_branches used: Auto-07p's own real "ops" demo
    # (Run 5) genuinely drops PAR(12) - the adjoint norm - as an
    # explicitly continued parameter and adds a genuine second model
    # parameter (p2) in its place, matching ops.auto's own
    # icp[1:3]=[2,11] transformation - naively reusing the same icu
    # does not continue the locus at all (the adjoint norm snaps back
    # to zero immediately, landing back on the trivial branch).
    branch_point = _locate_branch_point()
    switched_points = _switch_branches(branch_point)
    switched_endpoint = switched_points[-1]
    adjoint_norm_at_switched_endpoint = switched_endpoint.parameters[2]
    p2_at_switched_endpoint = 4.0  # this module's own STPNT sets p2=4.0

    further_settings = dict(_switched_settings())
    further_settings["nmx"] = 5
    further_settings["dsmax"] = 0.5
    further_settings["ds"] = 0.05
    further_settings["itnw"] = 8
    further_settings["itmx"] = 8
    further_settings["epsl"] = 1e-7
    further_settings["epsu"] = 1e-7
    icu_locus = [3, 2, _capi.PERIOD_INDEX, 22, -22, -23, -31]

    further_result = _process.restart_continuation(
        _ops_func, further_settings, icu=icu_locus, restart_point=switched_endpoint,
        source_ips=_capi.IPS_OPTIMIZATION_OF_PERIODIC_SOLUTIONS, isw=1, fopt=_fopt,
    )
    points = further_result.branches[0].points
    assert len(points) > 2

    # point.parameters here follows icu_locus's own order: (p3, p2, period)
    p3_values = [point.parameters[0] for point in points]
    p2_values = [point.parameters[1] for point in points]

    # confirms this is a genuine 2-parameter locus continuation, not a
    # degenerate/stuck restart: both parameters move meaningfully away
    # from their own starting values, matching the real demo's own
    # qualitative behaviour (both grow together, moving away from the
    # branch point) for this same real model.
    assert p3_values[-1] != p3_values[0]
    assert abs(p2_values[-1] - p2_at_switched_endpoint) > 0.01
    assert p2_values[-1] > p2_at_switched_endpoint

    for point in points:
        assert point.point_type != results.PointType.ABNORMAL_TERMINATION
