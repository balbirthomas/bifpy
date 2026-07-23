"""End-to-end test of Auto-07p's own branch-switching from a located
extremum onto the family with nonzero adjoint variables - the manual's
own "ops" demo Run 4 (bifpy.auto.IPS_OPTIMIZATION_OF_PERIODIC_SOLUTIONS's
own docstring; see also tests/test_optimization_of_periodic_solutions.py
for Run 3, locating a single-parameter extremum).

Restarting from an IPS=15 point (needed for branch-switching here, or
for continuing the resulting locus further, the manual's own Runs 4-6)
needs a labeled point's own full (primal, adjoint) shape and tangent
data - see bifpy.auto.OptimalityOrbit's own docstring for why this
needs its own type rather than reusing BoundaryValueSolution, which
would silently misrepresent the doubled state.

The model, "Demo ops: Optimization of periodic solutions"
(auto-07p Debian package, `/usr/lib/auto-07p/demos/ops`), is the FHN-
type relaxation oscillator the real demo itself uses - used here
rather than a simpler self-derived model because the extended Bautin
model tests/test_optimization_of_periodic_solutions.py already uses
does not exhibit the phenomenon being tested: its own extremum is an
ordinary FOLD, not a genuine BRANCH_POINT, so there is no "other
branch" to switch onto - the real ops model's own richer bifurcation
structure is what actually produces a branch point at its own
extremum, matching the real demo's own reported "BP1".

No exact closed form exists for this model's own extremum or its own
adjoint-variable growth rate (an FHN oscillator's own periodic-orbit
family, and the integral objective functional's own extremum along
it, are not algebraically tractable) - checked instead against the
qualitative, structural signature Auto-07p's own manual documents this
feature by: before branch-switching, the adjoint system's own norm
(PAR(12), bifpy's own icu[2]=12 here) is identically zero along the
entire extremum-locating branch (Run 3); after switching (isw=-1, Run
4), PAR(12) becomes genuinely nonzero and grows monotonically away
from the branch point, while the objective parameter (PAR(3), p3)
stays close to its own value at the branch point - matching Auto-07p's
own real output for this same model (BP1 at PAR(3)~=0.921972,
PAR(12)=0 there; after Run 4, PAR(3) still ~=0.921972 but
PAR(12)=8.17565E-02, nonzero).

One real settings wrinkle: the real demo's own c.ops.4 uses JAC=1 (an
analytic Jacobian) - bifpy's func callback never supplies one (jac=0
is mandatory throughout this project, the same constraint HomCont has
- see tests/test_homcont.py's own docstring), and with jac=0's own
finite-difference derivatives, this specific branch-switching
corrector step needs gentler settings than the real demo's own more
aggressive ones to converge cleanly (a smaller ds/dsmax and more
Newton iterations), or Auto-07p reports ABNORMAL_TERMINATION rather
than a clean END_POINT. This is a tuning difference, not a correctness
one: the same qualitative signature (PAR(12) growing monotonically
from zero) is what is actually checked below, not any specific numeric
endpoint.

A second real wrinkle: continuing the resulting locus further (the
manual's own Run 5, "a 2-parameter branch of 1-parameter extrema")
needs a different icu from the one used for the branch-switch (Run 4),
not the same one reused - naively restarting with Run 4's own icu
reports a clean run, but the adjoint norm snaps back to exactly zero
immediately, as if landing back on the trivial branch, since the real
demo's own `ops.auto` script does not reuse Run 4's own icu for Run 5
either: it genuinely reconfigures which parameters are free
(`icp[1:3]=[2,11]`, dropping the adjoint norm PAR(12) as an explicitly
continued parameter and adding a genuine second model parameter, p2,
in its place - "a 2-parameter branch", not "the same 1-parameter
branch continued"). With the icu corrected to match (`[3, 2,
PERIOD_INDEX, 22, -22, -23, -31]`, exactly `ops.auto`'s own
`icp[1:3]=[2,11]` transformation), the same restart
machinery traces the further locus correctly - genuinely varying both
p2 and p3, matching the real demo's own qualitative behavior (both
grow together, moving away from the branch point).

Restarting an existing IPS=15 point with icu genuinely reconfigured
(not just widened) this way relies on Auto-07p's own real
FINDLB/STPNBV machinery correctly recognizing the active-parameter set
has changed and computing a fresh extended-system direction for it
(rather than reusing the previous, now-mismatched tangent verbatim) -
bifpy_capi.f90's own bifpy_restart used to never set AP%NFPR from
FINDLB's own restart-point-derived value the way upstream Auto-07p's
own FINDLB_OR_STOP does, so AUTOOP's own NFPRPREV<6 check (deciding
between a first-ever entry into this problem type and a genuine
reconfigured-icu restart) always saw the wrong, stale default and took
the wrong branch - the added model parameter accordingly never moved
at all. Also see
examples/auto/optimization_of_periodic_solutions_continuation.py
(the real demo's own Runs 5-6, ported directly, cross-checked digit
for digit against the real installed Auto-07p) for the same mechanism
exercised end to end.
"""

from bifpy import auto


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
        ips=auto.IPS_EQUILIBRIUM,
        ndim=3, npar=4, nbc=0, nint=0, nmx=25,
        ntst=15, ncol=4, iad=3,
        ilp=1, isp=1, mxbf=10, iads=1, itmx=8, itnw=5, nwtn=3, jac=0,
        ds=0.01, dsmin=0.001, dsmax=0.5,
        rl0=-1e300, rl1=0.95, a0=-1e300, a1=1e300,
        epsl=1e-7, epsu=1e-7, epss=1e-4,
        iid=0, iplt=0,
    )


def _periodic_settings():
    return dict(
        ips=auto.IPS_PERIODIC_ORBIT,
        ndim=3, npar=4, nbc=0, nint=0, nmx=150,
        ntst=15, ncol=4, iad=3,
        ilp=1, isp=1, mxbf=10, iads=1, itmx=8, itnw=5, nwtn=3, jac=0,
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
        ips=auto.IPS_OPTIMIZATION_OF_PERIODIC_SOLUTIONS,
        ndim=3, npar=31, nbc=0, nint=0, nmx=25,
        ntst=15, ncol=4, iad=3,
        ilp=0, isp=2, mxbf=10, iads=1, itmx=8, itnw=7, nwtn=3, jac=0,
        ds=-0.05, dsmin=0.001, dsmax=0.5,
        rl0=-1e300, rl1=1e300, a0=-1e300, a1=1e300,
        epsl=1e-7, epsu=1e-7, epss=1e-4,
        iid=0, iplt=0,
    )


_ICU_OPTIMIZATION = [3, auto.PERIOD_INDEX, 12, 22, -22, -23, -31]


def _locate_branch_point():
    equilibrium_result = auto.run(
        _ops_func, _ops_stpnt_equilibrium, _equilibrium_settings(), icu=[3],
    )
    hopf = next(
        p for p in equilibrium_result.branches[0].points
        if p.point_type == auto.PointType.HOPF_BIFURCATION
    )

    periodic_orbit_result = auto.restart(
        _ops_func, _periodic_settings(), icu=[3, auto.PERIOD_INDEX], restart_point=hopf,
        source_ips=auto.IPS_EQUILIBRIUM, isw=auto.ISW_HOPF_TO_PERIODIC_ORBIT,
        uzr={3: [0.92, 0.93]},
    )
    # Matches the real demo's own Run 2/3 restart point (its own UZ1,
    # PAR(3)=0.93, the branch's first crossing of either uzr target,
    # well before either of this same branch's own two folds) rather
    # than the first fold Auto-07p happens to find (bifpy has
    # supported uzr= since well before this test module was written -
    # the "does not yet support UZR" claim this comment used to make
    # was simply never revisited): the fold-based extremum
    # test_locus_continues_further_with_a_reconfigured_icu used to
    # restart from turned out to be a genuinely different, near-
    # degenerate point where the second free parameter's own extended-
    # system direction is singular (Auto-07p's real corrector cannot
    # move it at all, with or without an analytic Jacobian, no matter
    # how far from the branch point the switched branch itself is
    # first moved) - unrelated to the real bug that comment's test was
    # actually written to guard against. (A single uzr={3: 0.92}
    # target alone, tried first here, is not equivalent: this same
    # branch also crosses PAR(3)=0.92 a second time, after both folds,
    # landing on a completely different, higher-period arm of the
    # family - not what the real demo's own UZ1 restart point is.)
    restart_point = next(
        p for p in periodic_orbit_result.branches[0].points
        if p.point_type == auto.PointType.USER_SPECIFIED_VALUE
    )

    extremum_result = auto.restart(
        _ops_func, _optimization_settings(), icu=_ICU_OPTIMIZATION, restart_point=restart_point,
        source_ips=auto.IPS_PERIODIC_ORBIT, isw=1, fopt=_fopt,
    )
    return next(
        p for p in extremum_result.branches[0].points
        if p.point_type == auto.PointType.BRANCH_POINT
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
    result = auto.restart(
        _ops_func, _switched_settings(), icu=_ICU_OPTIMIZATION, restart_point=branch_point,
        source_ips=auto.IPS_OPTIMIZATION_OF_PERIODIC_SOLUTIONS, isw=-1, fopt=_fopt,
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
    icu_locus = [3, 2, auto.PERIOD_INDEX, 22, -22, -23, -31]

    further_result = auto.restart(
        _ops_func, further_settings, icu=icu_locus, restart_point=switched_endpoint,
        source_ips=auto.IPS_OPTIMIZATION_OF_PERIODIC_SOLUTIONS, isw=1, fopt=_fopt,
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
        assert point.point_type != auto.PointType.ABNORMAL_TERMINATION
