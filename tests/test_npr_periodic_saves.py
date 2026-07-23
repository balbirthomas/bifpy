"""End-to-end test of settings["npr"] (Auto-07p's own NPR AUTO-constant,
manual "Description of AUTO-Constants" chapter, "Output Control"
section) - bifpy's own npr setting.

NPR asks Auto-07p to save the current solution every npr steps, in
addition to any genuine special point (a fold, Hopf bifurcation, UZR
label, ...) - auto/src/ae.f90's own AUTOAE and auto/src/bvp.f90's own
AUTOBV both implement this identically ("IF(MOD(NTOT,NPR).EQ.0 .AND.
MOD(ITP,10).EQ.0)ITP=4+10*ITPST"), so this one setting reaches every
problem type built on either shared driver - algebraic systems,
equilibria, maps, time integration and parabolic waves (AUTOAE), and
periodic orbits, general BVP, HomCont, optimization of periodic
solutions and the remaining parabolic-PDE sub-modes (AUTOBV) - not
just the equilibrium continuation exercised directly below. A point
NPR labels this way gets point_type
bifpy.results.PointType.USER_SPECIFIED_OUTPUT (Auto-07p's own ITP=4)
and is_labeled == True, the same as any other labeled point.

Reuses tests/test_equilibrium_continuation.py's own Hopf normal form
model (see its own docstring for the closed form) purely as a
convenient, already-established fixture - this test is about npr
itself, not about that model's own bifurcation structure.
"""

from bifpy import auto, results


def _func(state, parameters):
    x, y = state[0], state[1]
    p = parameters[0]
    return [
        p * x - y - x * (x ** 2 + y ** 2),
        x + p * y - y * (x ** 2 + y ** 2),
    ]


def _stpnt(state, parameters, normalized_time):
    state[0] = 0.0
    state[1] = 0.0
    parameters[0] = -1.0


def _settings(npr=None):
    settings = dict(
        ips=auto.IPS_EQUILIBRIUM,
        ndim=2, npar=1, nmx=50,
        ntst=20, ncol=4, iad=3,
        ilp=1, isp=2, mxbf=10, iads=1, itmx=9, itnw=5, nwtn=3, jac=0,
        ds=0.1, dsmin=0.001, dsmax=0.3,
        rl0=-1.0, rl1=1.0, a0=-1e300, a1=1e300,
        epsl=1e-7, epsu=1e-7, epss=1e-5,
    )
    if npr is not None:
        settings["npr"] = npr
    return settings


def test_npr_omitted_produces_no_extra_labeled_points():
    """settings["npr"] left out entirely (the pre-existing convention
    for every settings dict predating this field) must behave exactly
    as it always has: only genuine special points get labeled."""
    result = auto.run(_func, _stpnt, _settings(), icu=[1])
    branch = result.branches[0]
    assert len(branch.points) > 5

    labeled_types = {p.point_type for p in branch.points if p.is_labeled}
    assert results.PointType.USER_SPECIFIED_OUTPUT not in labeled_types
    assert results.PointType.HOPF_BIFURCATION in labeled_types


def test_npr_labels_a_point_every_npr_steps():
    result = auto.run(_func, _stpnt, _settings(npr=2), icu=[1])
    branch = result.branches[0]
    assert len(branch.points) > 5

    npr_points = [p for p in branch.points if p.point_type == results.PointType.USER_SPECIFIED_OUTPUT]
    assert len(npr_points) >= 3
    for point in npr_points:
        assert point.is_labeled
        assert point.point_number % 2 == 0

    # the genuine Hopf bifurcation is still detected and labeled
    # independently of npr - the two mechanisms do not interfere.
    hopf = next(p for p in branch.points if p.point_type == results.PointType.HOPF_BIFURCATION)
    assert abs(hopf.parameters[0]) < 1e-6
