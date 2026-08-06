"""End-to-end test of Auto-07p's own IBR and LAB AUTO-constants (see
the manual's "Description of AUTO-Constants", "Output Control"
chapter, "IBR"/"LAB" sections) - bifpy.auto._capi.BifpySettings's own
ibr/lab fields (settings["ibr"]/settings["lab"]).

Both set the initial branch/label number Auto-07p starts a fresh run
from (0, the default for both, meaning "determine it automatically" -
auto/src/io.f90's own NEWLAB: "IF(AP%LAB.EQ.0)AP%LAB=MLAB+1" and
"IF(IBR.NE.0)RETURN" before falling through to "AP%IBR=MBR+1"). A
nonzero value overrides that automatic choice - the branch number
becomes bifpy.results.SolutionBranch.branch_number for every point on
that branch, and the label number becomes the first labeled point's
own bifpy.results.SolutionPoint.label, incrementing by one for every
labeled point after it.

Cross-checked directly against the real, separately-installed
Auto-07p using the same from-scratch cusp model
tests/test_sp.py uses: running the real auto binary with
IBR=5, LAB=100 in c.cusp produces "BR=5" on every printed line and
labels 100/101/102 at the run's three special points (start, fold,
end) - reproduced exactly below.
"""

import math

from bifpy import auto


def _cusp_func(state, parameters):
    x = state[0]
    mu, lam = parameters[0], parameters[1]
    return [mu + lam * x - x ** 3]


def _cusp_stpnt(state, parameters, normalized_time):
    state[0] = 0.0
    parameters[0] = 0.0
    parameters[1] = 1.0


def _cusp_settings(nmx=30, **kw):
    return dict(
        ips=auto.IPS_EQUILIBRIUM,
        ndim=1, npar=2, nmx=nmx,
        ntst=5, ncol=4, iad=3,
        ilp=1, isp=2, mxbf=10, iads=1, itmx=8, itnw=5, nwtn=3, jac=0,
        ds=0.01, dsmin=0.005, dsmax=0.1,
        rl0=-100.0, rl1=100.0, a0=-1e300, a1=1e300,
        epsl=1e-6, epsu=1e-6, epss=1e-4,
        **kw,
    )


def test_ibr_and_lab_default_to_automatic_numbering():
    result = auto.run(_cusp_func, _cusp_stpnt, _cusp_settings(), icu=[1])
    branch = result.branches[0]
    labeled = [p for p in branch.points if p.is_labeled]

    assert branch.branch_number == 1
    assert [p.label for p in labeled] == [1, 2, 3]


def test_ibr_sets_the_branch_number():
    result = auto.run(_cusp_func, _cusp_stpnt, _cusp_settings(ibr=5), icu=[1])
    branch = result.branches[0]

    assert branch.branch_number == 5
    # Every point on the branch reports the same branch_number - see
    # tests/test_multi_branch_output.py's own identical assertion for
    # the automatic-numbering case.
    assert all(point.branch_number == 5 for point in branch.points)


def test_lab_sets_the_first_label_number():
    result = auto.run(_cusp_func, _cusp_stpnt, _cusp_settings(lab=100), icu=[1])
    branch = result.branches[0]
    labeled = [p for p in branch.points if p.is_labeled]

    # See this module's own docstring for the real-Auto-07p cross-check
    # this reproduces: labels 100 (start), 101 (fold), 102 (end).
    assert [p.label for p in labeled] == [100, 101, 102]
    assert [p.point_type for p in labeled] == [
        auto.PointType.END_POINT, auto.PointType.FOLD, auto.PointType.END_POINT,
    ]


def test_ibr_and_lab_combine_freely():
    result = auto.run(_cusp_func, _cusp_stpnt, _cusp_settings(ibr=5, lab=100), icu=[1])
    branch = result.branches[0]
    labeled = [p for p in branch.points if p.is_labeled]

    assert branch.branch_number == 5
    assert [p.label for p in labeled] == [100, 101, 102]
    assert math.isclose(labeled[1].all_parameters[0], 0.384900179, rel_tol=1e-6)


def test_restart_ibr_only_overrides_when_the_restart_point_leaves_it_zero():
    """auto/src/io.f90's own FINDLB only copies the restart record's
    own BR into AP%IBR "IF(AP%IBR==0)" - an explicit, nonzero
    settings["ibr"] on the restart call itself is never overwritten by
    it. Restarting with ibr left at its own default (0) instead
    inherits restart_point's own branch_number unchanged, the ordinary
    "continue this same branch" behavior every other restart test
    relies on implicitly.
    """
    result = auto.run(_cusp_func, _cusp_stpnt, _cusp_settings(nmx=5), icu=[1])
    restart_point = result.branches[0].points[-1]
    assert restart_point.branch_number == 1

    inherited = auto.restart(
        _cusp_func, _cusp_settings(nmx=10), icu=[1], restart_point=restart_point, isw=1,
    )
    assert inherited.branches[0].branch_number == 1

    overridden = auto.restart(
        _cusp_func, _cusp_settings(nmx=10, ibr=7), icu=[1], restart_point=restart_point, isw=1,
    )
    assert overridden.branches[0].branch_number == 7
