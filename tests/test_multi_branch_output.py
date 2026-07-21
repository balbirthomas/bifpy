"""Regression test confirming bifpy.auto._parsing.parse_fort7 correctly
separates points into different SolutionBranch objects, one per branch
Auto-07p itself reports, rather than lumping every computed point into
a single SolutionBranch regardless of which branch it belongs to.

This matters because Auto-07p does not always compute just one
branch. Whenever it finds a genuine branch point, it can - on its own,
within the same run, not something bifpy has to ask for - switch onto
the newly-found branch and keep going. A single fort.7 can therefore
describe more than one branch, and grouping every point together
regardless would silently turn several distinct curves into what
looks like one badly-behaved, discontinuous one.

The model is the textbook supercritical pitchfork bifurcation:

    u' = p*u - u^3

The trivial equilibrium u=0 exists for every p: stable for p<0,
unstable for p>0. At p=0 - a genuine branch point (a real eigenvalue
crosses zero, unlike a Hopf bifurcation, where a complex pair does) -
two new equilibria appear for p>0: u=+sqrt(p) and u=-sqrt(p), both
stable. This is a standard result covered early in almost any first
course on dynamical systems, and, because Auto-07p follows the
trivial branch straight through the branch point and also
automatically switches onto the new one, a good real-world trigger
for the bug this test guards against.
"""

import math

from bifpy import auto


def _func(state, parameters):
    u = state[0]
    p = parameters[0]
    return [p * u - u ** 3]


def _stpnt(state, parameters, normalized_time):
    state[0] = 0.0
    parameters[0] = -2.0


def _default_settings():
    return dict(
        ips=auto.IPS_EQUILIBRIUM,
        ndim=1, nicu=1, npar=1, nmx=100,
        ntst=20, ncol=4, iad=3,
        ilp=1, isp=2, iads=1, itmx=9, itnw=5, nwtn=3, jac=0,
        ds=0.1, dsmin=0.001, dsmax=0.5,
        rl0=-2.0, rl1=2.0, a0=-1e300, a1=1e300,
        epsl=1e-7, epsu=1e-7, epss=1e-5,
    )


def test_pitchfork_bifurcation_produces_correctly_grouped_branches():
    result = auto.run_continuation(_func, _stpnt, _default_settings(), icu=[1])

    assert len(result.branches) > 1

    for branch in result.branches:
        # every point in a SolutionBranch must actually report the
        # branch_number that SolutionBranch itself claims - this is
        # exactly the property that was violated before this fix.
        assert branch.points
        for point in branch.points:
            assert point.branch_number == branch.branch_number

    branch_numbers = [branch.branch_number for branch in result.branches]
    assert len(branch_numbers) == len(set(branch_numbers))

    trivial_branch = min(result.branches, key=lambda branch: branch.branch_number)
    for point in trivial_branch.points:
        # the trivial equilibrium u=0 exists for every p on this branch
        assert math.isclose(point.state[0], 0.0, abs_tol=1e-6)
        p = point.parameters[0]
        if p < -1e-5:
            assert point.stability == auto.Stability.STABLE
        elif p > 1e-5:
            assert point.stability == auto.Stability.UNSTABLE

    other_branches = [b for b in result.branches if b is not trivial_branch]
    assert other_branches
    for branch in other_branches:
        for point in branch.points:
            # u = +/- sqrt(p), both stable, for the two new branches
            # born at the pitchfork - each branch's first point is the
            # pitchfork itself (p == 0, up to solver tolerance), shared
            # with the trivial branch, so p is only ever non-negative
            # here, not strictly positive.
            p = point.parameters[0]
            assert p > -1e-6
            assert math.isclose(abs(point.state[0]), math.sqrt(max(p, 0.0)), abs_tol=1e-4)
            assert point.stability == auto.Stability.STABLE
