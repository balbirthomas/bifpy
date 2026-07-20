"""End-to-end test of Auto-07p's own THL/THU AUTO-constants (docs/TODO.md's
"Task #87"): the thl=/thu= parameters in bifpy._process/_worker, their
flattening in bifpy._worker._flatten_index_value_dict, and the new
populate_ac_thl/populate_ac_thu subroutines in auto/capi/bifpy_capi.f90
that feed AUTO_CONSTANTS::IVTHL/IVTHU - the same module-level state
Auto-07p's own INIT3 (auto/src/support.f90) reads to build its
pseudo-arclength stepsize metric.

THL/THU do not change *which* curve Auto-07p finds (every point on a
branch still satisfies the model's own equations exactly, regardless of
weighting) - they change how far apart consecutive points end up for a
given step count, by changing how much a particular parameter (THL) or
state variable (THU) counts towards the "distance" Auto-07p's own
pseudo-arclength continuation measures. So each test below deliberately
builds a model where one variable's natural scale is wildly different
from the others' (dominating the default, equally-weighted metric), and
checks that down-weighting it via thl/thu measurably changes how far
the branch gets in a fixed number of steps (settings["nmx"]) - not just
that nothing crashes - while every point found, under either weighting,
still satisfies the model's own equations to a tight tolerance.
"""

import math

from bifpy import _capi, _process


def test_thu_reweights_a_fast_state_variable():
    """u2 = 1e6*p moves a million times faster than u1 = sqrt(p) as p
    grows - with every weight at its default of 1.0, Auto-07p's own
    stepsize metric is dominated by u2's own rapid motion, so each step
    advances p only a tiny amount. Down-weighting u2 via thu removes
    that domination, letting the same step count reach much further.
    """
    def func(state, parameters):
        u1, u2 = state[0], state[1]
        p = parameters[0]
        return [u1 ** 2 - p, u2 - 1e6 * p]

    def stpnt(state, parameters, normalized_time):
        state[0] = 0.001
        state[1] = 1e6 * 0.001 ** 2
        parameters[0] = 0.001 ** 2

    settings = dict(
        ips=_capi.IPS_ALGEBRAIC_SYSTEM,
        ndim=2, nicu=1, npar=1, nmx=50,
        ntst=20, ncol=4, iad=3,
        ilp=1, isp=2, iads=1, itmx=9, itnw=5, nwtn=3, jac=0,
        ds=0.01, dsmin=1e-6, dsmax=0.5,
        rl0=0.0, rl1=1.0, a0=-1e300, a1=1e300,
        epsl=1e-7, epsu=1e-7, epss=1e-5,
    )

    unweighted = _process.run_continuation(func, stpnt, settings, icu=[1])
    reweighted = _process.run_continuation(func, stpnt, settings, icu=[1], thu={2: 1e-6})

    for result in (unweighted, reweighted):
        for point in result.branches[0].points:
            u1, u2 = point.state
            p = point.parameters[0]
            assert math.isclose(u1, math.sqrt(p), rel_tol=1e-5)
            assert math.isclose(u2, 1e6 * p, rel_tol=1e-5)

    unweighted_final_p = unweighted.branches[0].points[-1].parameters[0]
    reweighted_final_p = reweighted.branches[0].points[-1].parameters[0]
    # Empirically (see this file's own history) thu={2: 1e-6} reaches
    # roughly 400x further in the same 50 steps - only checked loosely
    # (10x) here, since the exact factor is not itself the point.
    assert reweighted_final_p > unweighted_final_p * 10


def test_thl_reweights_a_large_magnitude_parameter():
    """p ranges over roughly [0, 1e6] while u = sqrt(p/1e6) stays in
    [0, 1] - with every weight at its default of 1.0, Auto-07p's own
    stepsize metric is dominated by p's own large-magnitude motion, so
    each step advances p only a small amount relative to its own huge
    range. Down-weighting p via thl lets the same step count reach much
    further, the mirror image of thu's own test above.
    """
    def func(state, parameters):
        u = state[0]
        p = parameters[0]
        return [u ** 2 - p / 1e6]

    def stpnt(state, parameters, normalized_time):
        state[0] = 0.001
        parameters[0] = 1e6 * 0.001 ** 2

    settings = dict(
        ips=_capi.IPS_ALGEBRAIC_SYSTEM,
        ndim=1, nicu=1, npar=1, nmx=50,
        ntst=20, ncol=4, iad=3,
        ilp=1, isp=2, iads=1, itmx=9, itnw=5, nwtn=3, jac=0,
        ds=0.01, dsmin=1e-6, dsmax=0.5,
        rl0=0.0, rl1=1e6, a0=-1e300, a1=1e300,
        epsl=1e-7, epsu=1e-7, epss=1e-5,
    )

    unweighted = _process.run_continuation(func, stpnt, settings, icu=[1])
    reweighted = _process.run_continuation(func, stpnt, settings, icu=[1], thl={1: 1e-6})

    for result in (unweighted, reweighted):
        for point in result.branches[0].points:
            u = point.state[0]
            p = point.parameters[0]
            assert math.isclose(u ** 2, p / 1e6, abs_tol=1e-9)

    unweighted_final_p = unweighted.branches[0].points[-1].parameters[0]
    reweighted_final_p = reweighted.branches[0].points[-1].parameters[0]
    # Empirically (see this file's own history) thl={1: 1e-6} reaches
    # roughly 250x further in the same 50 steps - only checked loosely
    # (10x) here, since the exact factor is not itself the point.
    assert reweighted_final_p > unweighted_final_p * 10
