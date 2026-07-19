"""End-to-end test of the equilibrium continuation path: following a
family of steady states of a system of ODEs as a parameter varies,
with Auto-07p evaluating the stability of each one from the
eigenvalues of the system's Jacobian, and detecting a Hopf
bifurcation - the point where a steady state's stability changes and
a family of periodic oscillations branches off from it.

The model is the textbook supercritical Hopf normal form:

    x' = p*x - y - x*(x^2 + y^2)
    y' = x + p*y - y*(x^2 + y^2)

The origin (x, y) = (0, 0) is an equilibrium for every value of p (the
right-hand side is exactly (0, 0) there regardless of p). Linearizing
the system at the origin gives the Jacobian [[p, -1], [1, p]], whose
eigenvalues are exactly p +/- i - so the origin is stable for p < 0,
unstable for p > 0, with a Hopf bifurcation at exactly p = 0. bifpy is
never told any of this; it only ever sees func and stpnt, so
recovering the exact bifurcation location and the exact stability
transition numerically is a genuine check of the whole path, not just
that nothing crashes.
"""

import math

from bifpy import _capi, _process, results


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


def _default_settings():
    """A reasonable set of Auto-07p settings for this test, following
    Auto-07p's own front end's defaults wherever this test does not
    need to override one - see fortran/capi/bifpy_capi.f90 for what
    each field means.
    """
    return dict(
        ips=_capi.IPS_EQUILIBRIUM,
        ndim=2, nicu=1, npar=1, nmx=50,
        ntst=20, ncol=4, iad=3,
        ilp=1, isp=2, iads=1, itmx=9, itnw=5, nwtn=3, jac=0,
        ds=0.1, dsmin=0.001, dsmax=0.3,
        rl0=-1.0, rl1=1.0, a0=-1e300, a1=1e300,
        epsl=1e-7, epsu=1e-7, epss=1e-5,
    )


def test_hopf_bifurcation_detected_with_correct_stability():
    result = _process.run_continuation(_func, _stpnt, _default_settings(), icu=[1])

    assert len(result.branches) == 1
    branch = result.branches[0]
    assert len(branch.points) > 5

    # the origin is an equilibrium for every p - bifpy should track it
    # exactly, never drifting away to some other nearby solution.
    for point in branch.points:
        assert math.isclose(point.state[0], 0.0, abs_tol=1e-6)
        assert math.isclose(point.state[1], 0.0, abs_tol=1e-6)

    hopf_points = [p for p in branch.points if p.point_type == results.PointType.HOPF_BIFURCATION]
    assert len(hopf_points) == 1
    hopf_point = hopf_points[0]
    assert math.isclose(hopf_point.parameters[0], 0.0, abs_tol=1e-5)
    assert hopf_point.is_labeled
    assert hopf_point.point_type_code == 3

    # stability must flip exactly at p = 0, matching the eigenvalues
    # p +/- i computed by hand in this module's docstring.
    for point in branch.points:
        p = point.parameters[0]
        if p < -1e-5:
            assert point.stability == results.Stability.STABLE
        elif p > 1e-5:
            assert point.stability == results.Stability.UNSTABLE

    # branch_number and point_number must be plain positive numbers -
    # see the "Note on Auto-07p's own sign convention" paragraphs on
    # bifpy.results.SolutionPoint for why this needs its own check:
    # Auto-07p itself writes both of these signed, for reasons
    # unrelated to the value of either number.
    assert branch.branch_number > 0
    for point in branch.points:
        assert point.point_number > 0


def test_algebraic_system_never_evaluates_stability():
    """A quick cross-check that bifpy.results.Stability.NOT_EVALUATED
    is reported correctly for a problem type that has no associated
    notion of stability at all - see bifpy.results.Stability.
    """
    def func(state, parameters):
        return [state[0] ** 2 - parameters[0]]

    def stpnt(state, parameters, normalized_time):
        state[0] = 1.0
        parameters[0] = 1.0

    settings = dict(
        ips=_capi.IPS_ALGEBRAIC_SYSTEM,
        ndim=1, nicu=1, npar=1, nmx=20,
        ntst=20, ncol=4, iad=3,
        ilp=1, isp=2, iads=1, itmx=9, itnw=5, nwtn=3, jac=0,
        ds=0.1, dsmin=0.001, dsmax=0.5,
        rl0=0.0, rl1=10.0, a0=-1e300, a1=1e300,
        epsl=1e-7, epsu=1e-7, epss=1e-5,
    )
    result = _process.run_continuation(func, stpnt, settings, icu=[1])

    for point in result.branches[0].points:
        assert point.stability == results.Stability.NOT_EVALUATED
