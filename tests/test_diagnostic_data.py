"""End-to-end test of Auto-07p's fort.9 diagnostic data (eigenvalues
for equilibria, Floquet multipliers for periodic orbits), exposed via
the settings["iid"] AUTO-constant and
bifpy.results.SolutionPoint.eigenvalues/.floquet_multipliers.

Two models, each with an exactly known closed form for this data:

- The supercritical Hopf normal form (the same model
  tests/test_equilibrium_continuation.py uses):

      x' = p*x - y - x*(x^2 + y^2)
      y' = x + p*y - y*(x^2 + y^2)

  Linearizing at the origin gives eigenvalues exactly p +/- i, for
  every p.

- A rotating-frame limit cycle (the same model
  tests/test_periodic_orbit_continuation.py uses):

      x' = x - omega*y - x*(x^2 + y^2)
      y' = omega*x + y - y*(x^2 + y^2)

  whose circular orbit x^2 + y^2 = 1 always has one Floquet multiplier
  exactly 1 (the trivial multiplier every periodic orbit has, along
  its own flow direction) and one strictly inside the unit circle
  (this orbit is stable, attracting nearby trajectories).

fort.9 is Auto-07p's own diagnostic output file, written only when
settings["iid"] is at least 1 - unlike fort.7/fort.8, it holds this
data for *every* computed point, not just labeled ones, which both
tests below check explicitly.
"""

import math

from bifpy import _capi, _process, results


def _hopf_normal_form_func(state, parameters):
    x, y = state[0], state[1]
    p = parameters[0]
    return [
        p * x - y - x * (x ** 2 + y ** 2),
        x + p * y - y * (x ** 2 + y ** 2),
    ]


def _hopf_normal_form_stpnt(state, parameters, normalized_time):
    state[0] = 0.0
    state[1] = 0.0
    parameters[0] = -1.0


def _hopf_normal_form_settings(iid):
    return dict(
        ips=_capi.IPS_EQUILIBRIUM,
        ndim=2, nicu=1, npar=1, nmx=20,
        ntst=20, ncol=4, iad=3,
        ilp=1, isp=2, iads=1, itmx=9, itnw=5, nwtn=3, jac=0,
        ds=0.1, dsmin=0.001, dsmax=0.3,
        rl0=-1.0, rl1=1.0, a0=-1e300, a1=1e300,
        epsl=1e-7, epsu=1e-7, epss=1e-5,
        iid=iid, iplt=0,
    )


def test_eigenvalues_populated_for_every_point_when_iid_is_set():
    result = _process.run_continuation(
        _hopf_normal_form_func, _hopf_normal_form_stpnt, _hopf_normal_form_settings(iid=2), icu=[1],
    )

    branch = result.branches[0]
    assert len(branch.points) > 5

    for point in branch.points:
        p = point.parameters[0]
        assert point.eigenvalues is not None
        assert point.floquet_multipliers is None  # not a periodic orbit
        assert len(point.eigenvalues) == 2
        predicted = {complex(p, 1.0), complex(p, -1.0)}
        actual = set(point.eigenvalues)
        assert len(actual) == 2
        for value in actual:
            assert any(
                math.isclose(value.real, expected.real, abs_tol=1e-4)
                and math.isclose(value.imag, expected.imag, abs_tol=1e-4)
                for expected in predicted
            )
        # eigenvalues directly explain stability - the sign of every
        # eigenvalue's real part must agree with it, away from the
        # Hopf bifurcation itself (p = 0), where the real part is only
        # ever numerically close to zero, not exactly on one side
        if p < -1e-4:
            assert point.stability == results.Stability.STABLE
        elif p > 1e-4:
            assert point.stability == results.Stability.UNSTABLE


def test_eigenvalues_absent_when_iid_left_at_default():
    result = _process.run_continuation(
        _hopf_normal_form_func, _hopf_normal_form_stpnt, _hopf_normal_form_settings(iid=0), icu=[1],
    )
    for point in result.branches[0].points:
        assert point.eigenvalues is None


def _circle_func(state, parameters):
    x, y = state[0], state[1]
    omega = parameters[0]
    return [
        x - omega * y - x * (x ** 2 + y ** 2),
        omega * x + y - y * (x ** 2 + y ** 2),
    ]


def _circle_stpnt(state, parameters, normalized_time):
    parameters[0] = 1.0
    parameters[_capi.PERIOD_PARAMETER_INDEX_1_BASED - 1] = 2 * math.pi
    state[0] = math.cos(2 * math.pi * normalized_time)
    state[1] = math.sin(2 * math.pi * normalized_time)


def test_floquet_multipliers_populated_for_every_point():
    settings = dict(
        ips=_capi.IPS_PERIODIC_ORBIT,
        ndim=2, nicu=2, npar=1, nmx=10,
        ntst=20, ncol=4, iad=3,
        ilp=1, isp=2, iads=1, itmx=9, itnw=5, nwtn=3, jac=0,
        ds=0.1, dsmin=0.001, dsmax=0.5,
        rl0=0.1, rl1=5.0, a0=-1e300, a1=1e300,
        epsl=1e-7, epsu=1e-7, epss=1e-5,
        iid=2, iplt=0,
    )
    icu = [1, _capi.PERIOD_PARAMETER_INDEX_1_BASED]
    result = _process.run_continuation(_circle_func, _circle_stpnt, settings, icu=icu)

    branch = result.branches[0]
    assert len(branch.points) > 3

    for point in branch.points:
        assert point.floquet_multipliers is not None
        assert point.eigenvalues is None  # not an equilibrium
        assert len(point.floquet_multipliers) == 2
        # every periodic orbit has a trivial multiplier of exactly 1,
        # along its own flow direction
        assert any(
            math.isclose(value.real, 1.0, abs_tol=1e-4) and math.isclose(value.imag, 0.0, abs_tol=1e-4)
            for value in point.floquet_multipliers
        )
        # this orbit is stable - every multiplier has absolute value
        # at most 1
        assert all(abs(value) <= 1.0 + 1e-6 for value in point.floquet_multipliers)
        assert point.stability == results.Stability.STABLE
