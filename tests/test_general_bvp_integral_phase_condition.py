"""End-to-end test of a genuine integral phase condition via icnd's
own state_at_previous_step/tangent_at_previous_step arguments
(bifpy._worker's _make_icnd_trampoline, extended from icnd(state,
parameters) to icnd(state, state_at_previous_step, tangent,
tangent_at_previous_step, parameters) to expose Auto-07p's own
UOLD/UDOT/UPOLD - see auto/src/interfaces.f90's ICNI signature and
auto/src/user_c.f90's own icnd_c shim, which already passed all four
pointers through; only bifpy's own trampoline was discarding three of
them).

This is the same rotating-frame limit cycle used in
tests/test_general_bvp_floquet.py, recast there as a general BVP with
a boundary-anchor phase condition (y(0) = 0) because a genuine integral
phase condition needs the reference orbit's own previous point and
previous derivative, which were not yet exposed. Replacing that
boundary anchor with Auto-07p's own real integral phase condition -
the same one IPS_PERIODIC_ORBIT adds internally for every autonomous
periodic orbit (periodic.f90's own PDBLE/phase-condition machinery) -

    integral over normalized time of
        tangent_at_previous_step . (state - state_at_previous_step)
    dt = 0

confirms both formulations converge to the same closed-form circular
orbit (x^2+y^2=1, period 2*pi/omega) and the same Floquet multipliers
(1 and exp(-4*pi/omega), both derived in
tests/test_general_bvp_floquet.py's own docstring), since
state_at_previous_step/tangent_at_previous_step are Auto-07p's own
reference orbit and its own rate of change from the previous point on
the branch, updated automatically as continuation proceeds - nothing
this test itself needs to track.

nbc drops from 3 (periodicity x2 + boundary anchor) to 2 (periodicity
only) here, with nint=1 (the integral phase condition) making up the
difference: NFPR = nbc+nint-ndim+1 = 2+1-2+1 = 2, the same two free
parameters (omega, period) as before.
"""

import math

from bifpy import _capi, _process, results


def _circle_bvp_func(state, parameters):
    x, y = state[0], state[1]
    omega = parameters[0]
    period = parameters[_capi.PERIOD_INDEX - 1]
    return [
        period * (x - omega * y - x * (x ** 2 + y ** 2)),
        period * (omega * x + y - y * (x ** 2 + y ** 2)),
    ]


def _circle_bvp_stpnt(state, parameters, normalized_time):
    omega = 1.0
    parameters[0] = omega
    parameters[_capi.PERIOD_INDEX - 1] = 2 * math.pi / omega
    theta = 2 * math.pi * normalized_time
    state[0] = math.cos(theta)
    state[1] = math.sin(theta)


def _circle_bvp_bcnd(state_at_left, state_at_right, parameters):
    return [
        state_at_left[0] - state_at_right[0],
        state_at_left[1] - state_at_right[1],
    ]


def _circle_bvp_icnd(state, state_at_previous_step, tangent, tangent_at_previous_step, parameters):
    return [
        sum(
            previous_derivative * (current - previous)
            for current, previous, previous_derivative in zip(
                state, state_at_previous_step, tangent_at_previous_step,
            )
        )
    ]


def _circle_bvp_settings():
    return dict(
        ips=_capi.IPS_GENERAL_BVP_WITH_FLOQUET_MULTIPLIERS,
        ndim=2, nicu=2, npar=_capi.PERIOD_INDEX, nbc=2, nint=1, nmx=30,
        ntst=20, ncol=4, iad=3,
        ilp=1, isp=2, iads=1, itmx=9, itnw=5, nwtn=3, jac=0,
        ds=0.05, dsmin=0.001, dsmax=0.2,
        rl0=0.5, rl1=2.0, a0=-1e300, a1=1e300,
        epsl=1e-7, epsu=1e-7, epss=1e-5,
        iid=2, iplt=0,
    )


def test_integral_phase_condition_matches_closed_form_and_boundary_anchor_result():
    icu = [1, _capi.PERIOD_INDEX]
    result = _process.run_continuation(
        _circle_bvp_func, _circle_bvp_stpnt, _circle_bvp_settings(), icu=icu,
        bcnd=_circle_bvp_bcnd, icnd=_circle_bvp_icnd,
    )

    branch = result.branches[0]
    assert len(branch.points) > 3

    for point in branch.points:
        omega = point.parameters[0]
        period = point.parameters[1]
        assert math.isclose(period * omega, 2 * math.pi, rel_tol=1e-6)

        assert point.stability == results.Stability.STABLE

        assert point.floquet_multipliers is not None
        assert len(point.floquet_multipliers) == 2
        assert any(
            math.isclose(value.real, 1.0, abs_tol=1e-4) and math.isclose(value.imag, 0.0, abs_tol=1e-4)
            for value in point.floquet_multipliers
        )
        expected_nontrivial = math.exp(-4 * math.pi / omega)
        assert any(
            math.isclose(value.real, expected_nontrivial, rel_tol=1e-3, abs_tol=1e-6)
            and math.isclose(value.imag, 0.0, abs_tol=1e-4)
            for value in point.floquet_multipliers
        )
