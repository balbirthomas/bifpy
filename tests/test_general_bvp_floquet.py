"""End-to-end test of IPS_GENERAL_BVP_WITH_FLOQUET_MULTIPLIERS
(Auto-07p's IPS=7) - "a boundary value problem with computation of
Floquet multipliers", per the Auto-07p manual's own "Description of
AUTO-Constants" section 10.8.12.

This did not work out of the box, and the first fix attempted was
wrong: it looked like AUTOBVP (auto/src/toolboxbv.f90, IPS_GENERAL_BVP's
own driver) never called into the Floquet-computing code periodic.f90's
own driver (AUTOPS) uses, and a local patch (auto/patches/toolboxbv.f90.patch)
added a new subroutine there to compute them independently. That patch
has been reverted. The actual cause, found by tracing Auto-07p's own
real dispatch (auto/src/main.f90) rather than continuing to reason
from AUTOBVP alone: for ordinary continuation, real Auto-07p never
reaches AUTOBVP for IPS=7 at all - "IF(IPS==2.OR.(IPS==7.AND.ABS(ISW)<=1))
THEN CALL AUTOPS(...) ELSE CALL AUTOBVP(...)" routes IPS=7 through
AUTOPS, the exact same driver IPS_PERIODIC_ORBIT uses, which already
has full, correct Floquet-multiplier handling built in for IPS=7 (its
own "IF(IPS/=7)" branches throughout periodic.f90). bifpy's own
dispatch layer (auto/capi/bifpy_capi.f90) simply never called AUTOPS
for IPS=7 - a bifpy dispatch bug, not an Auto-07p gap. Fixed by
correcting that dispatch to mirror main.f90 exactly, with zero changes
to any vendored Auto-07p source - confirmed both by reading the
source and by cross-checking against the real installed Auto-07p
(the auto-07p Debian package), which reproduces the exact same
Floquet-multiplier values for an equivalent minimal demo, run
completely independently of bifpy. See docs/TODO.md for the full
investigation, including the earlier, wrong diagnosis.

The model is the same rotating-frame limit cycle already used and
independently verified in tests/test_diagnostic_data.py and
tests/test_periodic_orbit_continuation.py under its native
IPS_PERIODIC_ORBIT formulation:

    x' = x - omega*y - x*(x^2 + y^2)
    y' = omega*x + y - y*(x^2 + y^2)

whose circular orbit x^2 + y^2 = 1 has period 2*pi/omega, is stable
(attracting), and has exactly two Floquet multipliers: 1 (the trivial
multiplier every autonomous periodic orbit has along its own flow
direction) and, derived here by two independent methods that agree:

  - Linearizing the radial dynamics r' = r*(1 - r^2) around r=1 gives
    dr/dt = -2*(r-1) to first order, so a radial perturbation decays
    as exp(-2*t); over one period T = 2*pi/omega this gives a
    multiplier of exp(-2*T) = exp(-4*pi/omega).
  - The Jacobian's own trace, evaluated anywhere on the unit circle,
    is exactly -2 (constant): d/dx[x-omega*y-x^3-x*y^2] +
    d/dy[omega*x+y-x^2*y-y^3] = (1-3x^2-y^2) + (1-x^2-3y^2) =
    2-4*(x^2+y^2) = -2 there. Liouville's formula says the product of
    both Floquet multipliers is exp(integral of the trace over one
    period) = exp(-2*T); dividing out the trivial multiplier (1)
    gives the same exp(-2*T) = exp(-4*pi/omega) for the other one.

This is recast here as a general BVP (bcnd, rather than
IPS_PERIODIC_ORBIT's own automatic periodicity+phase handling) by
rescaling time so Auto-07p's normalized_time in [0, 1] sweeps exactly
one period: state's own ODEs are multiplied through by the period T
(itself a second free parameter, alongside omega), which is stored at
PAR(11) (bifpy._capi.PERIOD_INDEX) to match the Auto-07p manual's own
advisory reservation of that slot for IPS=2/7/12 alike. A general BVP
recast of an autonomous periodic orbit is structurally under-determined
without a phase condition (translation invariance in time makes the
periodicity-only linearization singular) - Auto-07p's own native
IPS_PERIODIC_ORBIT machinery adds an integral phase condition
internally, but bifpy's own icnd trampoline (bifpy._worker) does not
yet expose the reference orbit data (upold/udot) a general integral
phase condition needs (a separate, deferred piece of follow-up work -
see docs/TODO.md). Fixed here instead with a third boundary residual
anchoring the phase directly (y(0) = 0, valid since the exact
solution's own phase is known exactly from stpnt) - nbc=3, nint=0,
giving the same NFPR = nbc+nint-ndim+1 = 2 free parameters
IPS_PERIODIC_ORBIT's own icu=[omega, PERIOD_INDEX] already needs for
this identical orbit. This boundary-anchor workaround was originally
suspected of causing a stability-sign discrepancy, but that turned out
to be the wrong-driver dispatch bug described above instead - this
workaround is confirmed correct (both stability and the individual
multiplier values now match the closed form below), just still not a
general substitute for a genuine integral phase condition a less
symmetric model might need.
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
        state_at_left[1],  # phase anchor: y(0) = 0, matching stpnt's own theta=0 point
    ]


def _circle_bvp_settings():
    return dict(
        ips=_capi.IPS_GENERAL_BVP_WITH_FLOQUET_MULTIPLIERS,
        ndim=2, nicu=2, npar=_capi.PERIOD_INDEX, nbc=3, nint=0, nmx=30,
        ntst=20, ncol=4, iad=3,
        ilp=1, isp=2, iads=1, itmx=9, itnw=5, nwtn=3, jac=0,
        ds=0.05, dsmin=0.001, dsmax=0.2,
        rl0=0.5, rl1=2.0, a0=-1e300, a1=1e300,
        epsl=1e-7, epsu=1e-7, epss=1e-5,
        iid=2, iplt=0,
    )


def test_floquet_multipliers_and_stability_match_closed_form_for_general_bvp_recast():
    icu = [1, _capi.PERIOD_INDEX]
    result = _process.run_continuation(
        _circle_bvp_func, _circle_bvp_stpnt, _circle_bvp_settings(), icu=icu, bcnd=_circle_bvp_bcnd,
    )

    branch = result.branches[0]
    assert len(branch.points) > 3

    for point in branch.points:
        # point.parameters has one entry per icu entry, in icu's own
        # order (icu=[1, PERIOD_INDEX] above) - not one entry per PAR
        # slot the way point.all_parameters would be (not populated
        # for a general BVP - see all_parameters's own docstring).
        omega = point.parameters[0]
        period = point.parameters[1]
        # the general-BVP recast's own free parameters must still lie
        # exactly on the same T*omega = 2*pi relation the native
        # IPS_PERIODIC_ORBIT formulation gets automatically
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
