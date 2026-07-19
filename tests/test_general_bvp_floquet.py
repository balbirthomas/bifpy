"""End-to-end test of IPS_GENERAL_BVP_WITH_FLOQUET_MULTIPLIERS
(Auto-07p's IPS=7) - "a boundary value problem with computation of
Floquet multipliers", per the Auto-07p manual's own "Description of
AUTO-Constants" section 10.8.12.

Confirmed correct here: IPS=7 is dispatched through the exact same
AUTOBVP driver IPS_GENERAL_BVP uses (auto/src/toolboxbv.f90's own
comments say "Two-Parameter Continuation for IPS=4 or IPS=7" - it does
not branch on IPS at all for base continuation), and that driver
correctly continues a genuinely periodic problem recast as a general
BVP - checked against an exact closed-form relation, not just "it ran
without crashing" (see below).

NOT yet confirmed, and deliberately not asserted by this test - two
real, distinct gaps surfaced while building this test, both left as
open follow-up work (see docs/TODO.md):

  - Individual Floquet multiplier values are not exposed via fort.9
    for this problem type. Confirmed by reading the source, not
    assumed: the fort.9 "Multiplier" block bifpy._parsing parses is
    only ever written from auto/src/periodic.f90, reached only by
    AUTOPS (IPS_PERIODIC_ORBIT's own driver) - AUTOBVP never reaches
    it. A raw fort.9 dump from this exact model showed no such block,
    confirming this empirically as well.
  - This test's own general-BVP recast reports every point as
    UNSTABLE via point.stability, which disagrees with this orbit's
    own known stability (it is attracting - see the closed-form
    Floquet multipliers below, both with magnitude <= 1). The cause
    is not yet understood - a plausible suspect is this recast's own
    phase-fixing boundary condition (see below) affecting the
    extended BVP Jacobian's own eigenvalue count
    (auto/src/bvp.f90's NINS), which Auto-07p uses to set the +/-
    stability sign, but this has not been confirmed, only guessed at
    - not asserted here until it is understood.

The model is the same rotating-frame limit cycle already used and
independently verified in tests/test_diagnostic_data.py and
tests/test_periodic_orbit_continuation.py under its native
IPS_PERIODIC_ORBIT formulation:

    x' = x - omega*y - x*(x^2 + y^2)
    y' = omega*x + y - y*(x^2 + y^2)

whose circular orbit x^2 + y^2 = 1 has period 2*pi/omega and exactly
two Floquet multipliers: 1 (the trivial multiplier every autonomous
periodic orbit has along its own flow direction) and, derived here by
two independent methods that agree (not currently checked by this
test - see above - recorded for whoever picks up the stability-sign
investigation next):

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
this identical orbit - this boundary-anchor workaround is the prime
suspect for the stability-sign discrepancy noted above, since it is
not part of the orbit's own true linearization.
"""

import math

from bifpy import _capi, _process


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
        iid=0, iplt=0,
    )


def test_dispatch_correctly_continues_the_known_family():
    """The one thing this test confirms with real closed-form
    verification: IPS=7 dispatches through AUTOBVP correctly enough
    to continue this exact periodic family - every computed point's
    two free parameters (omega, period) must satisfy the model's own
    exact closed-form relation period*omega = 2*pi, not just "the run
    completed"."""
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
        assert math.isclose(period * omega, 2 * math.pi, rel_tol=1e-6)
