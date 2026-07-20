"""End-to-end test of a general boundary value problem
(IPS_GENERAL_BVP, IPS=4) using an integral constraint (icnd,
settings["nint"] > 0) - wired since general BVP first landed
(tests/test_general_bvp.py, Bratu's equation), but never previously
exercised end to end.

Loosely modeled on Auto-07p's own "lin" demo ("A Linear ODE Eigenvalue
Problem", manual section 15.4 - see demos/lin/lin.f90 in a local clone
of the upstream auto-07p repository, and doc/auto.tex's own
\\label{sec:Demos_lin}, both exact and unambiguous, unlike a PDF-
extracted copy of the rendered manual - a first attempt at this model
via PDF extraction silently dropped the minus sign from
u2' = -(p1*pi)^2 * u1, confirmed by checking both of those primary
sources directly rather than trusting the extraction), which
normalizes an eigenfunction's own L2-norm via an integral constraint.
Not a literal port of the full 3-run demo (which locates the
eigenvalue via bifurcation-detection and branch-switching from the
trivial solution, then normalizes the resulting eigenfunction) - this
keeps only the demo's own equations and its genuinely useful
structural idea (an L2-norm integral constraint pinning down an
eigenfunction's amplitude, continued as an ordinary free parameter),
starting directly from a good guess of the already-known first
eigenfunction via stpnt instead, since exercising icnd end to end for
the first time was the actual goal here, not reproducing
bifurcation-detection machinery general BVP already has via ilp/isp:

    u1' = u2
    u2' = -(p1*pi)^2 * u1

with boundary conditions u1(0) = 0, u1(1) = 0, and integral constraint

    integral from 0 to 1 of (u1(t)^2 - p2) dt = 0

(p2 is the L2-norm-squared of u1 over the domain - Auto-07p integrates
whatever icnd returns and drives the result to zero itself, so
subtracting p2 inside the integrand, rather than after, is what makes
this read as "the integral of u1^2, minus p2" once integrated, since
the domain has total measure 1).

At p1 = 1 exactly, u1 = C*sin(pi*t) satisfies both boundary conditions
for ANY amplitude C (sin(pi*0) = sin(pi*1) = 0) - a whole family of
solutions, not just one, so this problem is under-determined by the
boundary conditions alone. The integral constraint resolves this:
given a target L2-norm-squared p2, the amplitude is pinned down
exactly by integral(C^2*sin^2(pi*t))dt = C^2/2 = p2, i.e.
C = sqrt(2*p2) - a genuine closed form, checked below against
Auto-07p's own computed amplitude at several different values of p2
continued as a free parameter (icu's own primary entry), while p1
itself is independently predicted to stay exactly 1 throughout (the
underlying ODE is exactly linear, so no other real p1 lets Newton's
method reduce the residual - continuing p2 never needs to move p1 away
from the eigenvalue it started at).

A useful side effect of getting this test working: it empirically
resolves what bifpy._parsing reports as a general-BVP point's own
`state` field, left unconfirmed when general BVP first landed
(see docs/TODO.md). It is fort.7's own "MAX U(i)" column value for
each state component independently - the maximum of |U(i)| over the
whole mesh - not the state at any single physical point the way it is
for other problem types. Confirmed here directly: state[0] (max of
u1) matches sqrt(2*p2) exactly (u1's own peak, at t=0.5, equals its
amplitude C), and state[1] (max of u2 = C*p1*pi*cos(p1*pi*t)) matches
p1*pi*sqrt(2*p2) exactly (u2's own peak, at t=0, since
cos(p1*pi*0)=1).
"""

import math

from bifpy import _capi, _process, results


def _func(state, parameters):
    u1, u2 = state[0], state[1]
    p1 = parameters[0]
    return [u2, -((p1 * math.pi) ** 2) * u1]


def _stpnt(state, parameters, normalized_time):
    parameters[0] = 1.0
    parameters[1] = 0.5  # L2-norm-squared of sin(pi*t) over [0, 1]
    theta = math.pi * normalized_time
    state[0] = math.sin(theta)
    state[1] = math.pi * math.cos(theta)


def _bcnd(state_at_left, state_at_right, parameters):
    return [state_at_left[0], state_at_right[0]]


def _icnd(state, state_at_previous_step, tangent, tangent_at_previous_step, parameters):
    return [state[0] ** 2 - parameters[1]]


def _settings():
    return dict(
        ips=_capi.IPS_GENERAL_BVP,
        ndim=2, nicu=2, npar=2, nbc=2, nint=1, nmx=30,
        ntst=40, ncol=4, iad=3,
        ilp=1, isp=1, iads=1, itmx=9, itnw=5, nwtn=3, jac=0,
        ds=0.05, dsmin=0.001, dsmax=0.1,
        rl0=0.1, rl1=1.5, a0=-1e300, a1=1e300,
        epsl=1e-7, epsu=1e-7, epss=1e-5,
        iid=0, iplt=0,
    )


def test_integral_constraint_pins_the_eigenfunction_amplitude_to_the_closed_form():
    # icu=[2, 1]: p2 (the L2-norm target) is the primary continuation
    # parameter, swept over a range; p1 is the second free parameter,
    # needed to satisfy NFPR = nbc+nint-ndim+1 = 2+1-2+1 = 2, but
    # predicted to stay fixed at exactly 1 throughout (see this
    # module's own docstring for why)
    icu = [2, 1]
    result = _process.run_continuation(_func, _stpnt, _settings(), icu=icu, bcnd=_bcnd, icnd=_icnd)

    branch = result.branches[0]
    assert len(branch.points) > 10

    for point in branch.points:
        p2, p1 = point.parameters[0], point.parameters[1]
        assert math.isclose(p1, 1.0, abs_tol=1e-4)

        expected_amplitude = math.sqrt(2 * p2)
        assert math.isclose(point.state[0], expected_amplitude, rel_tol=1e-4)
        assert math.isclose(point.state[1], p1 * math.pi * expected_amplitude, rel_tol=1e-4)
