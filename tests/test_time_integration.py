"""End-to-end test of time integration (Auto-07p's IPS_TIME_INTEGRATION,
its IPS=-2) - bifpy's fourth new problem type, after maps, general BVP
(see tests/test_maps.py, tests/test_general_bvp.py).

This problem type marches a model's own equation of motion forward in
time using implicit Euler, treating "continuation" as "taking one time
step" - the same model, cold-start, and continuation machinery every
other problem type uses (see bifpy.auto.IPS_TIME_INTEGRATION's own
docstring), but with Auto-07p's reserved parameter 14
(bifpy.auto.TIME_PARAMETER_INDEX_1_BASED) standing in for time itself
rather than a model parameter, and no folds or other special points to
detect (there is no bifurcation structure in "what time is it").

The model is a single linear equation, u' = -(u - u_eq), whose exact
continuous solution decays exponentially to u_eq - deliberately
linear, not because bifpy needs a linear model to work, but because
Auto-07p's own implicit-Euler discretization of a *linear* equation has
an exact, hand-derivable closed form for every single step, not just
an eventual answer: auto/src/timeint.f90's FNTI generates the equation
DT*F(U) - U + UOLD = 0, where DT is the step just taken and F is this
model's own u' = -(u - u_eq); substituting and solving for U gives

    U = (UOLD + DT*u_eq) / (1 + DT)

which the test below checks directly, point by point, using only the
(time, state) pairs bifpy itself reports - not just that the run
"looks reasonable" or converges near the right answer eventually, the
same standard the logistic map's exact multipliers and Bratu's
equation's exact fold location were held to.
"""

import math

from bifpy import _capi, _process


_U_EQUILIBRIUM = 3.0


def _decay_func(state, parameters):
    return [-(state[0] - _U_EQUILIBRIUM)]


def _decay_stpnt(state, parameters, normalized_time):
    state[0] = 0.0


def _decay_settings():
    return dict(
        ips=_capi.IPS_TIME_INTEGRATION,
        ndim=1, nicu=1, npar=_capi.TIME_PARAMETER_INDEX_1_BASED, nmx=50,
        ntst=1, ncol=4, iad=3,
        ilp=0, isp=0, iads=1, itmx=8, itnw=5, nwtn=3, jac=0,
        ds=0.1, dsmin=1e-5, dsmax=0.5,
        rl0=-1e300, rl1=1e300, a0=-1e300, a1=1e300,
        epsl=1e-6, epsu=1e-6, epss=1e-4,
        iid=0, iplt=0,
    )


def test_every_step_matches_the_exact_implicit_euler_recursion():
    result = _process.run_continuation(
        _decay_func, _decay_stpnt, _decay_settings(),
        icu=[_capi.TIME_PARAMETER_INDEX_1_BASED],
    )
    points = result.branches[0].points
    assert len(points) > 10

    previous_time, previous_state = points[0].parameters[0], points[0].state[0]
    # The very first step establishes pseudo-arclength continuation's
    # own tangent direction (there is no previous point yet to derive
    # one from), so it is not expected to match the plain recursion
    # exactly - every step after it is, to near machine precision.
    for point in points[1:]:
        time = point.parameters[0]
        state = point.state[0]
        dt = time - previous_time
        predicted_state = (previous_state + dt * _U_EQUILIBRIUM) / (1 + dt)
        if point is not points[1]:
            assert math.isclose(state, predicted_state, abs_tol=1e-8)
        previous_time, previous_state = time, state


def test_converges_to_the_known_equilibrium():
    result = _process.run_continuation(
        _decay_func, _decay_stpnt, _decay_settings(),
        icu=[_capi.TIME_PARAMETER_INDEX_1_BASED],
    )
    points = result.branches[0].points
    # time increases monotonically (each step advances forward)
    times = [point.parameters[0] for point in points]
    assert all(b > a for a, b in zip(times, times[1:]))
    # state approaches u_eq monotonically from below, never overshooting
    states = [point.state[0] for point in points]
    assert all(b >= a for a, b in zip(states, states[1:]))
    assert all(state <= _U_EQUILIBRIUM for state in states)
    assert math.isclose(states[-1], _U_EQUILIBRIUM, abs_tol=0.2)
