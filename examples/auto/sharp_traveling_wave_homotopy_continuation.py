"""Continuing a sharp travelling-wave connection between two saddle
fixed points through a homotopy in its own reaction-term coefficients
- with bifpy's Auto Python API (bifpy.auto).

This is a direct port of Auto-07p's own "stw" demo (see
examples/auto/README.md for the full demo correspondence table) - same
model, boundary/integral conditions, and settings as the real demo's
own single-run script (stw.f90/c.stw/stw.auto).

The model is a travelling-wave ODE, u1'=FA(u1,h)*u2, u2'=-c*u2 -
FB(u1,h)*u2^2 - FC(u1,h), whose three coefficients FA/FB/FC are
themselves linear in a homotopy parameter h (PAR(1)): at h=0 the
system has the same closed-form "exact solution" `starting_point`
below sets directly (a sharp front connecting u1=0 and u1=1); Run 1
(the only run) continues h from 0 towards 1, deforming the equation
itself while tracking the front's own two endpoints, each pinned a
small distance (PAR(12)/PAR(13)) from its own fixed point along a
locally-computed eigenvector (PAR(16)/PAR(17) at the left endpoint,
PAR(18)/PAR(19) at the right) - the same "endpoint pinned to a fixed
point's own eigenvector" technique
`saddle_node_heteroclinic_continuation.py` already establishes, here
at *both* ends rather than only one.

Every value below matches the real installed Auto-07p (the auto-07p
Debian package) running stw.auto unmodified, digit for digit.

Ends by plotting the branch with bifpy.diagrams.bifurcation_diagram:
the homotopy parameter h (icu[0], PAR(1)) against the solution measure.
stw ships no plaut04.rc of its own and its own stw.auto never calls
plot() either - this matches abc's own axis choice (a plain 2D
bifurcation diagram, first icu entry against the solution measure), the
same default this directory already uses whenever a real demo has no
view of its own to match. Uses coloring="type" rather than stability -
IPS_GENERAL_BVP has no evaluated stability, matching
bratu_equation_fold_continuation.py's own reasoning.

Run this example with:

    source .venv/bin/activate
    python examples/auto/sharp_traveling_wave_homotopy_continuation.py
"""

import math

import matplotlib.pyplot as plt

from bifpy import auto, diagrams


def field_and_jacobian(state, parameters):
    """The travelling-wave ODE's own right-hand side and Jacobian, its
    three coefficients FA/FB/FC themselves linear in the homotopy
    parameter PAR(1) - both needed directly by `boundary_conditions`
    and `integral_constraint` below, matching Auto-07p's own stw
    demo's own FFFF exactly (shared by FUNC/BCND/ICND the same way
    `saddle_node_heteroclinic_continuation.py`'s own
    `field_and_jacobian` is).
    """
    homotopy = parameters[0]
    u1, u2 = state[0], state[1]
    a0, a1 = 2.0, homotopy
    b0, b1, b2 = 2 * (1 - homotopy), homotopy, 0.0
    c1, c2 = 1.0, -1.0
    fa = a0 * u1 + a1 * u1 ** 2
    fb = b0 + b1 * u1 + b2 * u1 ** 2
    fc = c1 * u1 + c2 * u1 ** 2
    wave_speed = parameters[9]
    field = [fa * u2, -wave_speed * u2 - fb * u2 ** 2 - fc]
    dfa = a0 + 2 * a1 * u1
    dfb = b1 + 2 * b2 * u1
    dfc = c1 + 2 * c2 * u1
    jacobian = [
        [dfa * u2, fa],
        [-dfb * u2 ** 2 - dfc, -wave_speed - 2 * fb * u2],
    ]
    return field, jacobian


def sharp_traveling_wave(state, parameters):
    """The travelling-wave ODE itself, rescaled by the orbit's own
    fixed period PAR(11) - matching Auto-07p's own stw demo's own
    FUNC.
    """
    field, _ = field_and_jacobian(state, parameters)
    period = parameters[10]
    return [period * field[0], period * field[1]]


def starting_point(state, parameters, normalized_time):
    """Sets bifpy's starting point at the homotopy's own h=0 end,
    where the travelling-wave ODE has the closed-form sharp front
    U(1)=1/(1+E), U(2)=-0.5*E/(1+E) (E=exp(period*(t-0.5))) - matching
    Auto-07p's own stw demo's own STPNT exactly, including its own
    starting eigenvalues/eigenvectors (PAR(14)-PAR(19)) at each
    endpoint's own fixed point.
    """
    period = 100.0
    parameters[0] = 0.0
    parameters[9] = 1.0
    parameters[10] = period
    parameters[11] = 0.5 * math.sqrt(5.0) / (1 + math.exp(0.5 * period))
    parameters[12] = parameters[11]
    parameters[13] = 1.0
    parameters[14] = -1.0
    parameters[15] = 2 / math.sqrt(5.0)
    parameters[16] = 1 / math.sqrt(5.0)
    parameters[17] = 1.0
    parameters[18] = 0.0
    time_scaled = period * (normalized_time - 0.5)
    exponential = math.exp(time_scaled)
    state[0] = 1 / (1 + exponential)
    state[1] = -0.5 * exponential / (1 + exponential)


def boundary_conditions(state_at_left, state_at_right, parameters):
    """Pins each endpoint a fixed distance (PAR(12)/PAR(13)) from its
    own fixed point, along an eigenvector (PAR(16)/PAR(17) at the
    left, PAR(18)/PAR(19) at the right) itself continued alongside the
    orbit - matching Auto-07p's own stw demo's own BCND exactly.
    """
    left_radius, right_radius = parameters[11], parameters[12]
    left_eigenvalue, right_eigenvalue = parameters[13], parameters[14]
    left_eigenvector = [parameters[15], parameters[16]]
    right_eigenvector = [parameters[17], parameters[18]]
    left_target = [
        state_at_left[0] - left_radius * left_eigenvector[0],
        state_at_left[1] - left_radius * left_eigenvector[1],
    ]
    right_target = [
        state_at_right[0] - right_radius * right_eigenvector[0],
        state_at_right[1] - right_radius * right_eigenvector[1],
    ]
    left_field, left_jacobian = field_and_jacobian(left_target, parameters)
    right_field, right_jacobian = field_and_jacobian(right_target, parameters)
    return [
        left_jacobian[0][0] * left_eigenvector[0] + left_jacobian[0][1] * left_eigenvector[1]
        - left_eigenvalue * left_eigenvector[0],
        left_jacobian[1][0] * left_eigenvector[0] + left_jacobian[1][1] * left_eigenvector[1]
        - left_eigenvalue * left_eigenvector[1],
        right_jacobian[0][0] * right_eigenvector[0] + right_jacobian[0][1] * right_eigenvector[1]
        - right_eigenvalue * right_eigenvector[0],
        right_jacobian[1][0] * right_eigenvector[0] + right_jacobian[1][1] * right_eigenvector[1]
        - right_eigenvalue * right_eigenvector[1],
        left_eigenvector[0] ** 2 + left_eigenvector[1] ** 2 - 1,
        right_eigenvector[0] ** 2 + right_eigenvector[1] ** 2 - 1,
        left_field[0], left_field[1],
        right_field[0], right_field[1],
    ]


def integral_constraint(state, state_at_previous_step, tangent, tangent_at_previous_step, parameters):
    """An orthogonality-like condition on the vector field's own rate
    of change along the branch - matching Auto-07p's own stw demo's
    own ICND exactly (its own UOLD is `state_at_previous_step` here,
    the same technique
    `saddle_node_heteroclinic_continuation.py`'s own
    `integral_constraint` already establishes).
    """
    field, jacobian = field_and_jacobian(state, parameters)
    previous_field, _ = field_and_jacobian(state_at_previous_step, parameters)
    return [
        (field[0] - previous_field[0]) * (jacobian[0][0] * field[0] + jacobian[0][1] * field[1])
        + (field[1] - previous_field[1]) * (jacobian[1][0] * field[0] + jacobian[1][1] * field[1])
    ]


def print_points(points):
    names = ["PAR(10)", "PAR(12)", "PAR(13)", "PAR(14)", "PAR(15)", "PAR(16)"]
    for point in points:
        if point.point_type.name == "REGULAR":
            continue
        parameter_values = "  ".join(f"{name}={point.parameters[name]:12.6f}" for name in names)
        print(f"  {point.point_type.name:<21}  label={point.label:<3}  homotopy={point.parameters['PAR(1)']:8.6f}  {parameter_values}")


def main():
    icu = [1, 10, 12, 13, 14, 15, 16, 17, 18, 19]
    settings = dict(
        ips=auto.IPS_GENERAL_BVP, ndim=2, npar=19,
        nbc=10,                    # eigenvalue/eigenvector equations, normalization, and target at each of the two endpoints
        nint=1,                    # the phase condition, see integral_constraint
        ntst=25, ncol=4, iad=3,    # mesh discretization settings
        isp=1, isw=1, mxbf=10,     # inert for this problem type, kept for settings-fidelity with the real demo's own c.stw
        iads=1,                    # let Auto-07p adapt its step size automatically
        itmx=8, itnw=6, nwtn=3,    # Auto-07p's own Newton-iteration tuning constants
        jac=0,                     # let Auto-07p compute the equations' Jacobian itself
        ds=0.05, dsmin=0.001, dsmax=0.2,  # allowed range for the (adapted) step size
        epsl=1e-6, epsu=1e-6, epss=1e-4,  # convergence tolerances
        iid=2,                     # write regular diagnostic output to fort.9
        iplt=0,                    # report the L2-norm as the solution measure (Auto-07p's own default)
        nmx=20, npr=25,            # stop after at most 20 computed points; print every 25th
    )
    result = auto.run(
        sharp_traveling_wave, starting_point, settings, icu=icu,
        bcnd=boundary_conditions, icnd=integral_constraint,
        thl={11: 0.0}, uzr={1: 1.0},
    )
    print_points(result.branches[0].points)

    ax = diagrams.bifurcation_diagram(result, x=0, y="solution_measure")
    ax.set_xlabel("homotopy parameter h")
    ax.set_title("stw: sharp traveling wave, homotopy continuation")
    plt.show()


if __name__ == "__main__":
    main()
