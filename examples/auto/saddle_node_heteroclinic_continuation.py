"""Continuing a heteroclinic connection into a saddle-node fixed point
of a scalar bistable travelling-wave equation - with bifpy's Auto
Python API (bifpy.auto).

This is a direct port of Auto-07p's own "fsh" demo (see
examples/auto/README.md for the full demo correspondence table) - same
model, boundary/integral conditions, and settings as the real demo's
own two-run script (fsh.f90/c.fsh/c.fsh.1-2/fsh.auto).

The model is the travelling-wave ODE of a scalar reaction-diffusion
equation with a saddle-node reaction term, u1'=u2, u2'=c*u2 -
u1*(1-u1) (c the wave speed, PAR(2)), rescaled by the orbit's own
fixed physical time PAR(11) onto the normalized domain [0, 1] as
always in this project's general-BVP ports. The fixed point at u1=1
is a saddle (eigenvalues +-something); the orbit's own right-hand
endpoint is anchored a fixed small distance PAR(4) away from that
saddle along its own stable eigenvector (PAR(13)/PAR(14), continued
alongside the orbit itself, as `boundary_conditions` below computes
directly from the model's own linearization) - the same "endpoint
pinned to a local linear approximation of a fixed point" technique
`lorenz_stable_manifold_continuation.py` already establishes, here
with only one endpoint pinned (this demo's own heteroclinic connection
leaves its other endpoint - "coming from" the saddle-node fixed point
at u1=0 - unconstrained by any explicit boundary condition; the
domain's own two remaining degrees of freedom are absorbed by the
free parameters PAR(11)-PAR(14) instead).

Run 1 (`icu=[11, 12, 13, 14]`) continues this orbit family directly in
its own physical time PAR(11), recording eight user output points.
Run 2 restarts from the *fourth* of those (Auto-07p's own
`r1('UZ4')` - matching the real demo's own `fsh.auto` script; unlike
`lorenz_stable_manifold_continuation.py`'s own `r0('UZ2')`, this
demo's branch never revisits its own starting point as a UZ-type
point, so `UZ4` here is bifpy's fifth labeled point, not a
one-off exception - see the module's own docstring there for the
general rule and `uz_points_1[3]` below) and continues instead in the
wave speed PAR(2) itself (`icu` genuinely widened from four to five
free parameters, adding an integral constraint - see
`integral_constraint` below - the same `icu`-widening technique
`linear_ode_eigenvalue_continuation.py` already establishes) until the
wave speed reaches 0.

Every value below matches the real installed Auto-07p (the auto-07p
Debian package) running fsh.auto unmodified, digit for digit.

Ends by plotting two panels with bifpy.diagrams.bifurcation_diagram:
each run's own first icu entry against the solution measure (IPLT=-1
in both c.fsh.1/c.fsh.2 - the minimum of u1, not the standard L2-norm;
see periodically_forced_fitzhugh_nagumo_continuation.py's own
docstring for the general IPLT convention). fsh ships no plaut04.rc of
its own - this matches abc's own axis choice (a plain 2D bifurcation
diagram, first icu entry against the solution measure), the same
default this directory already uses whenever a real demo has no view
of its own to match; fsh.auto saves each of its own two runs to its
own separate file ('0' and 'fsh'), matching this plot's own two
panels. Uses coloring="type" rather than stability - IPS_GENERAL_BVP
has no evaluated stability, matching
bratu_equation_fold_continuation.py's own reasoning.

Run this example with:

    source .venv/bin/activate
    python examples/auto/saddle_node_heteroclinic_continuation.py
"""

import math

import matplotlib.pyplot as plt

from bifpy import auto, diagrams


def field_and_jacobian(state, parameters):
    """The travelling-wave ODE's own right-hand side and Jacobian,
    both needed directly by `boundary_conditions` and
    `integral_constraint` below (Auto-07p's own man demo's own FFFF,
    shared by FUNC/BCND/ICND the same way).
    """
    wave_speed = parameters[1]
    u1, u2 = state[0], state[1]
    field = [u2, wave_speed * u2 - u1 * (1 - u1)]
    jacobian = [[0.0, 1.0], [-1 + 2 * u1, wave_speed]]
    return field, jacobian


def saddle_node_wave(state, parameters):
    """The travelling-wave ODE itself, rescaled by the orbit's own
    fixed physical time PAR(11) - matching Auto-07p's own fsh demo's
    own FUNC.
    """
    field, _ = field_and_jacobian(state, parameters)
    time = parameters[10]
    return [time * field[0], time * field[1]]


def starting_point(state, parameters, normalized_time):
    """Sets bifpy's starting point: wave speed 11, physical time
    0.01, a small perturbation PAR(4)=0.001 along the saddle's own
    stable eigenvector (PAR(12)-PAR(14), computed directly from the
    wave speed) - matching Auto-07p's own fsh demo's own STPNT
    exactly.
    """
    time = 0.01
    wave_speed = 11.0
    perturbation = 0.001
    eigenvalue_gap = math.sqrt(wave_speed ** 2 + 4)
    parameters[1] = wave_speed
    parameters[3] = perturbation
    parameters[10] = time
    eigenvalue = (wave_speed - eigenvalue_gap) / 2
    parameters[11] = eigenvalue
    eigenvector = [1.0 / math.sqrt(1 + eigenvalue ** 2), eigenvalue / math.sqrt(1 + eigenvalue ** 2)]
    parameters[12], parameters[13] = eigenvector
    state[0] = 1 - perturbation * eigenvector[0]
    state[1] = -perturbation * eigenvector[1]


def boundary_conditions(state_at_left, state_at_right, parameters):
    """Pins the orbit's own right-hand endpoint a fixed distance
    PAR(4) from the saddle fixed point at u1=1, along an eigenvector
    (PAR(13)/PAR(14)) itself continued alongside the orbit - matching
    Auto-07p's own fsh demo's own BCND exactly. `state_at_left` is
    unused: this demo's own heteroclinic connection leaves that
    endpoint unconstrained, see the module's own docstring.
    """
    perturbation, eigenvalue, v1, v2 = parameters[3], parameters[11], parameters[12], parameters[13]
    target = [
        state_at_right[0] + perturbation * v1,
        state_at_right[1] + perturbation * v2,
    ]
    field, jacobian = field_and_jacobian(target, parameters)
    return [
        jacobian[0][0] * v1 + jacobian[0][1] * v2 - eigenvalue * v1,
        jacobian[1][0] * v1 + jacobian[1][1] * v2 - eigenvalue * v2,
        v1 ** 2 + v2 ** 2 - 1,
        field[0],
        field[1],
    ]


def integral_constraint(state, state_at_previous_step, tangent, tangent_at_previous_step, parameters):
    """An orthogonality-like condition on the vector field's own rate
    of change along the branch, needed once PAR(2) (the wave speed)
    is continued directly in Run 2 - matching Auto-07p's own fsh
    demo's own ICND exactly (its own UOLD is `state_at_previous_step`
    here, the previous continuation step's own converged solution at
    this same mesh point, not a mesh-previous point).
    """
    field, jacobian = field_and_jacobian(state, parameters)
    previous_field, _ = field_and_jacobian(state_at_previous_step, parameters)
    return [
        (field[0] - previous_field[0]) * (jacobian[0][0] * field[0] + jacobian[0][1] * field[1])
        + (field[1] - previous_field[1]) * (jacobian[1][0] * field[0] + jacobian[1][1] * field[1])
    ]


def print_points(points, names):
    for point in points:
        if point.point_type.name == "REGULAR":
            continue
        parameter_values = "  ".join(f"{name}={point.parameters[name]:12.6f}" for name in names)
        print(f"  {point.point_type.name:<21}  label={point.label:<3}  {parameter_values}")


def main():
    print("Run 1: continuing the orbit's own physical time...")
    icu_1 = [11, 12, 13, 14]
    settings_1 = dict(
        ips=auto.IPS_GENERAL_BVP, ndim=2, npar=14,
        nbc=5,                     # the right-hand endpoint only, see boundary_conditions
        nint=0,                    # no integral constraint yet - see Run 2
        ntst=25, ncol=4, iad=3, isp=0, isw=1, mxbf=8, iid=2,
        itmx=10, itnw=7, nwtn=3, jac=0,
        ds=0.5, dsmin=0.01, dsmax=50.0, iads=1,
        epsl=1e-7, epsu=1e-7, epss=1e-5, iplt=-1,
        nmx=200, npr=200,
    )
    result_1 = auto.run(
        saddle_node_wave, starting_point, settings_1, icu=icu_1,
        bcnd=boundary_conditions,
        uzr={2: [1.0, 2.0, 3.0, 5.0, 10.0], 11: [10.0, 50.0, 100.0]}, uzstop={11: 200.0},
    )
    print_points(result_1.branches[0].points, ["PAR(11)"])

    print("\nRun 2: continuing the wave speed itself...")
    # The real demo's own r1('UZ4') - the *fourth* of Run 1's own UZR
    # targets for PAR(11) (10, 50, 100, then the UZSTOP bound 200
    # itself, also recorded as a UZ-type point) - see the module's own
    # docstring for why this demo's UZ-counting needs no offset.
    uz_points_1 = [p for p in result_1.branches[0].points if p.point_type == auto.PointType.USER_SPECIFIED_VALUE]
    restart_point = uz_points_1[3]
    print(f"  -> restarting run 2 from the PAR(11)={restart_point.parameters['PAR(11)']:.1f} orbit above\n")

    icu_2 = [2, 11, 12, 13, 14]
    settings_2 = dict(
        settings_1, nint=1, ds=-0.5, a0=-0.1,
    )
    result_2 = auto.restart(
        saddle_node_wave, settings_2, icu=icu_2, restart_point=restart_point, isw=1,
        bcnd=boundary_conditions, icnd=integral_constraint,
        uzr={2: [1.0, 2.0, 3.0, 5.0, 10.0]}, uzstop={2: 0.0},
    )
    print_points(result_2.branches[0].points, ["PAR(2)", "PAR(11)"])

    fig, (left_axes, right_axes) = plt.subplots(1, 2, figsize=(14, 7))
    diagrams.bifurcation_diagram(result_1, x=0, y="solution_measure", ax=left_axes)
    left_axes.set_xlabel("PAR(11) (physical time)")
    left_axes.set_ylabel("min(u1) (solution measure)")
    left_axes.set_title("Run 1: continuing the physical time")

    diagrams.bifurcation_diagram(result_2, x=0, y="solution_measure", ax=right_axes)
    right_axes.set_xlabel("PAR(2) (wave speed)")
    right_axes.set_ylabel("min(u1) (solution measure)")
    right_axes.set_title("Run 2: continuing the wave speed")

    fig.suptitle("fsh: saddle-node heteroclinic connection")
    plt.show()


if __name__ == "__main__":
    main()
