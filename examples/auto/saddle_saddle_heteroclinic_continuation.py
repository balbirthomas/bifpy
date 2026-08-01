"""Continuing a heteroclinic connection between two saddle fixed
points of a cubic bistable ODE - with bifpy's Auto Python API
(bifpy.auto).

This is a direct port of Auto-07p's own "nag" demo (see
examples/auto/README.md for the full demo correspondence table) - same
model, boundary/integral conditions, and settings as the real demo's
own two-run script (nag.f90/c.nag/nag.auto).

The model is the travelling-wave ODE of a scalar cubic bistable
reaction u1'=u2, u2'=c*u2 - u1*(1-u1)*(u1-a) (c the wave speed
PAR(2), a the reaction's own middle root PAR(1)), rescaled by the
orbit's own fixed physical time PAR(11) onto the normalized domain
[0, 1] as always in this project's general-BVP ports. At a=0.5, c=0
this equation has a closed-form heteroclinic front between its two
saddle fixed points at u1=0 and u1=1 (the classical "Nagumo" front,
this demo's own namesake) - `starting_point` below sets it directly.
Each endpoint is then pinned a fixed small distance (PAR(3)/PAR(4))
from its own fixed point, along an eigenvector (PAR(7)/PAR(8) at the
left endpoint, PAR(9)/PAR(10) at the right) itself continued alongside
the orbit - the same "endpoint pinned to a fixed point's own
eigenvector" technique `sharp_traveling_wave_homotopy_continuation.py`
already establishes, here at *both* ends from the very first run
(unlike `saddle_node_heteroclinic_continuation.py`, where only one end
is pinned and the phase condition is added only in Run 2, both runs
below already carry all ten free parameters and the phase condition
from the start).

Both runs continue the same ten parameters (PAR(1)-PAR(10): the middle
root, wave speed, both endpoints' own distances, eigenvalues and
eigenvectors) in opposite directions from the same cold start - Run 2
is not a restart of Run 1, it is the same c.nag settings with `ds`
negated instead (matching the real demo's own `nag.auto`, whose
second `run()` call passes `e=pgm, c=pgm, DS='-'` again rather than
restarting from Run 1's own branch).

Every value below matches the real installed Auto-07p (the auto-07p
Debian package) running nag.auto unmodified, digit for digit - except
PAR(3)/PAR(4) (each endpoint's own pinning distance) at each run's
final, UZSTOP-bound point, where the real demo's own values are
already themselves near machine precision (of order 1e-11 to 1e-7,
essentially zero): the last several of their own digits differ, the
same kind of floating-point sensitivity already documented for other
ports in this directory near a genuinely near-degenerate point (see
e.g. `chemical_reaction_chain_limit_cycle_locus_continuation.py`'s own
docstring), not a bifpy defect.

Ends by plotting both runs together with bifpy.diagrams.bifurcation_diagram:
their own shared first two icu entries, a (the reaction's own middle
root) against c (the wave speed) - the front's own solution measure
(IPLT=0 in c.nag, the standard L2-norm) barely changes across either
run (this front's own overall shape is similar throughout), making it
a far less informative y-axis than this directory's usual "first icu
entry against the solution measure" default (see abc's own docstring)
would be here; a against c instead traces out the exact closed-form
relationship this module's own docstring already gives (c =
sqrt(2)*(0.5 - a)) directly. nag ships no plaut04.rc of its own;
nag.auto's own final save(r1+r2,pgm) combines both runs into one file,
unlike saddle_node_heteroclinic_continuation.py's own two separately-
saved runs, so both are overlaid on one shared set of axes here rather
than drawn as two panels. Uses coloring="type" rather than stability -
IPS_GENERAL_BVP has no evaluated stability, matching
bratu_equation_fold_continuation.py's own reasoning.

Run this example with:

    source .venv/bin/activate
    python examples/auto/saddle_saddle_heteroclinic_continuation.py
"""

import math

import matplotlib.pyplot as plt

from bifpy import auto, diagrams


def field_and_jacobian(state, parameters):
    """The cubic bistable ODE's own right-hand side and Jacobian, both
    needed directly by `boundary_conditions` and `integral_constraint`
    below (Auto-07p's own nag demo's own FFFF, shared by FUNC/BCND/ICND
    the same way `saddle_node_heteroclinic_continuation.py`'s own
    `field_and_jacobian` is).
    """
    middle_root, wave_speed = parameters[0], parameters[1]
    u1, u2 = state[0], state[1]
    field = [u2, wave_speed * u2 - u1 * (1 - u1) * (u1 - middle_root)]
    jacobian = [
        [0.0, 1.0],
        [
            -(1 - u1) * (u1 - middle_root) + u1 * (u1 - middle_root) - u1 * (1 - u1),
            wave_speed,
        ],
    ]
    return field, jacobian


def saddle_saddle_wave(state, parameters):
    """The cubic bistable travelling-wave ODE itself, rescaled by the
    orbit's own fixed physical time PAR(11) - matching Auto-07p's own
    nag demo's own FUNC.
    """
    field, _ = field_and_jacobian(state, parameters)
    time = parameters[10]
    return [time * field[0], time * field[1]]


def starting_point(state, parameters, normalized_time):
    """Sets bifpy's starting point at the closed-form Nagumo front
    (middle root a=0.5, wave speed c=0), each endpoint's own distance
    (PAR(3)/PAR(4)), eigenvalue (PAR(5)/PAR(6)) and eigenvector
    (PAR(7)/PAR(8) at the left, PAR(9)/PAR(10) at the right) all
    computed in closed form too - matching Auto-07p's own nag demo's
    own STPNT exactly (its own PAR(12), a +-1 direction sign used only
    while computing the other constants, needs no counterpart here:
    every value it participates in is set directly below instead of
    threaded through a stored parameter).
    """
    period = 100.0
    sign = 1.0
    r = 0.5 * math.sqrt(2.0)
    v1 = 1.0 / math.sqrt(1 + r ** 2)
    v2 = r / math.sqrt(1 + r ** 2)
    x = -0.5 * period
    e = math.exp(x / math.sqrt(2.0))
    u0 = e / (1 + e)
    v0 = (e / (1 + e) ** 2) / math.sqrt(2.0)
    eps = math.sqrt(u0 ** 2 + v0 ** 2)
    parameters[0] = 0.5
    parameters[1] = 0.0
    parameters[2] = eps
    parameters[3] = eps
    parameters[4] = r
    parameters[5] = -r
    parameters[6] = sign * v1
    parameters[7] = sign * v2
    parameters[8] = -sign * v1
    parameters[9] = sign * v2
    parameters[10] = period

    time_scaled = period * sign * (normalized_time - 0.5)
    exponential = math.exp(time_scaled / math.sqrt(2.0))
    state[0] = exponential / (1 + exponential)
    state[1] = sign * exponential / (1 + exponential) ** 2 / math.sqrt(2.0)


def boundary_conditions(state_at_left, state_at_right, parameters):
    """Pins each endpoint a fixed distance (PAR(3)/PAR(4)) from its own
    saddle fixed point, along an eigenvector (PAR(7)/PAR(8) at the
    left, PAR(9)/PAR(10) at the right) itself continued alongside the
    orbit - matching Auto-07p's own nag demo's own BCND exactly.
    """
    left_radius, right_radius = parameters[2], parameters[3]
    left_eigenvalue, right_eigenvalue = parameters[4], parameters[5]
    left_eigenvector = [parameters[6], parameters[7]]
    right_eigenvector = [parameters[8], parameters[9]]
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
    of change along the branch - matching Auto-07p's own nag demo's
    own ICND exactly (the same technique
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
    for point in points:
        if point.point_type.name == "REGULAR":
            continue
        a, wave_speed = point.parameters["PAR(1)"], point.parameters["PAR(2)"]
        print(f"  {point.point_type.name:<21}  label={point.label:<3}  a={a:10.6f}  c={wave_speed:12.6f}")


def main():
    icu = [1, 2, 3, 4, 5, 6, 7, 8, 9, 10]
    settings = dict(
        ips=auto.IPS_GENERAL_BVP, ndim=2, npar=12,
        nbc=10,                    # eigenvalue/eigenvector equations, normalization, and target at each of the two endpoints
        nint=1,                    # the phase condition, see integral_constraint
        ntst=25, ncol=4, iad=3,    # mesh discretization settings
        isp=0, isw=1, mxbf=8,
        iads=1,                    # let Auto-07p adapt its step size automatically
        itmx=8, itnw=7, nwtn=3,    # Auto-07p's own Newton-iteration tuning constants
        jac=0,                     # let Auto-07p compute the equations' Jacobian itself
        dsmin=0.001, dsmax=0.05,   # allowed range for the (adapted) step size
        epsl=1e-7, epsu=1e-7, epss=1e-4,  # convergence tolerances
        iid=2,                     # write regular diagnostic output to fort.9
        iplt=0,                    # report the L2-norm as the solution measure (Auto-07p's own default)
        nmx=100, npr=100,          # stop after at most 100 computed points; print every 100th
    )

    print("Run 1: continuing towards larger a...")
    result_1 = auto.run(
        saddle_saddle_wave, starting_point, dict(settings, ds=0.01), icu=icu,
        bcnd=boundary_conditions, icnd=integral_constraint,
        uzr={1: [0.25, 0.75]}, uzstop={1: [0.0, 1.0]},
    )
    print_points(result_1.branches[0].points)

    print("\nRun 2: continuing towards smaller a (a fresh cold start, ds reversed)...")
    result_2 = auto.run(
        saddle_saddle_wave, starting_point, dict(settings, ds=-0.01), icu=icu,
        bcnd=boundary_conditions, icnd=integral_constraint,
        uzr={1: [0.25, 0.75]}, uzstop={1: [0.0, 1.0]},
    )
    print_points(result_2.branches[0].points)

    ax = diagrams.bifurcation_diagram(result_1, x=0, y=1)
    diagrams.bifurcation_diagram(result_2, x=0, y=1, ax=ax, legend=False)
    ax.set_xlabel("a")
    ax.set_ylabel("c")
    ax.set_title("nag: saddle-saddle heteroclinic connection (Nagumo front)")
    plt.show()


if __name__ == "__main__":
    main()
