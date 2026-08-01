"""Marching Fisher's equation (a logistic reaction-diffusion PDE)
forward in time from a sine-shaped initial profile towards its own
stationary front, then continuing that stationary state directly in
the reaction rate - with bifpy's Auto Python API (bifpy.auto).

This is a direct port of Auto-07p's own "pd1" demo (see
examples/auto/README.md for the full demo correspondence table) - same
model and settings as the real demo's own two-run script
(pd1.f90/c.pd1.1-2/pd1.auto).

The model is Fisher's equation, u_t = D*u_xx + lambda*u*(1-u), on a
fixed domain of length PAR(11) (`bifpy.auto.PARABOLIC_DOMAIN_LENGTH_INDEX`),
with Dirichlet boundary conditions u = 0 at both ends. Run 1 marches
this forward in time (`IPS_PARABOLIC_TIME_EVOLUTION`, `icu=[auto.TIME_INDEX]`
- the same mechanism tests/test_parabolic_time_evolution.py's own
docstring already establishes) from an initial sine profile towards a
stationary front. Run 2 restarts from Run 1's own final point and
continues that stationary state directly (`IPS_PARABOLIC_STATIONARY_STATE`)
in the reaction rate itself (PAR(1)) - an ordinary branch extension
(`isw=1`, not a locus continuation: `auto/src/parabolic.f90`'s own
`AUTOPE`, `CASE(17)` - and its `CASE(14)`/`CASE(16)` siblings - all
call `AUTOBV` directly, bypassing the extended-system machinery a
general BVP's own fold/branch-point locus needs, matching
tests/test_parabolic_stationary_state_restart_continuation.py's own
docstring).

**A genuine Auto-07p behavior worth being explicit about, not a bifpy
quirk**: the real demo's own `c.pd1`/`c.pd1.1` set `NBC=0` for Run 1
(`IPS_PARABOLIC_TIME_EVOLUTION`) - but `AUTOPE` itself
(`auto/src/parabolic.f90`) unconditionally overwrites `AP%NBC` to the
model's own (doubled) state dimension for every one of `IPS`=14/16/17,
silently ignoring whatever the constants file says, and always calls
the user's own boundary-condition routine regardless. The real demo's
own `pd1.f90` therefore always uses its own Dirichlet `BCND`, for both
runs, even though its own `c.pd1` files claim no boundary conditions
are needed at all - this module's own `nbc`/`bcnd` below reflect
Auto-07p's real runtime behavior (matching the already-established
convention in tests/test_parabolic_time_evolution.py), not the
constants file's own (overridden, and so misleading) literal value.

Every value below matches the real installed Auto-07p (the auto-07p
Debian package) running pd1.auto unmodified, digit for digit.

Ends by plotting two panels with bifpy.diagrams.bifurcation_diagram:
each run's own free parameter (time, then the reaction rate) against
the solution measure (IPLT=0 in both c.pd1.1/c.pd1.2 - the standard
L2-norm). pd1 ships no plaut04.rc of its own - this matches fsh's own
axis choice (each run's own first icu entry against the solution
measure, drawn as two separate panels since the real demo's own
pd1.auto saves each of its own two runs to its own separate file, '1'
and '2'); time and the reaction rate are two genuinely different
parameter spaces, so overlaying both runs on one shared axis (the way
this directory otherwise defaults to whenever a real demo has no view
of its own to match) would not be meaningful here. Uses coloring="type"
rather than stability - neither IPS_PARABOLIC_TIME_EVOLUTION nor
IPS_PARABOLIC_STATIONARY_STATE has an evaluated stability, matching
bratu_equation_fold_continuation.py's own reasoning.

Run this example with:

    source .venv/bin/activate
    python examples/auto/parabolic_fisher_equation_time_evolution.py
"""

import math

import matplotlib.pyplot as plt

from bifpy import auto, diagrams


def fisher_reaction(state, parameters):
    """The reaction term of Fisher's equation, lambda*u*(1-u), lambda
    (the reaction rate) being PAR(1) - matching Auto-07p's own pd1
    demo's own FUNC. Auto-07p's own FNPE/FNSP build the full PDE's own
    discretized equations around this term internally (see
    tests/test_parabolic_time_evolution.py's own docstring for the
    general mechanism) - the same callback serves both runs below
    regardless of problem type.
    """
    u = state[0]
    reaction_rate = parameters[0]
    return [reaction_rate * u * (1 - u)]


def starting_point(state, parameters, normalized_time):
    """Sets bifpy's starting point: reaction rate 1.0, domain length
    10.0 (PAR(11)), diffusion coefficient 0.1 (PAR(15)), and an initial
    profile u(x) = sin(pi*x/L) (already zero at both boundaries) with
    its own exact space-derivative in the second, doubled state
    component - exactly Auto-07p's own pd1 demo's own STPNT, including
    its own explicit rescaling of that derivative by 1/PAR(11) (the
    domain itself is always represented on the normalized interval
    [0, 1], matching every other general-BVP-family problem in this
    project). Also sets PAR(12) (Auto-07p's own reserved "previous
    time" slot every parabolic time-evolution sub-mode needs, read by
    FNPE to form its own implicit-Euler (U-UOLD)/DT term) to 0, at the
    same starting time.
    """
    pi = math.pi
    domain_length = 10.0
    parameters[0] = 1.0
    parameters[auto.TIME_INDEX - 1] = 0.0
    parameters[auto.PARABOLIC_PREVIOUS_TIME_INDEX - 1] = 0.0
    parameters[auto.PARABOLIC_DOMAIN_LENGTH_INDEX - 1] = domain_length
    parameters[auto.WAVE_DIFFUSION_COEFFICIENT_INDEX - 1] = 0.1
    state[0] = math.sin(pi * normalized_time)
    state[1] = pi * math.cos(pi * normalized_time) / domain_length


def boundary_conditions(state_at_left, state_at_right, parameters):
    """u = 0 at both ends of the domain - matching Auto-07p's own pd1
    demo's own BCND (see this module's own docstring for why this is
    needed - and actually used by real Auto-07p - for both runs below,
    despite the real demo's own constants files claiming NBC=0).
    """
    return [state_at_left[0], state_at_right[0]]


def print_points(points, columns):
    for point in points:
        if point.point_type.name == "REGULAR":
            continue
        parameter_values = "  ".join(f"{name}={point.parameters[index]:12.6f}" for name, index in columns)
        print(f"  {point.point_type.name:<21}  label={point.label:<3}  {parameter_values}")


def main():
    print("Run 1: marching towards the stationary front in time...")
    settings_1 = dict(
        ips=auto.IPS_PARABOLIC_TIME_EVOLUTION,  # marching the PDE forward in time, with a user-supplied boundary condition
        ndim=1,                    # one state variable: u (doubled internally to (u, du/dx) - see PARABOLIC_DOMAIN_LENGTH_INDEX's own docstring)
        npar=15,                   # must fit WAVE_DIFFUSION_COEFFICIENT_INDEX (PAR(15))
        nbc=2,                     # see this module's own docstring: Auto-07p forces this regardless of the real demo's own constants file
        nint=0,                    # no integral constraints
        ntst=10, ncol=4, iad=3,    # mesh discretization settings
        ilp=0, isp=0,              # not read for this problem type - AUTOPE forces both to 0 unconditionally, same as nbc above
        mxbf=10,                   # inert for this problem type, kept for settings-fidelity with the real demo's own c.pd1
        iads=1,                    # let Auto-07p adapt its step size automatically
        itmx=8, itnw=5, nwtn=3,    # Auto-07p's own Newton-iteration tuning constants
        jac=0,                     # let Auto-07p compute the equations' Jacobian itself
        ds=0.01,                   # initial step size along the branch
        dsmin=0.001, dsmax=0.05,   # allowed range for the (adapted) step size
        rl0=-1e300, rl1=1e300,     # no bound beyond uzstop below
        a0=-1e300, a1=1e300,       # no bound on the solution measure
        epsl=1e-6, epsu=1e-6, epss=1e-3,  # convergence tolerances
        iid=2,                     # write regular diagnostic output to fort.9
        iplt=0,                    # report the L2-norm as the solution measure (Auto-07p's own default)
        nmx=500, npr=50,           # stop after at most 500 computed points; print every 50th
    )
    result_1 = auto.run(
        fisher_reaction, starting_point, settings_1, icu=[auto.TIME_INDEX],
        bcnd=boundary_conditions, uzstop={auto.TIME_INDEX: 10.0},
    )
    print_points(result_1.branches[0].points, [("time", 0)])

    print("\nRun 2: continuing that stationary state in the reaction rate...")
    settings_2 = dict(
        settings_1, ips=auto.IPS_PARABOLIC_STATIONARY_STATE,
        ntst=20, nmx=100, npr=25, ds=0.1, dsmax=0.5, rl1=50.0,
    )
    result_2 = auto.restart(
        fisher_reaction, settings_2, icu=[1], restart_point=result_1.branches[0].points[-1],
        isw=1, bcnd=boundary_conditions,
    )
    print_points(result_2.branches[0].points, [("reaction_rate", 0)])

    fig, (left_axes, right_axes) = plt.subplots(1, 2, figsize=(14, 7))
    diagrams.bifurcation_diagram(result_1, x=0, y="solution_measure", ax=left_axes)
    left_axes.set_xlabel("time")
    left_axes.set_title("Run 1: marching towards the stationary front")

    diagrams.bifurcation_diagram(result_2, x=0, y="solution_measure", ax=right_axes)
    right_axes.set_xlabel("reaction rate")
    right_axes.set_title("Run 2: continuing the stationary state")

    fig.suptitle("pd1: Fisher's equation")
    plt.show()


if __name__ == "__main__":
    main()
