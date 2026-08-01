"""Marching a predator-prey reaction-diffusion PDE forward in time
towards its own stationary state, then continuing that stationary
state directly in the model's own reaction-rate parameter - with
bifpy's Auto Python API (bifpy.auto).

This is a direct port of Auto-07p's own "pd2" demo (see
examples/auto/README.md for the full demo correspondence table) - same
model and settings as the real demo's own two-run script
(pd2.f90/c.pd2/pd2.auto). Same two-run structure
`parabolic_fisher_equation_time_evolution.py`'s own pd1 demo already
establishes (`IPS_PARABOLIC_TIME_EVOLUTION` then, after a restart,
`IPS_PARABOLIC_STATIONARY_STATE`), for a different, genuinely
two-component reaction this time.

The model is a diffusive predator-prey system, u1_t = u1_xx +
a*u1*(1-u1) - u1*u2, u2_t = u2_xx - u2 + u1*u2 (a the prey's own
logistic growth rate, PAR(1); both diffusion coefficients fixed at 1 -
`auto.WAVE_DIFFUSION_COEFFICIENT_INDEX` and the next slot after it, the
same reserved pair `brusselator_pde_time_evolution_continuation.py`'s
own docstring already establishes for a two-component PDE), on a fixed
domain of length PAR(11) (`auto.PARABOLIC_DOMAIN_LENGTH_INDEX`), with
Dirichlet boundary conditions pinning the prey to 0 and the predator to
1 at both ends.

**The same genuine Auto-07p `NBC` override
`parabolic_fisher_equation_time_evolution.py`'s own docstring already
documents, exercised here again**: the real demo's own `c.pd2` claims
`NBC=0`, but `auto/src/parabolic.f90`'s own `AUTOPE` unconditionally
overwrites this to 4 (the model's own doubled state dimension) for
`IPS`=16/17 regardless, and always calls the boundary-condition
routine - `nbc=4`/`bcnd` below reflect that real runtime behavior.

Run 1 marches an initial profile (a sine-shaped prey population, a
uniform predator population) forward in time for exactly 35 steps
(`NMX=35` - the real demo's own script sets no `UZSTOP` at all here,
relying purely on the step-count limit to end the run, unlike every
other time-marching run ported so far in this directory). Run 2
restarts from Run 1's own final point and continues that (still
slowly-evolving, not yet fully converged) state directly in the prey's
own growth rate `a` (`IPS_PARABOLIC_STATIONARY_STATE`, `isw=1`, an
ordinary branch extension exactly as `pd1`'s own Run 2 already
establishes - not a locus continuation) down from 12 towards 0, this
time with special-point detection turned on (`isp=2`, unlike Run 1's
own `isp=0`): it crosses a branch point (the prey going extinct,
u1 -> 0) partway through, continuing straight through it rather than
switching branches (matching `pd1`'s own docstring: `AUTOPE` bypasses
the extended-system machinery a general BVP's own branch switch needs,
for every parabolic-PDE sub-mode).

Every value below matches the real installed Auto-07p (the auto-07p
Debian package) running pd2.auto unmodified, digit for digit.

Ends by plotting two panels with bifpy.diagrams.bifurcation_diagram,
the same layout parabolic_fisher_equation_time_evolution.py's own pd1
demo already establishes: each run's own free parameter (time, then
the growth rate) against the solution measure - here the integral of
the prey population (IPLT=3 in c.pd2, NDIM=2: the integral of the
first state component - see periodically_forced_fitzhugh_nagumo_continuation.py's
own docstring for the general IPLT convention), not the standard
L2-norm. pd2 ships no plaut04.rc of its own; time and the growth rate
are two genuinely different parameter spaces, so both runs are drawn as
two separate panels rather than overlaid, the same reasoning pd1's own
docstring already gives. Uses coloring="type" rather than stability -
neither IPS_PARABOLIC_TIME_EVOLUTION nor IPS_PARABOLIC_STATIONARY_STATE
has an evaluated stability, matching bratu_equation_fold_continuation.py's
own reasoning.

Run this example with:

    source .venv/bin/activate
    python examples/auto/predator_prey_pde_time_evolution_continuation.py
"""

import math

import matplotlib.pyplot as plt

from bifpy import auto, diagrams


def predator_prey_reaction(state, parameters):
    """The predator-prey system's own reaction term, a*u1*(1-u1) -
    u1*u2 for the prey, -u2 + u1*u2 for the predator (a, the prey's
    own growth rate, PAR(1)) - matching Auto-07p's own pd2 demo's own
    FUNC. Auto-07p's own FNPE/FNSP build the full PDE's own discretized
    equations around this term internally, exactly the mechanism
    `parabolic_fisher_equation_time_evolution.py`'s own docstring
    already establishes - the same callback serves both runs below
    regardless of problem type.
    """
    prey, predator = state[0], state[1]
    growth_rate = parameters[0]
    return [
        growth_rate * prey * (1 - prey) - prey * predator,
        -predator + prey * predator,
    ]


def starting_point(state, parameters, normalized_time):
    """Sets bifpy's starting point: growth rate a=12, domain length 1
    (PAR(11)), both diffusion coefficients fixed at 1
    (`auto.WAVE_DIFFUSION_COEFFICIENT_INDEX` and the next slot), and an
    initial profile with a sine-shaped prey population and a uniform
    predator population, together with the prey's own exact space-
    derivative in its own doubled state slot (the predator's own
    derivative is exactly 0, its own initial profile being already
    spatially uniform) - exactly Auto-07p's own pd2 demo's own STPNT.
    """
    pi = math.pi
    growth_rate = 12.0
    domain_length = 1.0
    parameters[0] = growth_rate
    parameters[auto.PARABOLIC_DOMAIN_LENGTH_INDEX - 1] = domain_length
    parameters[auto.TIME_INDEX - 1] = 0.0
    parameters[auto.PARABOLIC_PREVIOUS_TIME_INDEX - 1] = 0.0
    parameters[auto.WAVE_DIFFUSION_COEFFICIENT_INDEX - 1] = 1.0
    parameters[auto.WAVE_DIFFUSION_COEFFICIENT_INDEX] = 1.0
    state[0] = math.sin(pi * normalized_time)
    state[1] = 1.0
    state[2] = pi * math.cos(pi * normalized_time) / domain_length
    state[3] = 0.0


def boundary_conditions(state_at_left, state_at_right, parameters):
    """Pins the prey to 0 and the predator to 1 at both ends - matching
    Auto-07p's own pd2 demo's own BCND (see this module's own
    docstring for why NBC=4, not the real demo's own claimed 0, is
    actually used).
    """
    return [
        state_at_left[0],
        state_at_left[1] - 1.0,
        state_at_right[0],
        state_at_right[1] - 1.0,
    ]


def print_points(points, name, index):
    for point in points:
        if point.point_type.name == "REGULAR":
            continue
        value = point.parameters[index]
        print(f"  {point.point_type.name:<21}  label={point.label:<3}  {name}={value:10.6f}  "
              f"max(u1,u2)=({point.state[0]:.6f}, {point.state[1]:.6f})")


def main():
    base = dict(
        ndim=2,                    # two state variables: prey, predator (each doubled internally - see PARABOLIC_DOMAIN_LENGTH_INDEX's own docstring)
        npar=16,                   # must fit WAVE_DIFFUSION_COEFFICIENT_INDEX (PAR(15)/PAR(16), one diffusion coefficient per state variable)
        nbc=4,                     # see this module's own docstring: Auto-07p forces this regardless of the real demo's own constants file
        nint=0,                    # no integral constraints
        ntst=10, ncol=4, iad=3,    # mesh discretization settings
        mxbf=10,                   # inert for this problem type, kept for settings-fidelity with the real demo's own c.pd2
        iads=1,                    # let Auto-07p adapt its step size automatically
        itmx=8, itnw=7, nwtn=3,    # Auto-07p's own Newton-iteration tuning constants
        jac=0,                     # let Auto-07p compute the equations' Jacobian itself
        rl0=-1e300, rl1=1e300,     # no bound beyond uzstop below
        a0=-1e300, a1=1e300,       # no bound on the solution measure
        epsl=1e-6, epsu=1e-6, epss=1e-4,  # convergence tolerances
        iid=2,                     # write regular diagnostic output to fort.9
        iplt=3,                    # report a derived integral quantity as the solution measure - not used by this port's own printed output
    )

    print("Run 1: marching towards the stationary state in time (35 steps)...")
    settings_1 = dict(
        base, ips=auto.IPS_PARABOLIC_TIME_EVOLUTION,
        isp=0,                     # not read for this problem type - AUTOPE forces this to 0 unconditionally
        ds=0.1, dsmin=0.001, dsmax=5.0,
        nmx=35, npr=10,            # no UZSTOP at all this run - it simply stops after 35 steps
    )
    result_1 = auto.run(
        predator_prey_reaction, starting_point, settings_1, icu=[auto.TIME_INDEX],
        bcnd=boundary_conditions,
    )
    print_points(result_1.branches[0].points, "time", 0)

    print("\nRun 2: continuing that (still-evolving) state in the growth rate...")
    settings_2 = dict(
        base, ips=auto.IPS_PARABOLIC_STATIONARY_STATE,
        isp=2,                     # detect every kind of special point Auto-07p knows about - unlike Run 1
        ds=-0.1, dsmin=0.001, dsmax=1.0,
        nmx=15, npr=50,
    )
    result_2 = auto.restart(
        predator_prey_reaction, settings_2, icu=[1], restart_point=result_1.branches[0].points[-1],
        isw=1, bcnd=boundary_conditions, uzstop={1: 0.0},
    )
    print_points(result_2.branches[0].points, "growth_rate", 0)

    fig, (left_axes, right_axes) = plt.subplots(1, 2, figsize=(14, 7))
    diagrams.bifurcation_diagram(result_1, x=0, y="solution_measure", ax=left_axes)
    left_axes.set_xlabel("time")
    left_axes.set_title("Run 1: marching towards the stationary state")

    diagrams.bifurcation_diagram(result_2, x=0, y="solution_measure", ax=right_axes)
    right_axes.set_xlabel("growth rate a")
    right_axes.set_title("Run 2: continuing the stationary state")

    fig.suptitle("pd2: predator-prey reaction-diffusion PDE")
    plt.show()


if __name__ == "__main__":
    main()
