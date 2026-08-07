"""Marching the Brusselator reaction-diffusion PDE forward in time
from a perturbed homogeneous state - with bifpy's Auto Python API
(bifpy.auto).

This is a direct port of Auto-07p's own "bru" demo (see
examples/auto/README.md for the full demo correspondence table) - same
model and settings as the real demo's own single-run script
(bru.f90/c.bru/bru.auto). `brusselator_hopf_locus_continuation.py`
already ports the same reaction, but only its plain-ODE (equilibrium)
case - this is the real demo's own spatially-extended PDE version
Auto-07p ships (`IPS=16`, time evolution with a user-supplied boundary
condition - the same problem sub-mode
`parabolic_fisher_equation_time_evolution.py`'s own Run 1 already
establishes, there for a single-component PDE; this is bifpy's first
port of it for a genuinely two-component reaction-diffusion system).

The model is the Brusselator, x_t = Dx*x_xx + A - (B+1)*x + x^2*y,
y_t = Dy*y_xx + B*x - x^2*y, on a fixed domain of length PAR(11)
(`auto.PARABOLIC_DOMAIN_LENGTH_INDEX`), with Dirichlet boundary
conditions pinning both components to their own homogeneous
steady-state values (x=A, y=B/A) at both ends. Both diffusion
coefficients live in the same reserved slots a single-component
model's own lone coefficient would
(`auto.WAVE_DIFFUSION_COEFFICIENT_INDEX` and the next slot after it,
one per state variable - see that constant's own docstring), already
rescaled by the domain length squared exactly as the real demo's own
STPNT does. The one run (`icu=[auto.TIME_INDEX]`) marches forward from
an initial profile that perturbs both components away from that same
homogeneous state with a half sine wave, recording eight `UZR`
snapshots in time.

**A genuine Auto-07p behavior worth being explicit about, not a bifpy
quirk, the same one `parabolic_fisher_equation_time_evolution.py`'s
own docstring already documents for a single-component PDE**: the real
demo's own `c.bru` sets `NBC=0`, but `auto/src/parabolic.f90`'s own
`AUTOPE` unconditionally overwrites `AP%NBC` to the model's own
(doubled) state dimension for `IPS=16` regardless, and always calls
the boundary-condition routine - `nbc=4`/`bcnd` below (four conditions:
both components pinned at both ends) reflect that real runtime
behavior, not `c.bru`'s own (overridden, and so misleading) literal
value.

Every value below matches the real installed Auto-07p (the auto-07p
Debian package) running bru.auto unmodified, to 6+ significant figures
throughout this run's own ~2100-step time-marching trajectory (labels,
times, and state values all agree at that precision) - full double-
precision digit-for-digit agreement is not expected over a trajectory
this long, the same ordinary floating-point accumulation any sufficiently
long time-marching run eventually shows.

Runs via transpile=True (see docs/guide/native_execution.rst) - the
first port in this directory to combine it with bcnd (a real boundary
condition, not just IPS_GENERAL_BVP's own usual meaning - see this
module's own docstring above for why NBC=4 here) and
IPS_PARABOLIC_TIME_EVOLUTION's own doubled STPNT state length together.
Every value above still matches the same 5-6+ significant figures the
interpreted path itself matches real Auto-07p to - the small residual
differences between bifpy's own two paths are themselves consistent
with that figure, the same ordinary floating-point accumulation
already expected over a trajectory this long, not a transpile-specific
defect. Completes in around three seconds.

Ends by plotting the branch with bifpy.diagrams.bifurcation_diagram:
time against the solution measure - the integral of x (IPLT=3 in
c.bru, NDIM=2: the integral of the first state component - see
periodically_forced_fitzhugh_nagumo_continuation.py's own docstring for
the general IPLT convention). bru ships no plaut04.rc of its own and
its own bru.auto never calls plot() either. Uses coloring="type" rather
than stability - IPS_PARABOLIC_TIME_EVOLUTION has no evaluated
stability, matching parabolic_fisher_equation_time_evolution.py's own
reasoning.

Run this example with:

    source .venv/bin/activate
    python examples/auto/brusselator_pde_time_evolution_continuation.py
"""

import math

import matplotlib.pyplot as plt

from bifpy import auto, diagrams


def brusselator_reaction(state, parameters):
    """The Brusselator's own reaction term, x^2*y - (B+1)*x + A for x,
    B*x - x^2*y for y (A and B the model's own two rate constants,
    PAR(1)/PAR(2)) - matching Auto-07p's own bru demo's own FUNC.
    Auto-07p's own FNPE builds the full PDE's own discretized equations
    around this term internally, exactly the mechanism
    `parabolic_fisher_equation_time_evolution.py`'s own docstring
    already establishes for a single-component PDE.
    """
    x, y = state[0], state[1]
    rate_a, rate_b = parameters[0], parameters[1]
    return [
        x ** 2 * y - (rate_b + 1) * x + rate_a,
        -(x ** 2) * y + rate_b * x,
    ]


def starting_point(state, parameters, normalized_time):
    """Sets bifpy's starting point: rate constants A=2, B=5.45, domain
    length 1 (PAR(11)), diffusion coefficients Dx=0.008, Dy=0.004
    (each already rescaled by the domain's own physical length squared,
    PAR(3)=RL=0.75, before being stored - matching the real demo's own
    STPNT exactly, which does the same rescaling itself before ever
    calling `run`), and an initial profile that perturbs both
    components away from their own homogeneous steady state (x=A,
    y=B/A) by a half sine wave, together with each component's own
    exact space-derivative in its own doubled state slot.
    """
    pi = math.pi
    rate_a, rate_b = 2.0, 5.45
    diffusion_x, diffusion_y = 0.008, 0.004
    domain_length_unscaled = 0.75
    parameters[0] = rate_a
    parameters[1] = rate_b
    parameters[2] = domain_length_unscaled
    domain_length = 1.0
    parameters[auto.PARABOLIC_DOMAIN_LENGTH_INDEX - 1] = domain_length
    parameters[auto.TIME_INDEX - 1] = 0.0
    parameters[auto.PARABOLIC_PREVIOUS_TIME_INDEX - 1] = 0.0
    parameters[auto.WAVE_DIFFUSION_COEFFICIENT_INDEX - 1] = diffusion_x / domain_length_unscaled ** 2
    parameters[auto.WAVE_DIFFUSION_COEFFICIENT_INDEX] = diffusion_y / domain_length_unscaled ** 2
    state[0] = rate_a - 0.5 * math.sin(pi * normalized_time)
    state[1] = rate_b / rate_a + 0.7 * math.sin(pi * normalized_time)
    state[2] = -0.5 * pi * math.cos(pi * normalized_time) / domain_length
    state[3] = 0.7 * pi * math.cos(pi * normalized_time) / domain_length


def boundary_conditions(state_at_left, state_at_right, parameters):
    """Pins both components to their own homogeneous steady-state
    value (x=A, y=B/A) at both ends - matching Auto-07p's own bru
    demo's own BCND (see this module's own docstring for why NBC=4,
    not the real demo's own claimed 0, is actually used).
    """
    rate_a, rate_b = parameters[0], parameters[1]
    return [
        state_at_left[0] - rate_a,
        state_at_left[1] - rate_b / rate_a,
        state_at_right[0] - rate_a,
        state_at_right[1] - rate_b / rate_a,
    ]


def print_points(points):
    for point in points:
        if point.point_type.name == "REGULAR":
            continue
        # point.parameters holds only icu's own free parameters here
        # (just PAR(14), Auto-07p's own fort.7 convention) - not the
        # full PAR array starting_point/brusselator_reaction see.
        time = point.parameters[0]
        print(f"  {point.point_type.name:<21}  label={point.label:<3}  time={time:8.4f}  "
              f"max(x,y)=({point.state[0]:.6f}, {point.state[1]:.6f})")


def main():
    print("Marching the Brusselator PDE forward in time...")
    settings = dict(
        ips=auto.IPS_PARABOLIC_TIME_EVOLUTION,  # marching the PDE forward in time, with a user-supplied boundary condition
        ndim=2,                    # two state variables: x, y (each doubled internally - see PARABOLIC_DOMAIN_LENGTH_INDEX's own docstring)
        npar=16,                   # must fit WAVE_DIFFUSION_COEFFICIENT_INDEX (PAR(15)/PAR(16), one diffusion coefficient per state variable)
        nbc=4,                     # see this module's own docstring: Auto-07p forces this regardless of the real demo's own constants file
        nint=0,                    # no integral constraints
        ntst=10, ncol=4, iad=3,    # mesh discretization settings
        isp=0,                     # not read for this problem type - AUTOPE forces this to 0 unconditionally
        mxbf=10,                   # inert for this problem type, kept for settings-fidelity with the real demo's own c.bru
        iads=1,                    # let Auto-07p adapt its step size automatically
        itmx=8, itnw=5, nwtn=3,    # Auto-07p's own Newton-iteration tuning constants
        jac=0,                     # let Auto-07p compute the equations' Jacobian itself
        ds=0.01, dsmin=0.001, dsmax=0.05,  # allowed range for the (adapted) step size
        rl0=-1e300, rl1=1e300,     # no bound beyond uzstop below
        a0=-1e300, a1=1e300,       # no bound on the solution measure
        epsl=1e-6, epsu=1e-6, epss=1e-3,  # convergence tolerances
        iid=2,                     # write regular diagnostic output to fort.9
        iplt=3,                    # report a derived integral quantity as the solution measure - not used by this port's own printed output
        nmx=10000, npr=0,          # stop after at most 10000 computed points; no periodic printing, only the UZR snapshots below
    )
    result = auto.run(
        brusselator_reaction, starting_point, settings, icu=[auto.TIME_INDEX],
        bcnd=boundary_conditions,
        uzr={auto.TIME_INDEX: [21.0, 21.5, 22.0, 22.5, 23.0, 23.5, 24.0]},
        uzstop={auto.TIME_INDEX: 25.0}, transpile=True,
    )
    print_points(result.branches[0].points)

    ax = diagrams.bifurcation_diagram(result, x=0, y="solution_measure")
    ax.set_xlabel("time")
    ax.set_title("bru: Brusselator reaction-diffusion PDE, time evolution")
    plt.show()


if __name__ == "__main__":
    main()
