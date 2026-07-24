"""Continuing a singularly perturbed boundary value problem: a
homotopy to its own target boundary value, then letting the
perturbation parameter shrink towards zero, then continuing the
resulting sharp-transition-layer solution in its own remaining free
parameter - with bifpy's Auto Python API (bifpy.auto).

This is a direct port of Auto-07p's own "spb" demo (see
examples/auto/README.md for the full demo correspondence table) - same
model, boundary conditions, and settings as the real demo's own four-
run script (spb.f90/c.spb.0-3/spb.auto).

The model is:

    u1' = u2
    u2' = rl * (u1*(u1^2-1)*u2 + u1) / eps

on [0, 1], with boundary conditions u1(0) = 1.5 and u1(1) = gamma - eps
(PAR(2)) is the singular perturbation parameter dividing the right-
hand side: as eps shrinks towards 0, this problem develops an
increasingly sharp internal transition layer, the hallmark of a
singularly perturbed BVP.

Run 1 starts from a linear guess between u1(0)=1.5 and u1(1)=gamma=1.2
at eps=0.1, homotopying rl (PAR(3), scaling the whole nonlinear term)
from 0 (a trivial linear problem) to 1 (the real, fully nonlinear
one) - the same technique
brusselator_hopf_locus_continuation.py's own docstring already
establishes for turning a hard cold start into an easy one via an
intermediate parameter. Run 2 restarts from there, letting eps itself
shrink from 0.1 down to 1e-5 (Auto-07p's own UZR={2: [0.1, 0.01,
0.001, 0.0001]}, though only the three smaller targets are ever
crossed - the run starts already at 0.1 - plus Auto-07p's own
UZSTOP={2: 1e-5} beyond them), sharpening the internal layer at every
step. Run 3 restarts from the eps=0.001 point (the second of run 2's
own four labeled points) and continues in gamma instead, for 15 steps
only (Auto-07p's own NMX=15, deliberately small, printing every single
step - the real demo's own way of showing the sharp transition layer's
own shape changing step by step) before hitting that bound. Run 4
restarts from there and continues the same branch further, with looser
step-size limits, until gamma reaches Auto-07p's own UZSTOP=-2.2.

Every value below matches the real installed Auto-07p (the auto-07p
Debian package) running spb.auto unmodified.

Run this example with:

    source .venv/bin/activate
    python examples/auto/singularly_perturbed_bvp_continuation.py
"""

from bifpy import auto


def singularly_perturbed_problem(state, parameters):
    """The right-hand side of the singularly perturbed boundary value
    problem, evaluated at the given state (containing u1, u2) and
    parameters (containing gamma, eps, rl, in that order - matching
    Auto-07p's own spb demo).
    """
    u1, u2 = state[0], state[1]
    eps, rl = parameters[1], parameters[2]
    return [u2, rl * (u1 * (u1 ** 2 - 1) * u2 + u1) / eps]


def boundary_conditions(state_at_left, state_at_right, parameters):
    """u1(0) = 1.5 and u1(1) = gamma - matching Auto-07p's own spb
    demo's own BCND.
    """
    return [state_at_left[0] - 1.5, state_at_right[0] - parameters[0]]


def starting_point(state, parameters, normalized_time):
    """Sets bifpy's starting point: a linear guess between u1(0)=1.5
    and u1(1)=gamma=1.2, at eps=0.1 and rl=0 (the homotopy's own
    starting value) - exactly Auto-07p's own spb demo's own STPNT.
    """
    gamma, eps, rl = 1.2, 0.1, 0.0
    parameters[0] = gamma
    parameters[1] = eps
    parameters[2] = rl
    slope = gamma - 1.5
    state[0] = 1.5 + slope * normalized_time
    state[1] = slope


def print_points(points, columns):
    for point in points:
        if point.point_type.name == "REGULAR":
            continue
        parameter_values = "  ".join(f"{name}={point.parameters[index]:12.6f}" for name, index in columns)
        print(f"  {point.point_type.name:<20}  label={point.label:<3}  {parameter_values}  "
              f"max(u1,u2)=({point.state[0]:.6f}, {point.state[1]:.6f})")


def main():
    base = dict(
        ips=auto.IPS_GENERAL_BVP,  # continuing solutions of a general two-point boundary value problem
        ndim=2,                    # two state variables: u1, u2
        npar=3,                    # the model has three parameters: gamma, eps, rl
        nbc=2,                     # two boundary conditions: u1(0)=1.5, u1(1)=gamma
        nint=0,                    # no integral constraints
        ncol=4, iad=3,             # mesh: 4 collocation points per mesh interval, re-adapted every 3 steps
        isp=0,                     # do not detect any special point
        mxbf=10,                   # max branch points to auto-trace from a branch point; positive traces mxbf in both directions, negative traces abs(mxbf) in one
        iads=1,                    # let Auto-07p adapt its step size automatically
        nwtn=3,                    # Auto-07p's own Newton-iteration tuning constant, unchanged across every run below
        jac=0,                     # let Auto-07p compute the equations' Jacobian itself
        rl0=-1e300, rl1=1e300,     # no bound beyond uzstop below
        a0=-1e300, a1=1e300,       # no bound on the solution measure
        iid=2,                     # write regular diagnostic output to fort.9
        iplt=0,                    # report the L2-norm as the solution measure (Auto-07p's own default)
    )

    print("Run 1: homotopy from rl=0 (linear) to rl=1 (the real nonlinear problem)...")
    settings_0 = dict(base, ntst=10, nmx=100, npr=500, itmx=8, itnw=7,
                       epsl=1e-7, epsu=1e-7, epss=1e-6, ds=0.1, dsmin=0.001, dsmax=1000.0)
    result_0 = auto.run(
        singularly_perturbed_problem, starting_point, settings_0, icu=[3],
        bcnd=boundary_conditions, uzstop={3: 1.0},
    )
    print_points(result_0.branches[0].points, [("rl", 0)])

    print("\nRun 2: letting eps shrink towards 0...")
    settings_1 = dict(base, ntst=100, nmx=500, npr=500, itmx=8, itnw=7,
                       epsl=1e-7, epsu=1e-7, epss=1e-6, ds=-0.1, dsmin=0.001, dsmax=1000.0)
    result_1 = auto.restart(
        singularly_perturbed_problem, settings_1, icu=[2],
        restart_point=result_0.branches[0].points[-1], isw=1,
        bcnd=boundary_conditions, uzr={2: [0.1, 0.01, 0.001, 0.0001]}, uzstop={2: 1e-5},
    )
    print_points(result_1.branches[0].points, [("eps", 0)])
    uzr_points_1 = [p for p in result_1.branches[0].points if p.point_type == auto.PointType.USER_SPECIFIED_VALUE]
    restart_point_2 = uzr_points_1[1]
    print(f"  -> restarting run 3 from the eps={restart_point_2.parameters[0]:.6f} orbit above\n")

    print("Run 3: continuing in gamma, 15 steps only...")
    settings_2 = dict(base, ntst=200, nmx=15, npr=1, itmx=8, itnw=9,
                       epsl=1e-5, epsu=1e-5, epss=1e-4, ds=-0.1, dsmin=0.1, dsmax=0.3)
    result_2 = auto.restart(
        singularly_perturbed_problem, settings_2, icu=[1], restart_point=restart_point_2,
        isw=1, bcnd=boundary_conditions, uzstop={1: -2.2},
    )
    print_points(result_2.branches[0].points, [("gamma", 0)])

    print("\nRun 4: continuing the same branch further, with looser step-size limits...")
    settings_3 = dict(settings_2, nmx=2000, npr=50, epss=1e-3, dsmax=1000.0)
    result_3 = auto.restart(
        singularly_perturbed_problem, settings_3, icu=[1], restart_point=result_2.branches[0].points[-1],
        isw=1, bcnd=boundary_conditions, uzstop={1: -2.2},
    )
    print_points(result_3.branches[0].points, [("gamma", 0)])


if __name__ == "__main__":
    main()
