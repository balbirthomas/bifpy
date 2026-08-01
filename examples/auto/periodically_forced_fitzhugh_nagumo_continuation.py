"""Continuing periodic solutions of a periodically-forced FitzHugh-
Nagumo system, using Auto-07p's own standard trick for representing an
externally-forced (non-autonomous) system as a fully autonomous one -
with bifpy's Auto Python API (bifpy.auto).

This is a direct port of Auto-07p's own "frc" demo (see
examples/auto/README.md for the full demo correspondence table) - same
model, parameter names/order, and continuation settings as the real
demo's own frc.f90/c.frc.

Auto-07p's own periodic-orbit machinery (IPS_PERIODIC_ORBIT, see
periodic_orbit_continuation.py) only ever continues periodic solutions
of an *autonomous* system - one whose right-hand side does not depend
explicitly on time. fitzhugh_nagumo_hopf_continuation.py's own model is
autonomous in exactly this sense; a system periodically *forced* by an
external signal, like b + r*sin(beta*t) below, is not. Auto-07p's own
standard technique for this (see the manual's "Free Parameters"
chapter) is to replace the explicit forcing signal with an extra pair
of state variables generating the exact same signal as the stable
limit cycle of an autonomous oscillator - turning the whole system
autonomous again, at the cost of two extra state variables:

    x' = x + beta*y - x*(x^2 + y^2)
    y' = -beta*x + y - y*(x^2 + y^2)

which has the asymptotically stable periodic solution
x = sin(beta*t), y = cos(beta*t), independent of any initial
condition with (x, y) != (0, 0). Substituting x for sin(beta*t) in the
forced FitzHugh-Nagumo equations (see fitzhugh_nagumo_hopf_continuation.py
for the unforced case) gives the full, four-variable, autonomous system
this example actually continues:

    v' = (F(v) - w) / eps
    w' = v - d*w - (b + r*x)
    x' = x + beta*y - x*(x^2 + y^2)
    y' = -beta*x + y - y*(x^2 + y^2)

with F(v) = v*(v-a)*(1-v), and a, b, eps, d fixed. At r = 0, the
forcing term vanishes entirely and (v, w) = (b, F(b)) is an exact,
time-independent equilibrium of its own two equations - trivially a
periodic solution of the full system, of any period, in particular the
oscillator's own imposed period 2*pi/beta. This is the known, exact
starting solution the real demo's own STPNT provides directly - this
example's own starting_point does the same, so no cold-start guessing
is needed even though eps is small (a fast/slow system, in general
delicate to guess a starting orbit for).

The first run below is a homotopy in r, from this known r = 0 solution
up to r = 0.2 (beta fixed at 100) - see AlDoOt:90 (referenced by
Auto-07p's own manual) for a detailed dynamical analysis of the result.
The second run continues the r = 0.2 family further, now varying beta
instead of r, restarting from the first run's own r = 0.2 point with
Auto-07p's own ISW = 1 ("the normal value of ISW" per the manual's own
"ISW" section - simply continuing the same family of solutions with a
different choice of free parameters, neither a branch switch nor a
locus continuation, so bifpy.auto has no dedicated ISW_* constant for
it the way it does for ISW_HOPF_TO_PERIODIC_ORBIT/
ISW_SPECIAL_POINT_LOCUS elsewhere in this directory - restarting from
an ordinary (non-bifurcation) labeled point works exactly the same way
restarting from a special one does, since bifpy.auto's own
restart reads its starting data from restart_point
directly either way).

Ends by plotting two panels with bifpy.diagrams.bifurcation_diagram:
each run's own first icu entry against the L2-norm solution measure,
colored by stability. frc ships no plaut04.rc of its own - this
matches abc's own (a plain 2D bifurcation diagram, its first icu entry
against the L2-norm, stability-colored), the same default this
directory already uses whenever a real demo has no view of its own to
match. frc.auto saves each of its own two runs to its own separate
file (r1's own icu[0] is r, r2's is beta) - the same reason
forced_fitzhugh_nagumo_coupling_continuation.py's own two-panel layout
exists.

Run this example with:

    source .venv/bin/activate
    python examples/auto/periodically_forced_fitzhugh_nagumo_continuation.py
"""

import math

import matplotlib.pyplot as plt
import numpy

from bifpy import auto, diagrams

# PLAUT04's own default stable/unstable colors (see chemical_reaction_chain_hopf_continuation.py's own docstring)
STABLE_COLOR = "#012169"
UNSTABLE_COLOR = "#C8102E"

ISW_ORDINARY_CONTINUATION = 1  # Auto-07p's own "normal value" of ISW - see this module's own docstring


def periodically_forced_fitzhugh_nagumo(state, parameters):
    """The right-hand side of the four-variable autonomous system
    (the forced FitzHugh-Nagumo equations, coupled to their own
    forcing oscillator), evaluated at the given state (containing v,
    w, x, y) and parameters (containing a, b, r, eps, beta, d, in that
    order - matching Auto-07p's own frc demo).
    """
    v, w, x, y = state[0], state[1], state[2], state[3]
    a, b, r, eps, beta, d = parameters[0], parameters[1], parameters[2], parameters[3], parameters[4], parameters[5]
    f_v = v * (v - a) * (1 - v)
    radius_squared = x ** 2 + y ** 2
    return [
        (f_v - w) / eps,
        v - d * w - (b + r * x),
        x + beta * y - x * radius_squared,
        -beta * x + y - y * radius_squared,
    ]


def starting_point(state, parameters, normalized_time):
    """Sets bifpy's starting point: the known exact solution at
    r = 0 - (v, w) at the decoupled FitzHugh-Nagumo equilibrium
    (b, F(b)), (x, y) at the oscillator's own stable limit cycle,
    sampled at the given normalized_time (0 to 1 across one period) -
    exactly Auto-07p's own frc demo's own STPNT. eps is stored as its
    own nearest single-precision value widened back to double,
    matching frc.f90's own real STPNT exactly: its literal "0.005" has
    no D0 suffix, so gfortran evaluates it as default REAL (32-bit)
    before ever assigning into the DOUBLE PRECISION PAR array - eps is
    never itself continued in either of this demo's two runs, so this
    tiny difference from its own "true" double-precision value
    persists throughout (though it turns out too small to visibly
    perturb any value below).
    """
    a = 0.5
    b = a
    r = 0.0
    eps = float(numpy.float32(0.005))
    beta = 100.0
    d = 1.0
    parameters[0] = a
    parameters[1] = b
    parameters[2] = r
    parameters[3] = eps
    parameters[4] = beta
    parameters[5] = d
    parameters[auto.PERIOD_INDEX - 1] = 2 * math.pi / beta
    state[0] = b
    state[1] = b * (b - a) * (1 - b)
    state[2] = math.sin(2 * math.pi * normalized_time)
    state[3] = math.cos(2 * math.pi * normalized_time)


def main():
    settings = dict(
        ips=auto.IPS_PERIODIC_ORBIT,  # continuing periodic orbits
        ndim=4,                    # four state variables: v, w, x, y
        npar=6,                    # the model has six parameters: a, b, r, eps, beta, d
        nmx=10,                    # stop after at most 10 computed points
        ntst=20, ncol=4, iad=3,    # mesh discretization settings
        ilp=1,                     # detect folds (this run has none, but it is harmless to ask)
        isp=2,                     # detect every kind of special point Auto-07p knows about
        mxbf=5,                    # max branch points to auto-trace from a branch point; positive traces mxbf in both directions, negative traces abs(mxbf) in one - matches the real demo's own c.frc exactly
        iads=1,                    # let Auto-07p adapt its step size automatically
        itmx=8, itnw=7, nwtn=3,    # Auto-07p's own Newton-iteration tuning constants
        jac=0,                     # let Auto-07p compute the equations' Jacobian itself
        ds=0.05,                   # initial step size along the branch
        dsmin=0.001, dsmax=1.0,    # allowed range for the (adapted) step size
        rl0=-1e300, rl1=1e300,     # no bound beyond uzr below
        a0=-1e300, a1=1e300,       # no bound on the solution measure
        epsl=1e-7, epsu=1e-7, epss=1e-4,  # convergence tolerances
        iid=2,                     # write regular diagnostic output to fort.9
        iplt=2 * 4 + 1,            # report the L2-norm of v (state component 1) alone, not the whole state - matches the real demo's own c.frc (IPLT=9); Auto-07p's own manual names this exact demo as the IPLT=2*NDIM+i example
    )

    print("Run 1: homotopy in r (beta fixed at 100) from the known r=0 solution to r=0.2...")
    result = auto.run(
        periodically_forced_fitzhugh_nagumo, starting_point, settings,
        icu=[3, auto.PERIOD_INDEX], uzr={3: 0.2},
    )
    points = result.branches[0].points
    print(f"{'r':>10}  {'max v':>10}  {'max w':>10}  {'max x':>10}  {'max y':>10}  {'period':>10}")
    for point in points:
        if point.point_type.name in ("REGULAR",):
            continue
        r, period = point.parameters
        max_v, max_w, max_x, max_y = point.state
        print(f"{r:10.6f}  {max_v:10.6f}  {max_w:10.6f}  {max_x:10.6f}  {max_y:10.6f}  {period:10.6f}  "
              f"({point.point_type.name})")

    r_02 = next(point for point in points if point.point_type == auto.PointType.USER_SPECIFIED_VALUE)
    print(f"\nRun 2: restarting from r = {r_02.parameters[0]:.6f}, now continuing in beta instead of r...")
    settings_2 = dict(settings, nmx=20, ds=-0.5, dsmax=5.0)
    result_2 = auto.restart(
        periodically_forced_fitzhugh_nagumo, settings_2, icu=[5, auto.PERIOD_INDEX],
        restart_point=r_02, isw=ISW_ORDINARY_CONTINUATION,
    )
    points_2 = result_2.branches[0].points
    print(f"Computed {len(points_2)} points as beta decreases from 100 towards 24.6:\n")
    print(f"{'beta':>10}  {'max v':>10}  {'max w':>10}  {'max x':>10}  {'max y':>10}  {'period':>10}")
    for point in list(points_2[::4]) + [points_2[-1]]:
        beta, period = point.parameters
        max_v, max_w, max_x, max_y = point.state
        print(f"{beta:10.6f}  {max_v:10.6f}  {max_w:10.6f}  {max_x:10.6f}  {max_y:10.6f}  {period:10.6f}")

    fig, (left_axes, right_axes) = plt.subplots(1, 2, figsize=(14, 7))
    diagrams.bifurcation_diagram(
        result, x=0, y="solution_measure", ax=left_axes,
        coloring="stability", color_list=[STABLE_COLOR, UNSTABLE_COLOR],
    )
    left_axes.set_xlabel("r")
    left_axes.set_ylabel("L2-norm (solution measure)")
    left_axes.set_title("Run 1: homotopy in r")

    diagrams.bifurcation_diagram(
        result_2, x=0, y="solution_measure", ax=right_axes,
        coloring="stability", color_list=[STABLE_COLOR, UNSTABLE_COLOR],
    )
    right_axes.set_xlabel("beta")
    right_axes.set_ylabel("L2-norm (solution measure)")
    right_axes.set_title("Run 2: varying beta")

    fig.suptitle("frc: periodically forced FitzHugh-Nagumo")
    plt.show()


if __name__ == "__main__":
    main()
