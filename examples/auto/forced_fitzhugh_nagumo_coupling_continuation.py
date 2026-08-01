"""Continuing the periodic orbits of a periodically forced FitzHugh-
Nagumo oscillator, starting cold directly as a periodic orbit (no
separate equilibrium/Hopf phase first) - with bifpy's Auto Python API
(bifpy.auto).

This is a direct port of Auto-07p's own "ffn" demo (see
examples/auto/README.md for the full demo correspondence table) - same
model, parameter names/order, and continuation settings as the real
demo's own ffn.f90/c.ffn.1, following the real demo's own ffn.auto
three-run structure.

This combines two techniques already established separately elsewhere
in this directory: fitzhugh_nagumo_hopf_continuation.py (fhn)'s own
classic FitzHugh-Nagumo cubic nonlinearity,

    x' = c * (x - x^3/3 + y - amp*cos(theta))
    y' = -(x - a + b*y) / c

driven by periodically_forced_fitzhugh_nagumo_continuation.py (frc)'s
own non-autonomous-to-autonomous forcing trick - an auxiliary
oscillator (sn, cs) standing in for sin(theta)/cos(theta), with its own
amplitude-stabilizing term (-sn*ss, -cs*ss, where ss = sn^2 + cs^2)
keeping it exactly on the unit circle:

    sn' = sn + beta*cs - sn*(sn^2 + cs^2)
    cs' = -beta*sn + cs - cs*(sn^2 + cs^2)

Unlike frc's own two-run script (starting from an *unforced* FHN
equilibrium's own Hopf point), this example's STPNT already supplies a
complete, self-consistent periodic-orbit starting guess directly (a
cold IPS_PERIODIC_ORBIT start, not a branch switch from IPS_EQUILIBRIUM
- x=y=0, matching the unforced equilibrium exactly since amp starts at
0, together with the auxiliary oscillator's own exact sin/cos shape) -
run 1 (matching c.ffn.1) is a homotopy in amp (the forcing amplitude)
from 0 up to 0.1. run 2 then continues from that point varying the FHN
parameter a instead (labeling two UZR values along the way); run 3
instead restarts from run 1's own very first point (amp=0 again) and
continues amp much further, up to 10.0, showing the forced oscillator's
own response growing without the a-parameter drift run 2 explores.

Every value below matches the real installed Auto-07p (the auto-07p
Debian package) running ffn.auto unmodified.

Ends by plotting two panels with bifpy.diagrams.bifurcation_diagram,
matching the real demo's own default PLAUT04 view exactly (confirmed
directly in its own plaut04.rc, shipped alongside ffn.f90/c.ffn.*): a
2D bifurcation diagram ("3D = No"), each run's own first icu entry
against x ("X/Y Axis Bifurcation = 0, 2" - column 2 is Auto-07p's own
state variable MAX U(1), i.e. x, for a periodic-orbit problem),
stability-colored (coloring="stability" - plaut04.rc's own "Coloring
Method = -6"). ffn.auto saves each of its own three runs to its own
separate file, not one combined one - but Runs 1 and 3 share the same
icu[0] (amp), and Run 3 restarts from Run 1's own very first point, so
the left panel overlays them (Run 3's own longer trace extends past
Run 1's own shorter one, not a genuinely different curve the way
cir's own two-panel layout needed). Run 2's own icu[0] is a different
parameter (a) entirely, so it gets its own, separate right panel, the
same reason apbp's own two-panel layout exists.

Run this example with:

    source .venv/bin/activate
    python examples/auto/forced_fitzhugh_nagumo_coupling_continuation.py
"""

import math

import matplotlib.pyplot as plt
import numpy

from bifpy import auto, diagrams

# PLAUT04's own default stable/unstable colors (see chemical_reaction_chain_hopf_continuation.py's own docstring)
STABLE_COLOR = "#012169"
UNSTABLE_COLOR = "#C8102E"

ISW_ORDINARY_CONTINUATION = 1  # Auto-07p's own "normal value" of ISW - see periodically_forced_fitzhugh_nagumo_continuation.py's own docstring for the full convention

PARNAMES = {1: "a", 2: "b", 3: "c", 4: "amp", 5: "beta"}
UNAMES = {1: "x", 2: "y", 3: "sn", 4: "cs"}


def forced_fitzhugh_nagumo(state, parameters):
    """The forced FitzHugh-Nagumo system's right-hand side, evaluated
    at the given state (containing x, y, sn, cs) and parameters
    (containing a, b, c, amp, beta, in that order - matching Auto-07p's
    own ffn demo).
    """
    x, y, sn, cs = state[0], state[1], state[2], state[3]
    a, b, c, amp, beta = parameters[0], parameters[1], parameters[2], parameters[3], parameters[4]
    ss = sn ** 2 + cs ** 2
    return [
        c * (x - x ** 3 / 3 + y - amp * cs),
        -(x - a + b * y) / c,
        sn + beta * cs - sn * ss,
        -beta * sn + cs - cs * ss,
    ]


def starting_point(state, parameters, normalized_time):
    """Sets bifpy's starting point: the unforced FHN equilibrium
    (x=y=0, exact since amp=0 here) together with the auxiliary
    oscillator's own exact unit-circle shape at this mesh point's own
    normalized_time - exactly Auto-07p's own ffn demo's own STPNT.
    Also sets parameters[auto.PERIOD_INDEX - 1] to the forcing period
    2*pi/beta, matching the real demo's own PAR(11) initialization. b
    is stored as its own nearest single-precision value widened back
    to double, matching ffn.f90's own real STPNT exactly: its literal
    "0.8" has no D0 suffix, so gfortran evaluates it as default REAL
    (32-bit) before ever assigning into the DOUBLE PRECISION PAR array
    - b is never itself continued in any of this demo's three runs, so
    this few-significant-digit difference from its own "true" double-
    precision value persists throughout.
    """
    a, b, c = 0.0, float(numpy.float32(0.8)), 3.0
    amp, beta = 0.0, 10.0
    parameters[0] = a
    parameters[1] = b
    parameters[2] = c
    parameters[3] = amp
    parameters[4] = beta
    parameters[auto.PERIOD_INDEX - 1] = 2 * math.pi / beta

    state[0] = 0.0
    state[1] = 0.0
    state[2] = math.sin(2 * math.pi * normalized_time)
    state[3] = math.cos(2 * math.pi * normalized_time)


def print_points(points, first_column_name):
    for point in points:
        if point.point_type.name == "REGULAR":
            continue
        primary = point.parameters[0]
        period = point.parameters[1]
        max_x, max_y, max_sn, max_cs = point.state
        print(f"  {point.point_type.name:<10}  label={point.label:<3}  "
              f"{first_column_name}={primary:9.6f}  max_x={max_x:9.6f}  "
              f"max_y={max_y:9.6f}  period={period:.6f}")


def main():
    settings = dict(
        ips=auto.IPS_PERIODIC_ORBIT,  # a cold start directly as a periodic orbit (see this module's own docstring)
        ndim=4,                    # four state variables: x, y, sn, cs
        npar=11,                   # the model has five own parameters, plus Auto-07p's own reserved PAR(11) for the period
        nmx=20,                    # matches the real demo's own c.ffn.1
        ntst=20, ncol=4, iad=3,    # mesh: 20 intervals, 4 collocation points each, re-adapted every 3 steps
        ilp=1,                     # detect folds
        isp=2,                     # detect every kind of special point Auto-07p knows about, including torus bifurcations
        mxbf=5,                    # max branch points to auto-trace from a branch point; positive traces mxbf in both directions, negative traces abs(mxbf) in one
        iads=1,                    # let Auto-07p adapt its step size automatically
        itmx=8, itnw=5, nwtn=3,    # Auto-07p's own Newton-iteration tuning constants
        jac=0,                     # let Auto-07p compute the equations' Jacobian itself
        ds=0.01,                   # initial step size along the branch
        dsmin=0.001, dsmax=1.0,    # allowed range for the (adapted) step size
        rl0=-1e300, rl1=1e300,     # no bound beyond uzstop below
        a0=-1e300, a1=1e300,       # no bound on the solution measure
        epsl=1e-7, epsu=1e-7, epss=1e-6,  # convergence tolerances
        iid=2,                     # write regular diagnostic output to fort.9
        iplt=9,                    # report the period as the solution measure, matching the real demo's own IPLT=9
    )

    print("Run 1: homotopy in amp, the forcing amplitude, from 0...")
    run_1 = auto.run(
        forced_fitzhugh_nagumo, starting_point, settings, icu=["amp", auto.PERIOD_INDEX],
        uzstop={"amp": 0.1}, parnames=PARNAMES, unames=UNAMES,
    )
    print_points(run_1.branches[0].points, "amp")
    homotopy_end = run_1.branches[0].points[-1]
    print(f"  -> homotopy complete, amp = {homotopy_end.parameters[0]:.6f}\n")

    print("Run 2: continuing from there, varying the FHN parameter a instead...")
    settings_2 = dict(settings, ntst=25, epss=1e-5, ds=0.03, dsmax=0.03, nmx=100)
    run_2 = auto.restart(
        forced_fitzhugh_nagumo, settings_2, icu=["a", auto.PERIOD_INDEX],
        restart_point=homotopy_end, isw=ISW_ORDINARY_CONTINUATION,
        uzr={"a": [0.25, 0.5]}, uzstop={"a": 1.0},
        parnames=PARNAMES, unames=UNAMES,
    )
    print_points(run_2.branches[0].points, "a")

    print("\nRun 3: restarting from run 1's own very first point (amp=0), increasing amp much further...")
    settings_3 = dict(settings, ntst=25, epss=1e-5, ds=0.05, dsmax=0.5, nmx=100)
    start_point = run_1.branches[0].points[0]
    run_3 = auto.restart(
        forced_fitzhugh_nagumo, settings_3, icu=["amp", auto.PERIOD_INDEX],
        restart_point=start_point, isw=ISW_ORDINARY_CONTINUATION,
        uzstop={"amp": 10.0}, parnames=PARNAMES, unames=UNAMES,
    )
    print_points(run_3.branches[0].points, "amp")

    fig, (left_axes, right_axes) = plt.subplots(1, 2, figsize=(14, 7))
    diagrams.bifurcation_diagram(
        run_2, x="a", y="x", ax=left_axes,
        coloring="stability", color_list=[STABLE_COLOR, UNSTABLE_COLOR],
    )
    left_axes.set_xlabel("a")
    left_axes.set_ylabel("x")
    left_axes.set_title("Run 2: varying a")

    diagrams.bifurcation_diagram(
        run_1, x="amp", y="x", ax=right_axes,
        coloring="stability", color_list=[STABLE_COLOR, UNSTABLE_COLOR],
    )
    diagrams.bifurcation_diagram(
        run_3, x="amp", y="x", ax=right_axes,
        coloring="stability", color_list=[STABLE_COLOR, UNSTABLE_COLOR], legend=False,
    )
    right_axes.set_xlabel("amp")
    right_axes.set_ylabel("x")
    right_axes.set_title("Runs 1+3: increasing the forcing amplitude")

    fig.suptitle("ffn: periodically forced FitzHugh-Nagumo coupling")
    plt.show()


if __name__ == "__main__":
    main()
