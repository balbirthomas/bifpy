"""Continuing a homoclinic orbit in a three-transistor electronic
circuit - the same model as torus_bifurcation_electronic_oscillator.py's
own "tor" demo - to detect several codimension-two homoclinic
singularities along the way, then continuing the same branch in the
opposite direction, with bifpy's Auto Python API (bifpy.auto).

This is a direct port of Auto-07p's own "cir" demo (see
examples/auto/README.md for the full demo correspondence table) - same
model, parameters, and settings as the real demo's own cir.f90/c.cir.*,
following its own cir.auto three-run structure exactly.

The model (Freire, Rodriguez-Luis, Gamero and Ponce, "A case study for
homoclinic chaos in an autonomous electronic circuit", Physica D, 1993 -
the same paper and equations torus_bifurcation_electronic_oscillator.py's
own docstring cites) is:

    x' = (-(be+rn)*x + be*y - a3*x^3 + b3*(y-x)^3) / r
    y' = be*x - (be+ga)*y - z - b3*(y-x)^3
    z' = y

Unlike that other example (which continues an equilibrium to a Hopf
bifurcation, then branch-switches onto periodic orbits), this one
continues a homoclinic orbit directly - a trajectory that leaves the
origin (a saddle equilibrium here, for every rn) along its unstable
manifold and returns to it along its stable manifold, represented on a
truncated, finite time interval (see
saddle_homoclinic_orbit_continuation.py's own docstring for the general
idea, and bifpy.results.HomoclinicOrbit's own docstring for exactly
what "truncated" means).

Run 1 starts from cir.dat (the real demo's own bundled numerical
starting guess, read via run's own dat= parameter, the same mechanism
saddle_node_homoclinic_continuation.py's own docstring explains at
length) and increases the truncation interval to two successively
better approximations (labeled via uzr) of the true, infinite-time
homoclinic orbit at rn=-0.721309.

Run 2 restarts from the better of those two approximations, widening
the set of free parameters to include five of Auto-07p's own HomCont
"test functions" (see the manual's own "Test Functions" section) -
each one, once activated via ipsi, gets its own value written into a
reserved parameter slot (Auto-07p's own IPSI(i)+20 convention) that can
then be continued and labeled via uzr like any other parameter. A zero
of test function i marks a distinct codimension-two homoclinic
singularity; the five activated here (in the manual's own numbering)
are i=2 (a double real leading stable eigenvalue - a saddle-to-saddle-
focus transition), i=4 (a neutral saddle/saddle-focus/bi-focus), i=5 (a
neutrally-divergent saddle-focus), i=9 and i=10 (a local bifurcation -
a real or Hopf eigenvalue crossing zero - decreasing the number of
stable/unstable eigenvalues respectively). This is restart's own
isw=1 ("no branch switch, just continue with a wider set of free
parameters from an already-computed point" - see
tests/test_homcont_restart_continuation.py's own docstring), not a
locus continuation (isw=ISW_SPECIAL_POINT_LOCUS).

Run 3 restarts again, from the first of run 2's own newly-labeled
points, continuing the same branch in the opposite direction (ds<0)
with the same five test functions still monitored.

Every value below matches the real installed Auto-07p (the auto-07p
Debian package) running cir.auto unmodified, to 9+ significant digits
throughout Runs 2 and 3 (run 2 restarts from r1's own UZ2 - the
truncation_length=200 point, the second of uzr's own two targets, not
the first). Within Run 1 itself, the cold start and its own first
dozen or so steps match to 9+ significant digits too (including the
first UZR-labeled point, truncation_length=100); by the second UZR-
labeled point (truncation_length=200, the same point Run 2 restarts
from) and the run's own end point, the underlying orbit's own shape
(its own maximum x) only matches to 3-4 significant digits, though
truncation_length itself keeps matching far more precisely throughout
- a real, if narrow, sensitivity that appears partway through this run
and then stays roughly this size rather than growing further, not a
defect that compounds without bound.

This is not a bifpy bug: c.cir.1's own AUTO-constants (EPSL/EPSU/EPSS,
ITMX/ITNW/NWTN, NTST/NCOL/IAD, DS/DSMIN/DSMAX) match settings_1 below
exactly, and truncation_length/rn - the quantities actually being
continued - keep matching to 9-10 significant digits at every single
labeled point through the end of Run 1, with no growth over the run.
Only the orbit's own maximum x diverges, and only because it is a
maximum over IAD=1's own discrete mesh (141 points, re-adapted every
step, matching the real demo's own IAD=1 exactly): the real demo's own
maximum sits at mesh index 65, this module's own at index 63, about
0.0007 apart in normalized time - the same local peak, sampled at two
adjacent-but-different points on an aggressively re-adapted mesh, not
two different orbits. A maximum sampled from finitely many mesh points
near a sharp peak is inherently sensitive to exactly where those
points land; the underlying continuation itself is not.

Ends by plotting two panels with bifpy.diagrams.bifurcation_diagram.
cir ships no plaut04.rc of its own, and its three runs continue
different icu, with no single axis meaningful across all of them (Run
1's own icu puts truncation_length first and rn second; Runs 2 and 3
both put rn first, followed by the five test functions) - so, unlike
every other demo in this directory, there is no one official view to
match. The left panel plots Run 1 alone (truncation_length against the
L2-norm solution measure), showing the truncated orbit converging
towards the true homoclinic orbit as the interval widens. The right
panel plots Runs 2 and 3 together (rn against the L2-norm solution
measure - Run 3 continues the same branch Run 2 found, in the opposite
direction, so the two runs' own points form one continuous curve),
showing the branch's own turning point near rn=-0.8 where the five
HomCont test functions above are being monitored for a zero crossing.
Neither panel uses stability coloring: bifpy.results.Stability is only
evaluated for the problem types Auto-07p itself evaluates it for (the
equilibrium and periodic-orbit/general-BVP families), not IPS_HOMCONT
(this whole demo's own problem type) - every point on both branches is
results.Stability.NOT_EVALUATED, so there is no genuine per-point
stable/unstable distinction here to color by. PLAUT04's own default
view of this same data (STAB coloring, its own solution.c++/bifurcation.c++
default) instead colors every point by the sign Auto-07p happens to
write into fort.7's own point-number column - for a HomCont run this
reflects the fixed NUNSTAB/NSTAB the run itself was given as an input
(this example's own nunstab=-1, nstab=-1 lets Auto-07p pick, from the
equilibrium's own eigenvalues, once, at the start - a saddle, one
unstable direction, two stable), not a per-point recomputed answer -
coloring="type" is used instead, distinguishing UZ points from the
curve itself.

Run this example with:

    source .venv/bin/activate
    python examples/auto/homoclinic_bifurcation_electronic_circuit.py
"""

import pathlib

import matplotlib.pyplot as plt
import numpy

from bifpy import auto, diagrams, results

CIR_DAT_PATH = pathlib.Path(__file__).parent / "data" / "cir.dat"


def circuit(state, parameters):
    """The circuit's own right-hand side, evaluated at the given state
    (containing x, y, z) and parameters (containing rn, be, ga, r, a3,
    b3, in that order - matching Auto-07p's own cir demo, and identical
    to torus_bifurcation_electronic_oscillator.py's own model).
    """
    x, y, z = state[0], state[1], state[2]
    rn, be, ga, r, a3, b3 = parameters[0], parameters[1], parameters[2], parameters[3], parameters[4], parameters[5]
    return [
        (-(be + rn) * x + be * y - a3 * x ** 3 + b3 * (y - x) ** 3) / r,
        be * x - (be + ga) * y - z - b3 * (y - x) ** 3,
        y,
    ]


def make_jac(icu):
    """Builds the circuit/jac pair's own analytic-derivative half for
    the given icu, matching cir.f90's own DFDU/DFDP exactly - identical
    to torus_bifurcation_electronic_oscillator.py's own make_jac (same
    model), except every icu entry used here (rn, be, and the five
    HomCont test-function slots) already has its own explicit column
    below, so no entry ever falls back to an all-zero column.
    """
    def jac(state, parameters):
        x, y = state[0], state[1]
        rn, be, ga, r, a3, b3 = parameters[0], parameters[1], parameters[2], parameters[3], parameters[4], parameters[5]
        f1 = (-(be + rn) * x + be * y - a3 * x ** 3 + b3 * (y - x) ** 3) / r
        d_equations_d_state = [
            [(-(be + rn) - 3 * a3 * x ** 2 - 3 * b3 * (y - x) ** 2) / r, (be + 3 * b3 * (y - x) ** 2) / r, 0.0],
            [be + 3 * b3 * (y - x) ** 2, -(be + ga) - 3 * b3 * (y - x) ** 2, -1.0],
            [0.0, 1.0, 0.0],
        ]
        column_by_index = {
            1: (-x / r, 0.0, 0.0),
            2: ((-x + y) / r, x - y, 0.0),
            3: (0.0, -y, 0.0),
            4: (-f1 / r, 0.0, 0.0),
            5: (x ** 3 / r, 0.0, 0.0),
            6: ((y - x) ** 3 / r, -(y - x) ** 3, 0.0),
        }
        zero = (0.0, 0.0, 0.0)
        d_equations_d_icu = [
            [column_by_index.get(index, zero)[row] for index in icu]
            for row in range(3)
        ]
        return d_equations_d_state, d_equations_d_icu
    return jac


def starting_point(state, parameters, normalized_time):
    """Sets the model's own parameter values (rn=-0.721309, be=0.6,
    ga=0.0, r=0.6, a3=0.328578, b3=0.933578 - exactly Auto-07p's own
    cir demo's own STPNT), the truncated orbit's own length in time
    (Auto-07p's reserved parameter 11 - see
    bifpy.auto.HOMCONT_ORBIT_LENGTH_INDEX - a first guess of 36.13),
    and the fixed equilibrium's own coordinates (Auto-07p's reserved
    parameters 12-14 - see bifpy.auto.HOMCONT_EQUILIBRIUM_STATE_INDEX -
    the origin, this model's own equilibrium for every rn). be, r, a3,
    b3 and the truncation-length guess are each stored as their own
    nearest single-precision value widened back to double, matching
    cir.f90's own real STPNT exactly: its own literals for these have
    no D0 suffix (unlike rn's own "-0.721309D0", already exact double
    precision as written), so gfortran evaluates each as default REAL
    (32-bit) before ever assigning into the DOUBLE PRECISION PAR array
    - r, a3 and b3 are never themselves continued in any of this
    demo's three runs, so their own few-significant-digit difference
    from their "true" double-precision values persists throughout (be
    does become free from Run 2 onward, so only its own starting
    value here is affected). Does not set state at all: run's own
    dat=CIR_DAT_PATH below supplies the whole orbit's own shape
    instead, the same way saddle_node_homoclinic_continuation.py's own
    starting_point does not either - see that module's own docstring
    for why stpnt is still called even so.
    """
    parameters[0] = -0.721309
    parameters[1] = float(numpy.float32(0.6))
    parameters[2] = 0.0
    parameters[3] = float(numpy.float32(0.6))
    parameters[4] = float(numpy.float32(0.328578))
    parameters[5] = float(numpy.float32(0.933578))
    parameters[auto.HOMCONT_ORBIT_LENGTH_INDEX - 1] = float(numpy.float32(36.13))
    equilibrium_index = auto.HOMCONT_EQUILIBRIUM_STATE_INDEX - 1
    parameters[equilibrium_index] = 0.0
    parameters[equilibrium_index + 1] = 0.0
    parameters[equilibrium_index + 2] = 0.0


def print_points(points, columns):
    for point in points:
        if point.point_type.name == "REGULAR":
            continue
        parameter_values = "  ".join(f"{name}={point.parameters[index]:11.6f}" for name, index in columns)
        print(f"  {point.point_type.name:<18}  label={point.label:<3}  {parameter_values}")


def main():
    base = dict(
        ips=auto.IPS_HOMCONT,      # continuing a homoclinic orbit
        ndim=3,                    # three state variables: x, y, z
        npar=14,                   # must fit the equilibrium's own 3 coordinates (HOMCONT_EQUILIBRIUM_STATE_INDEX + ndim - 1)
        nbc=0, nint=0,             # Auto-07p works these out itself for a HomCont run
        ntst=35, ncol=4, iad=1,    # mesh: 35 intervals, 4 collocation points each, re-adapted every step
        ilp=0,                     # folds are not exercised by this example
        isp=0,                     # nor other special points
        mxbf=0,                    # no automatic branch tracing - matches the real demo's own MXBF=0
        iads=1,                    # let Auto-07p adapt its step size automatically
        itmx=10, itnw=7, nwtn=3,   # Auto-07p's own Newton-iteration tuning constants
        jac=1,                     # use the analytic Jacobian above (make_jac) - matches the real demo's own JAC=1
        rl0=-1e300, rl1=1e300,     # no bound on any free parameter
        a0=-1e300, a1=1e300,       # no bound on the solution measure
        iplt=0,                    # report the L2-norm as the solution measure (Auto-07p's own default)
        nunstab=-1, nstab=-1,      # detect the origin's own stable/unstable manifold dimensions automatically
        iequib=0,                  # the equilibrium is fixed (at the origin, set in starting_point above), not itself continued
        itwist=0,                  # not a twisted homoclinic orbit
    )
    print("Run 1: increasing the truncation interval...")
    settings_1 = dict(
        base, nmx=50, npr=100, iid=1,
        ds=1.0, dsmin=0.0001, dsmax=5.0,
        epsl=1e-7, epsu=1e-7, epss=1e-5,
        istart=1,  # no special action needed for IPS_HOMCONT - matches ISTART's own default (5) exactly for this problem type
    )
    icu_1 = [auto.HOMCONT_ORBIT_LENGTH_INDEX, 1]
    result_1 = auto.run(
        circuit, starting_point, settings_1, icu=icu_1,
        jac=make_jac(icu_1), uzr={auto.HOMCONT_ORBIT_LENGTH_INDEX: [100.0, 200.0]},
        dat=CIR_DAT_PATH,
    )
    branch_1 = result_1.branches[0]
    print_points(branch_1.points, [("truncation_length", 0)])
    # The real demo's own run 2 restarts from r1("UZ2") - the *second*
    # of uzr's own two targets (100.0, then 200.0), not the first.
    uz_points_1 = [p for p in branch_1.points if p.point_type == results.PointType.USER_SPECIFIED_VALUE]
    better_orbit = uz_points_1[1]
    print(f"  -> restarting run 2 from the truncation-length={better_orbit.parameters[0]:.1f} orbit above\n")

    print("Run 2: widening the free parameters to five HomCont test functions...")
    icu_2 = [1, 2, 22, 24, 25, 29, 30]
    test_function_columns = [("rn", 0), ("be", 1), ("psi2", 2), ("psi4", 3), ("psi5", 4), ("psi9", 5), ("psi10", 6)]
    settings_2 = dict(
        base, nmx=100, npr=100, iid=2,
        ds=0.01, dsmin=0.0001, dsmax=0.01,
        epsl=1e-7, epsu=1e-7, epss=1e-5,
    )
    result_2 = auto.restart(
        circuit, settings_2, icu=icu_2, jac=make_jac(icu_2),
        restart_point=better_orbit, isw=1,
        uzr={2: [0.01, -0.01], 22: 0.0, 24: 0.0, 25: 0.0, 29: 0.0, 30: 0.0},
        ipsi=[2, 4, 5, 9, 10],
    )
    branch_2 = result_2.branches[0]
    print_points(branch_2.points, test_function_columns)
    first_uz = next(p for p in branch_2.points if p.point_type == results.PointType.USER_SPECIFIED_VALUE)
    print()

    print("Run 3: continuing the same branch in the opposite direction...")
    settings_3 = dict(
        base, nmx=27, npr=50, iid=2,
        ds=-0.01, dsmin=0.0001, dsmax=0.02,
        epsl=1e-6, epsu=1e-6, epss=1e-4,
    )
    result_3 = auto.restart(
        circuit, settings_3, icu=icu_2, jac=make_jac(icu_2),
        restart_point=first_uz, isw=1,
        uzr={22: 0.0, 24: 0.0, 25: 0.0, 29: 0.0, 30: 0.0},
        ipsi=[2, 4, 5, 9, 10],
    )
    print_points(result_3.branches[0].points, test_function_columns)

    fig, (left_axes, right_axes) = plt.subplots(1, 2, figsize=(14, 7))
    diagrams.bifurcation_diagram(branch_1, x=0, y="solution_measure", ax=left_axes)
    left_axes.set_xlabel("truncation length")
    left_axes.set_ylabel("L2-norm (solution measure)")
    left_axes.set_title("Run 1: converging to the true homoclinic orbit")

    all_branches = list(result_2.branches) + list(result_3.branches)
    diagrams.bifurcation_diagram(all_branches, x=0, y="solution_measure", ax=right_axes)
    right_axes.set_xlabel("rn")
    right_axes.set_ylabel("L2-norm (solution measure)")
    right_axes.set_title("Runs 2+3: HomCont test functions along the branch")

    fig.suptitle("cir: homoclinic bifurcation in an electronic circuit")
    plt.show()


if __name__ == "__main__":
    main()
