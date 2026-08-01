"""Continuing Bratu's equation lifted to allow complex-valued
solutions, finding the pitchfork bifurcation where a genuinely complex
branch splits off the real one, then branch-switching onto both legs
of that complex branch - with bifpy's Auto Python API (bifpy.auto).

This is a direct port of Auto-07p's own "ezp" demo (see
examples/auto/README.md for the full demo correspondence table) - same
model, boundary conditions, and settings as the real demo's own
ezp.f90/c.ezp/ezp.auto three-run script. The real demo's own equations
file declares its two state variables as Fortran COMPLEX(KIND(1.0D0))
values, letting it write the model directly in complex arithmetic;
bifpy has no complex-valued state, so this port instead writes the
same equations as an explicit real system of twice the dimension - the
same real/imaginary-part expansion Auto-07p's own Fortran runtime
performs anyway, since COMPLEX(KIND(1.0D0)) is stored as two
consecutive REAL(8) values and Auto-07p's own numerics (collocation,
Newton's method, branch-point detection) never operate on it as
anything other than that flat 4-vector of reals.

The complex model is:

    u1' = u2
    u2' = -p1 * exp(u1)

with boundary conditions u1(0) = 0, u1(1) = 0 - u1, u2 complex, p1
real. Writing u1 = x1 + i*y1 and u2 = x2 + i*y2 (real and imaginary
parts) and expanding exp(u1) = exp(x1)*(cos(y1) + i*sin(y1)) gives the
real, four-component system this module's own model function computes:

    x1' = x2
    y1' = y2
    x2' = -p1 * exp(x1) * cos(y1)
    y2' = -p1 * exp(x1) * sin(y1)

with boundary conditions x1(0) = 0, y1(0) = 0, x1(1) = 0, y1(1) = 0.
Setting y1 = y2 = 0 identically recovers exactly
bratu_equation_fold_continuation.py's own real Bratu's-equation model
(x1'' = -p1*exp(x1)) - the manual's own point (Auto-07p's manual, "ezp:
Complex Bifurcation in a BVP") is that the real fold on that trivial
real branch is not really a fold at all once genuinely complex
solutions are allowed: it is a pitchfork bifurcation, and a second,
honestly complex branch splits off there (Henderson & Keller, 1990).
This first run below continues exactly the real branch (y1 = y2 = 0
throughout) and finds that pitchfork as a Auto-07p's ordinary
BRANCH_POINT, at the same location as bratu_equation_fold_continuation.py's
own closed-form fold value.

The second and third runs each branch-switch (ISW=-1) from that one
branch point, in opposite directions (DS=+0.1 and DS=-0.1
respectively, matching the real demo's own two follow-up runs) onto
the complex branch - on which y1 and y2 are genuinely nonzero. A
subtlety worth being explicit about, since it drove a genuine bifpy
fix: branch-switching at a point that lies exactly on an invariant
subspace (y1 = y2 = 0 here) needs some genuine numerical asymmetry to
"pick a side" - Auto-07p's own restart mechanism always round-trips a
point's state through its own fort.8 file, written at a fixed 11
significant digits (FORMAT ES19.10E3, auto/src/bvp.f90's own WRTBV8),
even within a single interactive session; that fixed-precision
round-trip is where the tiny asymmetry allowing this exact
pitchfork's own branch-switch to succeed at all actually comes from.
bifpy.auto._parsing's own restart-file writer used to write full
Python double precision instead (repr(), ~17 significant digits),
which is normally a strictly more faithful choice - except here, where
it silently suppressed exactly the round-off Auto-07p's own restart
depends on, leaving both of this run's own branch-switch attempts
stuck exactly on the real branch. See bifpy.auto._parsing._restart_float's
own docstring for the fix (matching Auto-07p's own ES19.10E3 precision
instead of repr()) and how it was found.

Every value below matches the real installed Auto-07p (the auto-07p
Debian package) running ezp.auto unmodified.

Ends by plotting all three runs together with bifpy.diagrams.bifurcation_diagram,
matching the real demo's own default PLAUT04 view exactly (confirmed
directly in its own plaut04.rc, shipped alongside ezp.f90/c.ezp): a 2D
bifurcation diagram ("3D = No"), "X/Y Axis Bifurcation = 0, 1" - p1
against the L2-norm solution measure. That same plaut04.rc also asks
for its own label-based coloring ("Coloring Method = -2"), the same
PLAUT04 bifurcation-diagram bug bratu_equation_fold_continuation.py's
own docstring already covers (its own real fold, from the same
underlying Bratu's equation, sits at the same closed-form value this
demo's own pitchfork does) - this example uses coloring="type" instead,
for the same reason: IPS_GENERAL_BVP has no evaluated stability, so
every point here is results.Stability.NOT_EVALUATED. The complex
branch's own two legs (Runs 2 and 3) share the same L2-norm at every
p1 (the model's own symmetry under y1,y2 -> -y1,-y2 - see this
module's own docstring), so they draw as one visually indistinguishable
curve here, exactly as PLAUT04's own rendering shows too.

Run this example with:

    source .venv/bin/activate
    python examples/auto/complex_bratu_pitchfork_continuation.py
"""

import math

import matplotlib.pyplot as plt

from bifpy import auto, diagrams


def complex_bratu_equation(state, parameters):
    """The real, four-component expansion of the complex model this
    module's own docstring derives: state holds (x1, y1, x2, y2) - the
    real and imaginary parts of u1 and u2 - and parameters holds p1
    (always real).
    """
    x1, y1, x2, y2 = state
    p1 = parameters[0]
    exp_x1 = math.exp(x1)
    return [x2, y2, -p1 * exp_x1 * math.cos(y1), -p1 * exp_x1 * math.sin(y1)]


def starting_point(state, parameters, normalized_time):
    """Sets bifpy's starting point: the trivial solution u1 = u2 = 0
    (real and imaginary parts all zero), at p1 = 0 - exactly Auto-07p's
    own ezp demo's own STPNT.
    """
    parameters[0] = 0.0
    state[0] = state[1] = state[2] = state[3] = 0.0


def boundary_conditions(state_at_left, state_at_right, parameters):
    """x1(0) = 0, y1(0) = 0 (u1(0) = 0, real and imaginary parts both)
    and x1(1) = 0, y1(1) = 0 (u1(1) = 0, likewise) - matching Auto-07p's
    own ezp demo's own BCND.
    """
    return [state_at_left[0], state_at_left[1], state_at_right[0], state_at_right[1]]


def print_points(points):
    for point in points:
        if point.point_type.name == "REGULAR":
            continue
        p1 = point.parameters[0]
        x1, y1, x2, y2 = point.state
        print(f"  {point.point_type.name:<20}  label={point.label:<3}  p1={p1:10.6f}  "
              f"max(x1,y1,x2,y2)=({x1:.6f}, {y1:.6f}, {x2:.6f}, {y2:.6f})")


def main():
    settings = dict(
        ips=auto.IPS_GENERAL_BVP,  # continuing solutions of a general two-point boundary value problem
        ndim=4,                    # four real state variables: x1, y1, x2, y2 (real/imaginary parts of u1, u2)
        npar=1,                    # the model has one real parameter: p1
        nbc=4,                     # four boundary conditions: x1(0), y1(0), x1(1), y1(1) all zero
        nint=0,                    # no integral constraints
        nmx=50,                    # stop after at most 50 computed points (per run)
        ntst=5, ncol=4, iad=3,     # mesh discretization settings
        ilp=0,                     # do not detect folds - matches the real demo's own c.ezp exactly; without this, Auto-07p classifies the pitchfork itself as a FOLD instead of a BRANCH_POINT
        isp=2,                     # detect every kind of special point Auto-07p knows about, including branch points
        mxbf=10,                   # max branch points to auto-trace from a branch point; positive traces mxbf in both directions, negative traces abs(mxbf) in one
        iads=1,                    # let Auto-07p adapt its step size automatically
        itmx=8, itnw=5, nwtn=3,    # Auto-07p's own Newton-iteration tuning constants
        jac=0,                     # let Auto-07p compute the equations' Jacobian itself
        dsmin=0.001, dsmax=1.0,    # allowed range for the (adapted) step size
        rl0=-1e300, rl1=1e300,     # no bound beyond uzstop below
        a0=-1e300, a1=1e300,       # no bound on the solution measure
        epsl=1e-7, epsu=1e-7, epss=1e-4,  # convergence tolerances
        iid=2,                     # write regular diagnostic output to fort.9
        iplt=0,                    # report the L2-norm as the solution measure (Auto-07p's own default)
    )

    print("Run 1: continuing the real (trivial-imaginary-part) branch in p1...")
    result_1 = auto.run(
        complex_bratu_equation, starting_point, dict(settings, ds=0.1), icu=[1],
        bcnd=boundary_conditions, uzr={1: [2.0, 5.0]}, uzstop={1: 6.0},
    )
    print_points(result_1.branches[0].points)
    branch_point = next(
        point for point in result_1.branches[0].points
        if point.point_type == auto.PointType.BRANCH_POINT
    )

    print("\nRun 2: branch-switching onto the complex branch's own first leg (DS=+0.1)...")
    result_2 = auto.restart(
        complex_bratu_equation, dict(settings, ds=0.1), icu=[1], restart_point=branch_point,
        isw=-1, bcnd=boundary_conditions, uzr={1: [2.0, 5.0]}, uzstop={1: 6.0},
    )
    print_points(result_2.branches[0].points)

    print("\nRun 3: branch-switching onto the complex branch's own second leg (DS=-0.1)...")
    result_3 = auto.restart(
        complex_bratu_equation, dict(settings, ds=-0.1), icu=[1], restart_point=branch_point,
        isw=-1, bcnd=boundary_conditions, uzr={1: [2.0, 5.0]}, uzstop={1: 6.0},
    )
    print_points(result_3.branches[0].points)

    ax = diagrams.bifurcation_diagram(result_1, x=0, y="solution_measure")
    for result in (result_2, result_3):
        diagrams.bifurcation_diagram(result, x=0, y="solution_measure", ax=ax, legend=False)
    ax.set_xlabel("p1")
    ax.set_ylabel("L2-norm (solution measure)")
    ax.set_title("ezp: complex Bratu's equation pitchfork")
    plt.show()


if __name__ == "__main__":
    main()
