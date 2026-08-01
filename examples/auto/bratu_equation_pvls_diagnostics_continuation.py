"""Continuing Bratu's equation's own solution family, recording four
derived diagnostic quantities into otherwise-unused parameter slots at
every computed point, purely for output and `uzr` labeling - with
bifpy's Auto Python API (bifpy.auto).

This is a direct port of Auto-07p's own "pvl" demo (see
examples/auto/README.md for the full demo correspondence table) - same
model, boundary conditions, and settings as the real demo's own single
run (pvl.f90/c.pvl/pvl.auto). The model itself is exactly
bratu_equation_fold_continuation.py's own Bratu's-equation demo (`exp`)
- pvl exists specifically to demonstrate `pvls`, not a different
equation - see that module's own docstring for the model and its own
closed-form fold value.

Auto-07p's own manual is explicit that a value `pvls` sets is a
"solution measure" for output purposes only, never a genuine
continuation unknown - `food_chain_periodic_orbit_pvls_bound.py`'s own
docstring already establishes the general mechanism
(`extras.getp`, Auto-07p's own real `GETP` function, not a Python
reimplementation). This demo's own `icu` lists four such measures
alongside lambda (the one real free parameter) purely so Auto-07p
prints their values and lets `uzr` label specific ones - Auto-07p's
own `NICP` (here 5, `len(icu)`) can exceed the problem's own real
number of free parameters (here 1, from `NBC - NDIM + 1`) for exactly
this reason.

The four measures (Auto-07p's own PAR(2)-PAR(5)) are:

    PAR(2): the L2-norm of u (extras.getp('NRM', 1))
    PAR(3): the minimum of v = u' (extras.getp('MIN', 2))
    PAR(4): the value of v at the left boundary (extras.getp('BV0', 2))
    PAR(5): the same left-boundary value of v, computed a different
            way - reading state[0][1] directly (the whole orbit's own
            mesh is already available as a 2-D array for a general
            BVP, one row per mesh point - see bifpy.auto._worker's own
            module docstring on pvls - so no bifpy equivalent of
            Auto-07p's own GETP-based GETU2 helper is needed here: the
            real demo's own "another method" is simply direct mesh
            indexing, already how this project's own pvls callbacks
            work by default)

PAR(3) and PAR(4) are always exact negatives of each other below,
since Bratu's equation's own solution is symmetric about the domain's
own midpoint (u(x) = u(1-x)), so v's own minimum (at the right
boundary) is the negative of its value at the left boundary.

Every value below matches the real installed Auto-07p (the auto-07p
Debian package) running pvl.auto unmodified.

Ends by plotting the solution family with bifpy.diagrams.bifurcation_diagram:
lambda (icu[0], PAR(1) - pvl's own c.pvl registers no parnames for it,
unlike exp's own c.exp) against the solution measure - the same axis
choice bratu_equation_fold_continuation.py's own docstring already
establishes directly from exp's own real plaut04.rc, reused here since
pvl ships no plaut04.rc of its own but continues the exact same
model/equation.

Run this example with:

    source .venv/bin/activate
    python examples/auto/bratu_equation_pvls_diagnostics_continuation.py
"""

import math

import matplotlib.pyplot as plt

from bifpy import auto, diagrams


def bratu_equation(state, parameters):
    """Bratu's equation, written as a first-order system: the state
    holds u (the solution) and v (its derivative); parameters holds
    lambda (matching bratu_equation_fold_continuation.py's own
    identical model).
    """
    u, v = state[0], state[1]
    lam = parameters[0]
    return [v, -lam * math.exp(u)]


def starting_point(state, parameters, normalized_time):
    """Sets bifpy's starting point: the trivial solution u = 0 (which
    solves Bratu's equation exactly whenever lambda = 0) - exactly
    Auto-07p's own pvl demo's own STPNT.
    """
    parameters[0] = 0.0
    state[0] = 0.0
    state[1] = 0.0


def boundary_conditions(state_at_left, state_at_right, parameters):
    """u = 0 at both ends of the domain - matching Auto-07p's own pvl
    demo's own BCND (the same boundary conditions
    bratu_equation_fold_continuation.py's own docstring already
    explains).
    """
    return [state_at_left[0], state_at_right[0]]


def record_diagnostics(state, parameters, extras):
    """Records the four solution measures described in this module's
    own docstring into PAR(2)-PAR(5) - matching Auto-07p's own pvl
    demo's own PVLS exactly. These are output-only: nothing here feeds
    back into bratu_equation or boundary_conditions above.
    """
    parameters[1] = extras.getp("NRM", 1)
    parameters[2] = extras.getp("MIN", 2)
    parameters[3] = extras.getp("BV0", 2)
    parameters[4] = state[0][1]


def print_points(points):
    for point in points:
        if point.point_type.name == "REGULAR":
            continue
        lam, nrm, v_min, v_left, v_left_direct = point.parameters
        print(f"  {point.point_type.name:<20}  label={point.label:<3}  lambda={lam:10.6f}  "
              f"norm(u)={nrm:10.6f}  min(v)={v_min:11.6f}  v(0)={v_left:10.6f}  "
              f"v(0) [direct]={v_left_direct:10.6f}  max(u,v)=({point.state[0]:.6f}, {point.state[1]:.6f})")


def main():
    settings = dict(
        ips=auto.IPS_GENERAL_BVP,  # continuing solutions of a general two-point boundary value problem
        ndim=2,                    # two state variables: u, v
        npar=6,                    # the model has one real parameter (lambda) plus four PVLS-recorded diagnostics
        nbc=2,                     # two boundary conditions: u(0)=0, u(1)=0
        nint=0,                    # no integral constraints
        nmx=50,                    # stop after at most 50 computed points
        ntst=5, ncol=4, iad=3,     # mesh discretization settings
        ilp=1,                     # detect folds - this branch has one
        isp=1,                     # detect branch points and folds
        mxbf=10,                   # max branch points to auto-trace from a branch point; positive traces mxbf in both directions, negative traces abs(mxbf) in one
        iads=1,                    # let Auto-07p adapt its step size automatically
        itmx=8, itnw=5, nwtn=3,    # Auto-07p's own Newton-iteration tuning constants
        jac=0,                     # let Auto-07p compute the equations' Jacobian itself
        ds=0.01,                   # initial step size along the branch
        dsmin=0.001, dsmax=1.0,    # allowed range for the (adapted) step size
        rl0=-1e300, rl1=1e300,     # no bound on lambda
        a0=-1e300, a1=1e300,       # no bound on the solution measure
        epsl=1e-6, epsu=1e-6, epss=1e-4,  # convergence tolerances
        iid=2,                     # write regular diagnostic output to fort.9
        iplt=0,                    # report the L2-norm as the solution measure (Auto-07p's own default)
    )

    print("Continuing the solution branch in lambda, recording four PVLS diagnostics alongside it...")
    result = auto.run(
        bratu_equation, starting_point, settings, icu=[1, 2, 3, 4, 5],
        bcnd=boundary_conditions, pvls=record_diagnostics, uzr={1: 2.0, 2: 3.0, 4: 5.0},
    )
    print_points(result.branches[0].points)

    ax = diagrams.bifurcation_diagram(result, x=0, y="solution_measure")
    ax.set_xlabel("lambda")
    ax.set_title("pvl: Bratu's equation, PVLS diagnostics")
    plt.show()


if __name__ == "__main__":
    main()
