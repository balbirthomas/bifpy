"""Continuing the trivial equilibrium of the Lorenz equations,
following bifpy's own automatic branch-switch onto its two symmetric
nontrivial equilibria, then branch-switching again from each of their
own Hopf bifurcations onto the periodic orbits that bifurcate there -
with bifpy's Auto Python API (bifpy.auto).

This is a direct port of Auto-07p's own "lrz" demo (see
examples/auto/README.md for the full demo correspondence table) - same
model, parameter names/order, and continuation settings as the real
demo's own lrz.f90/c.lrz, following the same three-run structure as its
own lrz.auto, and using c.lrz's own parnames/unames AUTO-constants (so
icu and every parameter/state value below is addressed by name - "rho",
"beta", "sigma", "x", "y", "z"). Unlike hopf_branch_switching.py (a
different, textbook model chosen there for a Hopf point with an exact
closed-form answer),
this is Auto-07p's own most famous example, the Lorenz equations
themselves (Lorenz, "Deterministic Nonperiodic Flow", Journal of the
Atmospheric Sciences, 1963):

    x' = sigma*(y - x)
    y' = rho*x - y - x*z
    z' = x*y - beta*z

with the classic parameters sigma = 10, beta = 8/3, and rho as the
single free parameter continued below (matching the real demo's own
STPNT and c.lrz exactly).

The origin (x, y, z) = (0, 0, 0) is an equilibrium for every rho. Its
Jacobian there is block-triangular: z decouples with eigenvalue -beta
(always stable), while the (x, y) block

    [ -sigma    sigma ]
    [   rho      -1   ]

has trace -(sigma+1) (always negative) and determinant
sigma*(1 - rho), which changes sign at exactly rho = 1 - not a Hopf
bifurcation (no complex pair crosses the imaginary axis; both
eigenvalues stay real throughout) but a **BRANCH_POINT**: the model's
own (x, y, z) -> (-x, -y, z) symmetry makes rho = 1 a pitchfork,
where two new, mutually mirror-image equilibria (the "left" and
"right" wings of the Lorenz attractor's own butterfly shape) branch off
from the origin. bifpy's automatic branch-switching (the same
mechanism logistic_map_period_doubling.py's own trivial/nontrivial
switch demonstrates, driven by settings["mxbf"] - see its own
docstring) follows both of these automatically, without any explicit
restart call.

Each nontrivial wing, in turn, loses stability in a genuine Hopf
bifurcation - a complex-conjugate eigenvalue pair crossing the
imaginary axis - at the closed-form value

    rho_H = sigma*(sigma + beta + 3) / (sigma - beta - 1)

(Lorenz's own value, exactly 24 + 21/28 = 24.736843... for the classic
sigma=10, beta=8/3 - see Strogatz's "Nonlinear Dynamics and Chaos",
section 9.4, or Kuznetsov's "Elements of Applied Bifurcation Theory"
for the derivation). Both wings reach it at the *same* rho, by the
same symmetry that made them mirror images to begin with - two
distinct HOPF_BIFURCATION points, not one, each restarted from
separately below (matching the real demo's own two branch-switch
runs, one per wing).

Branch-switching onto the periodic orbits bifurcating from each Hopf
point (the same restart/ISW_HOPF_TO_PERIODIC_ORBIT
technique hopf_branch_switching.py already establishes) reveals one of
the Lorenz system's own most famous features: continued towards
*decreasing* rho, the bifurcating periodic orbit's own period grows
without bound as rho approaches approximately 13.9265 - not because
bifpy's own continuation fails, but because the orbit itself is
approaching a homoclinic connection to the origin (a periodic orbit of
literally infinite period, its trajectory spending ever-longer stretches
near the unstable origin before closing up) - the same
"homoclinic explosion" associated with the onset of the Lorenz
attractor's own chaotic dynamics as rho increases back through this
range. This is Auto-07p's own real, numerically delicate behavior to
reproduce faithfully (see AGENTS.md's Design Principle), not a defect -
every value below matches the real installed Auto-07p running
lrz.auto unmodified, digit for digit.

Ends by plotting five curves together with bifpy.diagrams.bifurcation_diagram,
matching the real demo's own default PLAUT04 view exactly (confirmed
directly in its own plaut04.rc, shipped alongside lrz.f90/c.lrz.*): a
2D bifurcation diagram ("3D = No"), "X/Y Axis Bifurcation = 0, 2" - rho
against x (Auto-07p's own raw bifurcation-diagram column 2 is the
state variable U(1)/MAX U(1), i.e. x here, resolved below by its own
registered unames name instead), colored by curve number
(coloring="curve" - plaut04.rc's own "Coloring Method = -4"), not
stability: unlike most demos in this directory, this is the real
demo's own deliberate, working choice (no known PLAUT04 bug involved,
unlike nonlinear_ode_eigenvalue_branch_switching.py's own coloring="branch"
fallback), reproduced directly rather than overridden with this
directory's own usual stability-coloring default. result.branches[1]
(nontrivial_branch below) actually holds *both* symmetric wings
concatenated into one branch object (two HOPF_BIFURCATION points, two
END_POINTs - Auto-07p's own automatic branch-switching traces one
wing, reaches its own end point, then starts the next from the same
BRANCH_POINT, all under one branch_number) - split at the first
END_POINT below into two separate curves for plotting, matching
PLAUT04's own rendering (no line connecting the two wings) rather than
drawing one continuous curve through a jump that was never physically
there.

Run this example with:

    source .venv/bin/activate
    python examples/auto/lorenz_equations_hopf_continuation.py
"""

import matplotlib.pyplot as plt

from bifpy import auto, diagrams

SIGMA = 10.0
BETA = 8.0 / 3.0


def lorenz_equations(state, parameters):
    """The right-hand side of the Lorenz equations, evaluated at the
    given state (containing x, y, z) and parameters (containing rho,
    beta and sigma, in that order - matching Auto-07p's own lrz demo).
    """
    x, y, z = state[0], state[1], state[2]
    rho, beta, sigma = parameters[0], parameters[1], parameters[2]
    return [
        sigma * (y - x),
        rho * x - y - x * z,
        x * y - beta * z,
    ]


def starting_point(state, parameters, normalized_time):
    """Sets bifpy's starting point: the origin, at rho = 0 (beta, sigma
    fixed at their classic values) - exactly Auto-07p's own lrz demo's
    own STPNT. normalized_time is not meaningful for an equilibrium -
    this example does not use it.
    """
    parameters[0] = 0.0
    parameters[1] = BETA
    parameters[2] = SIGMA
    state[0] = state[1] = state[2] = 0.0


def closed_form_hopf_rho():
    return SIGMA * (SIGMA + BETA + 3) / (SIGMA - BETA - 1)


def main():
    # Matches the real demo's own c.lrz: parnames = {1:'rho', 2:'beta',
    # 3:'sigma'}, unames = {1:'x', 2:'y', 3:'z'}.
    parnames = {1: "rho", 2: "beta", 3: "sigma"}
    unames = {1: "x", 2: "y", 3: "z"}

    equilibrium_settings = dict(
        ips=auto.IPS_EQUILIBRIUM,  # continuing equilibria of a system of ODEs
        ndim=3,                    # three state variables: x, y, z
        npar=3,                    # the model has three parameters: rho, beta, sigma
        nmx=50,                    # stop after at most 50 computed points
        ntst=35, ncol=4, iad=3,    # unused for an equilibrium; Auto-07p's own defaults
        ilp=0,                     # this model has no folds along the trivial/nontrivial branches
        isp=2,                     # detect every kind of special point Auto-07p knows about
        mxbf=10,                   # max branch points to auto-trace from a branch point; positive traces mxbf in both directions, negative traces abs(mxbf) in one
        iads=1,                    # let Auto-07p adapt its step size automatically
        itmx=8, itnw=7, nwtn=3,    # Auto-07p's own Newton-iteration tuning constants
        jac=0,                     # let Auto-07p compute the equations' Jacobian itself
        ds=0.1,                    # initial step size along the branch
        dsmin=0.01, dsmax=5.0,     # allowed range for the (adapted) step size
        rl0=-1e300, rl1=30.0,      # stop once rho exceeds 30 - matches c.lrz's own UZSTOP below
        a0=-1e300, a1=1e300,       # no bound on the solution measure
        epsl=1e-7, epsu=1e-7, epss=1e-4,  # convergence tolerances
        iid=2,                     # write regular diagnostic output to fort.9
        iplt=0,                    # report the L2-norm as the solution measure (Auto-07p's own default)
    )

    print("Continuing the trivial equilibrium in rho...")
    result = auto.run(
        lorenz_equations, starting_point, equilibrium_settings, icu=["rho"],
        uzstop={"rho": 30.0}, parnames=parnames, unames=unames,
    )

    trivial_branch = result.branches[0]
    branch_point = next(
        point for point in trivial_branch.points
        if point.point_type == auto.PointType.BRANCH_POINT
    )
    print(
        f"Trivial branch: branch point (pitchfork) at rho = "
        f"{branch_point.parameters['rho']:.6f} (exact: 1) - Auto-07p's own "
        f"automatic branch-switching follows both nontrivial wings "
        f"bifurcating from it below.\n"
    )

    nontrivial_branch = result.branches[1]
    hopf_points = [
        point for point in nontrivial_branch.points
        if point.point_type == auto.PointType.HOPF_BIFURCATION
    ]
    print(
        f"Nontrivial branch: {len(hopf_points)} Hopf bifurcations found, "
        f"both at rho = {hopf_points[0].parameters['rho']:.6f} "
        f"(exact: {closed_form_hopf_rho():.6f}) - one per symmetric wing:"
    )
    for index, hopf in enumerate(hopf_points, start=1):
        x, y, z = hopf.state
        print(f"  wing {index}: (x, y, z) = ({x:.6f}, {y:.6f}, {z:.6f})")
    print()

    periodic_orbit_settings = dict(equilibrium_settings)
    periodic_orbit_settings["ips"] = auto.IPS_PERIODIC_ORBIT
    periodic_orbit_settings["nmx"] = 35
    periodic_orbit_settings["ds"] = 0.5
    # "PERIOD" is Auto-07p's own reserved name for the period slot
    # (see bifpy.auto._capi.PERIOD_INDEX) - it resolves the same way
    # here as it does in the real demo's own c.lrz.2/c.lrz.3
    # ICP = ['rho', 'PERIOD'], with no separate registration needed.
    icu = ["rho", "PERIOD"]

    orbit_branches = []
    for index, hopf in enumerate(hopf_points, start=1):
        print(f"Branch-switching onto the periodic orbits bifurcating from wing {index}'s own Hopf point...")
        orbits = auto.restart(
            lorenz_equations, periodic_orbit_settings, icu=icu,
            restart_point=hopf, isw=auto.ISW_HOPF_TO_PERIODIC_ORBIT,
            parnames=parnames, unames=unames,
        )
        orbit_branches.extend(orbits.branches)
        points = orbits.branches[0].points
        print(f"Computed {len(points)} points; rho decreases towards a homoclinic explosion as the period grows:\n")
        print(f"{'rho':>10}  {'max x':>10}  {'max y':>10}  {'max z':>10}  {'period':>12}")
        # point.parameters has one entry per icu (rho, then the
        # period, matching icu=['rho', 'PERIOD'] above), while
        # point.state already holds each state variable's own largest
        # value anywhere on the orbit's mesh (Auto-07p's own "MAX U(i)"
        # columns) - see SolutionPoint.state's own docstring. The
        # period slot itself has no registered name here (parnames
        # only names rho/beta/sigma, matching the real demo's own
        # c.lrz - "PERIOD" is a special *input* resolution fallback,
        # not an output name), so it is still read by position.
        for point in list(points[::4]) + [points[-1]]:
            rho, period = point.parameters["rho"], point.parameters[1]
            max_x, max_y, max_z = point.state
            print(f"{rho:10.6f}  {max_x:10.6f}  {max_y:10.6f}  {max_z:10.6f}  {period:12.6f}")
        print()

    # nontrivial_branch holds both wings concatenated - split at the
    # first END_POINT (see this module's own docstring above).
    first_end_index = next(
        index for index, point in enumerate(nontrivial_branch.points)
        if point.point_type == auto.PointType.END_POINT
    )
    wing_1 = nontrivial_branch[:first_end_index + 1]
    wing_2 = nontrivial_branch[first_end_index + 1:]

    ax = diagrams.bifurcation_diagram(
        [trivial_branch, wing_1, wing_2] + orbit_branches, x="rho", y="x",
        coloring="curve",
        color_list=["#000000", "#D55E00", "#009E73", "#0072B2", "#F0E442"],
    )
    ax.set_xlabel("rho")
    ax.set_ylabel("x")
    ax.set_title("lrz: Lorenz equations Hopf continuation")
    plt.show()


if __name__ == "__main__":
    main()
