"""Continuing fixed points of the logistic map with bifpy's Auto
Python API (bifpy.auto), and following its route to chaos through
successive period-doubling bifurcations.

This is a direct port of Auto-07p's own "log" demo (see
examples/auto/README.md for the full demo correspondence table) - the
first bifpy example for IPS_MAP, Auto-07p's problem type for fixed
points of discrete dynamical systems (maps): systems that jump from
one state directly to the next, u^(k+1) = f(u^(k), p), rather than
flowing continuously in time the way an equation of motion does (see
equilibrium_continuation.py for that other case). It also uses the
real demo's own c.log parnames/unames AUTO-constants, so icu and every
parameter/state value below is addressed by name ("mu", "x").

The model is the logistic map, a textbook population-growth model
where a species' population next year is proportional to how much of
its resource-limited capacity it used this year:

    u^(k+1) = mu * u^(k) * (1 - u^(k))

func below returns this next value directly, u^(k+1) - not a
residual, unlike every other problem type bifpy supports. Auto-07p's
own maps.f90 (its FNDS subroutine) subtracts u^(k) internally to form
the actual equation it solves for a fixed point, f(u, p) - u = 0.

u = 0 (population stays extinct) is a fixed point for every mu (the
population's own growth rate); its multiplier - the map's own Jacobian
at that point, here just its scalar derivative - is exactly mu, so it
loses stability in a transcritical (branch point) bifurcation exactly
at mu = 1 (below replacement rate, extinction is the only stable
outcome; above it, a nonzero population becomes the stable one).
Auto-07p automatically switches onto that nontrivial family of fixed
points at this point (see below), which has the closed form
u* = 1 - 1/mu, with multiplier mu * (1 - 2*u*) = 2 - mu.

That nontrivial family loses its own stability, in turn, in a
period-doubling bifurcation exactly at mu = 3 (multiplier
2 - 3 = -1): beyond this point the population no longer settles onto
a single value but alternates between two, then, at a second
period-doubling, four, then eight, and so on - the logistic map's
famous period-doubling route to chaos. Following the real demo's own
log.auto exactly, this example branch-switches through five more
successive period-doublings this way (ISW=-1 from each one in turn,
onto the next), estimating the Feigenbaum constant from the ratio of
consecutive mu-gaps between them - Feigenbaum's own celebrated 1975
result that this ratio converges to approximately 4.6692, the same
universal constant for every period-doubling route to chaos, not just
this one map.

Run 1's own icu/ilp/mxbf direct Auto-07p to detect and automatically
follow bifurcating families it discovers (see
bifpy.auto._capi.BifpySettings's own ilp/mxbf documentation), so that
one run() call returns *two* branches on its own: the trivial fixed
point's own family (where the transcritical bifurcation is found), and
the nontrivial family Auto-07p automatically switches onto there
(where the first period-doubling bifurcation is found) - this is
Auto-07p's own built-in behavior for this problem type, not bifpy's
own restart machinery. Every period-doubling after the first needs an
explicit restart instead (see hopf_branch_switching.py for the same
explicit-restart idea applied to a Hopf point) - mxbf's own automatic
switching is specific to genuine branch points (BP), not
period-doublings (PD), which is why Run 1 does not also auto-follow
onto the period-4 family on its own.

Every value below matches the real installed Auto-07p (the auto-07p
Debian package) running log.auto unmodified - including SP=['BP0'] in
the real demo's own loop (Auto-07p's own STOP AUTO-constant, "SP" one
of its own two accepted spellings): traced directly in Auto-07p's own
source (src/support.f90's own STOPPED function), a stop count of
exactly 0 can never satisfy its own "COUNTS(NTY) > 0" trigger
condition, so STOP=['BP0']/SP=['BP0'] is a genuine no-op in every
Auto-07p version, not a bifpy limitation to work around - omitted
below with no effect on the result.

Run this example with:

    source .venv/bin/activate
    python examples/auto/logistic_map_period_doubling.py
"""

import matplotlib.pyplot as plt

from bifpy import auto, diagrams

# PLAUT04's own default stable/unstable colors (see chemical_reaction_chain_hopf_continuation.py's own docstring)
STABLE_COLOR = "#012169"
UNSTABLE_COLOR = "#C8102E"


def logistic_map(state, parameters):
    """The logistic map's next iterate, u^(k+1) = mu*u^(k)*(1-u^(k)),
    evaluated at the given state (containing u^(k)) and parameters
    (containing mu) - returned directly, not as a residual (see this
    module's own docstring for why that is still correct for
    IPS_MAP).
    """
    u = state[0]
    mu = parameters[0]
    return [mu * u * (1 - u)]


def jac(state, parameters):
    """The logistic_map/jac pair's own analytic-derivative half,
    matching log.f90's own DFDU/DFDP exactly - matches the real demo's
    own JAC=1. A plain function, not an icu-parameterized factory the
    way most other examples' own jac-building code is (see, for
    example, torus_bifurcation_electronic_oscillator.py's own
    make_jac(icu)): this model has exactly one parameter, mu, which is
    also icu's only possible entry, so d_equations_d_icu always has
    exactly one column, unconditionally - there is no run-specific icu
    shape for a factory to close over.
    """
    u = state[0]
    mu = parameters[0]
    d_equations_d_state = [[mu * (1 - 2 * u)]]
    d_equations_d_icu = [[u * (1 - u)]]
    return d_equations_d_state, d_equations_d_icu


def starting_point(state, parameters, normalized_time):
    """Sets bifpy's starting point: the trivial fixed point u = 0, at
    mu = 0.5 (well below the mu = 1 threshold where it loses
    stability).

    normalized_time is not meaningful for a fixed point (a single
    point, not a whole orbit - see periodic_orbit_continuation.py for
    a problem type where it matters) - it is only ever 0 here, and
    this example does not use it.
    """
    state[0] = 0.0
    parameters[0] = 0.5


def main():
    # Matches the real demo's own c.log: parnames = {1:'mu'},
    # unames = {1:'x'}.
    parnames = {1: "mu"}
    unames = {1: "x"}

    settings = dict(
        ips=auto.IPS_MAP,          # continuing fixed points of a discrete dynamical system
        ndim=1,                    # one state variable: u
        npar=1,                    # the model has one parameter, mu (c.log's own NPAR=3 just declares extra unused PAR slots - log.f90 itself only ever reads PAR(1))
        nmx=300,                   # stop after at most 300 computed points (per branch) - matches the real demo's own NMX=300
        ntst=10, ncol=4, iad=3,    # unused for a map; Auto-07p's own defaults
        ilp=1,                     # matches the real demo's own ILP=1 (folds are not a meaningful concept for a 1-dimensional map, but harmless to ask)
        isp=1,                     # matches the real demo's own ISP=1 - still detects period-doubling
        mxbf=-1,                   # auto-trace up to 1 branch point found, in one direction only - matches the real demo's own MXBF=-1
        iads=1,                    # let Auto-07p adapt its step size automatically
        itmx=8, itnw=5, nwtn=3,    # Auto-07p's own Newton-iteration tuning constants
        jac=1,                     # use the analytic Jacobian above (make_jac) - matches the real demo's own JAC=1
        ds=0.0001,                 # initial step size along the branch - matches the real demo's own DS=0.0001
        dsmin=0.0001, dsmax=0.02,  # allowed range for the (adapted) step size - matches the real demo's own DSMIN/DSMAX
        rl0=-1e300, rl1=1e300,     # no bound beyond uzstop below
        a0=-1e300, a1=1e300,       # no bound on the solution measure
        epsl=1e-8, epsu=1e-8, epss=1e-6,  # convergence tolerances - matches the real demo's own EPSL/EPSU/EPSS
        iid=2,                     # write regular diagnostic output to fort.9 - this is what populates point.map_multipliers below
        iplt=0,                    # report the L2-norm as the solution measure (Auto-07p's own default)
    )
    uzstop = {"mu": 3.6}  # matches the real demo's own UZSTOP={'mu': 3.6}

    result = auto.run(
        logistic_map, starting_point, settings, icu=["mu"],
        jac=jac, parnames=parnames, unames=unames, uzstop=uzstop,
    )

    print(f"Computed {len(result.branches)} branches:")
    print()

    def is_worth_printing(point, stride, index):
        # every special point (never just a REGULAR one), plus a
        # sampling of the rest, so the branch's overall shape is still
        # visible without dumping every one of its ~100-300 points
        return point.point_type.name != "REGULAR" or index % stride == 0

    trivial_branch = result.branches[0]
    print(f"Branch 1: the trivial fixed point u = 0 ({len(trivial_branch.points)} points)")
    print(f"{'mu':>10}  {'u (bifpy)':>10}  {'multiplier':>14}  {'point type':<20}")
    for index, point in enumerate(trivial_branch.points):
        if not is_worth_printing(point, stride=10, index=index):
            continue
        mu = point.parameters["mu"]
        u = point.state["x"]
        multiplier = point.map_multipliers[0]
        print(f"{mu:10.6f}  {u:10.6f}  {multiplier.real:+9.4f}{multiplier.imag:+.4f}j  {point.point_type.name:<20}")

    print()
    nontrivial_branch = result.branches[1]
    print(
        f"Branch 2: the nontrivial fixed point u* = 1 - 1/mu, "
        f"automatically found at the transcritical bifurcation above "
        f"({len(nontrivial_branch.points)} points)"
    )
    print(f"{'mu':>10}  {'u (bifpy)':>10}  {'1 - 1/mu (exact)':>17}  {'multiplier':>14}  {'point type':<20}")
    for index, point in enumerate(nontrivial_branch.points):
        if not is_worth_printing(point, stride=25, index=index):
            continue
        mu = point.parameters[0]
        u = point.state[0]
        exact_u = 1 - 1 / mu if mu != 0 else float("nan")
        multiplier = point.map_multipliers[0]
        print(
            f"{mu:10.6f}  {u:10.6f}  {exact_u:17.6f}  "
            f"{multiplier.real:+9.4f}{multiplier.imag:+.4f}j  {point.point_type.name:<20}"
        )

    print()
    period_doubling = next(
        p for p in nontrivial_branch.points if p.point_type.name == "PERIOD_DOUBLING"
    )
    print(
        f"Period-doubling bifurcation found at mu = {period_doubling.parameters['mu']:.6f} "
        f"(exact: 3), multiplier = {period_doubling.map_multipliers[0].real:+.6f} "
        f"(exact: -1) - the first step of the logistic map's route to chaos."
    )

    print("\nBranch-switching through five more successive period-doublings, "
          "estimating the Feigenbaum constant from the ratio of consecutive mu-gaps...")
    all_branches = list(result.branches)
    current_result = result
    previous_mu = period_doubling.parameters["mu"]
    previous_diff = 1.0
    feigenbaum_estimate = None
    for step in range(5):
        pd_point = next(
            point for branch in current_result.branches for point in branch.points
            if point.point_type == auto.PointType.PERIOD_DOUBLING
        )
        current_result = auto.restart(
            logistic_map, settings, icu=["mu"], restart_point=pd_point,
            isw=-1, jac=jac, parnames=parnames, unames=unames, uzstop=uzstop,
        )
        all_branches.extend(current_result.branches)
        next_pd_point = next(
            point for branch in current_result.branches for point in branch.points
            if point.point_type == auto.PointType.PERIOD_DOUBLING
        )
        mu = next_pd_point.parameters["mu"]
        diff = mu - previous_mu
        feigenbaum_estimate = previous_diff / diff
        print(f"  Period-doubling {step + 3}: mu = {mu:.6f}  "
              f"(Feigenbaum ratio so far: {feigenbaum_estimate:.6f})")
        previous_mu = mu
        previous_diff = diff

    print(
        f"\nApproximation of the Feigenbaum constant: {feigenbaum_estimate:.6f} "
        f"(true value: 4.669201...)"
    )

    ax = diagrams.bifurcation_diagram(
        all_branches, x="mu", y="solution_measure",
        coloring="stability", color_list=[STABLE_COLOR, UNSTABLE_COLOR],
    )
    ax.set_xlabel("mu")
    ax.set_ylabel("L2-norm (solution measure)")
    ax.set_title("log: logistic map period-doubling route to chaos")
    plt.show()


if __name__ == "__main__":
    main()
