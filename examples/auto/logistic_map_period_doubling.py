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
a single value but alternates between two, then (at a second period-
doubling, further along mu than this example continues) four, then
eight, and so on - the beginning of the logistic map's famous period-
doubling route to chaos, and the same phenomenon whose successive
mu-thresholds converge geometrically to the Feigenbaum constant,
approximately 4.6692.

Because settings["ilp"]/settings["mxbf"] direct Auto-07p to detect and
automatically follow bifurcating families it discovers (mxbf is
always enabled - not currently an exposed setting - see
bifpy.auto._capi.BifpySettings), a single run call below
returns *two* branches: the trivial fixed point's own family (where
the transcritical bifurcation is found), and the nontrivial family
Auto-07p automatically switches onto there (where the period-doubling
bifurcation is found) - this is Auto-07p's own built-in behavior for
this problem type, not bifpy's own restart machinery
(see hopf_branch_switching.py for that other, explicit way of moving
onto a new family from a special point).

Run this example with:

    source .venv/bin/activate
    python examples/auto/logistic_map_period_doubling.py
"""

from bifpy import auto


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
        npar=1,                    # the model has one parameter: mu
        nmx=200,                   # stop after at most 200 computed points (per branch)
        ntst=10, ncol=4, iad=3,    # unused for a map; Auto-07p's own defaults
        ilp=0,                     # folds are not a meaningful concept for a 1-dimensional map
        isp=2,                     # detect every kind of special point Auto-07p knows about, including period-doubling
        mxbf=10,                   # max branch points to auto-trace from a branch point; positive traces mxbf in both directions, negative traces abs(mxbf) in one
        iads=1,                    # let Auto-07p adapt its step size automatically
        itmx=8, itnw=5, nwtn=3,    # Auto-07p's own Newton-iteration tuning constants
        jac=1,                     # use the analytic Jacobian above (make_jac) - matches the real demo's own JAC=1
        ds=0.02,                   # initial step size along the branch
        dsmin=0.001, dsmax=0.05,   # allowed range for the (adapted) step size
        rl0=-1e300, rl1=4.0,       # stop once mu exceeds 4 (well past the first period-doubling)
        a0=-1e300, a1=1e300,       # no bound on the solution measure
        epsl=1e-7, epsu=1e-7, epss=1e-5,  # convergence tolerances
        iid=2,                     # write regular diagnostic output to fort.9 - this is what populates point.map_multipliers below
        iplt=0,                    # report the L2-norm as the solution measure (Auto-07p's own default)
    )

    result = auto.run(
        logistic_map, starting_point, settings, icu=["mu"],
        jac=jac, parnames=parnames, unames=unames,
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


if __name__ == "__main__":
    main()
