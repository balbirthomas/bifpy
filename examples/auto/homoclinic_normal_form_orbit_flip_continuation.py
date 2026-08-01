"""Locating and continuing several codimension-two homoclinic
singularities - a resonant eigenvalue bifurcation, an inclination
flip, a non-orientable resonant bifurcation, and an orbit flip
continued in three parameters - of a general test-equation normal
form for homoclinic bifurcation analysis, with bifpy's Auto Python API
(bifpy.auto).

This is a direct port of Auto-07p's own "san" demo (see
examples/auto/README.md for the full demo correspondence table) - same
model, parameters, and settings as the real demo's own san.f90/
c.san.1-12, following its own san.auto twelve-run structure and the
manual's own dedicated "Inclination Flip"/"Non-orientable Resonant
Eigenvalues"/"Orbit Flip" chapters (which supply numeric ground truth
for several of the runs below, separate from - and consistent with -
the real installed Auto-07p this port is actually verified against)
closely.

The model (san.f90's own comment: "hom: Homoclinic bifurcations in
general test example equation") is not tied to any particular named
physical system - it is a general normal-form-like test equation for
exercising HomCont's own codimension-two detection machinery:

    u1' = a*u1 + b*u2 - a*u1^2 + (mu~ - alpha*u3)*u1*(2 - 3*u1)
    u2' = b*u1 + a*u2 - 1.5*b*u1^2 - 1.5*a*u1*u2 - (mu~ - alpha*u3)*2*u2
    u3' = c*u3 + mu*u1 + gamma*u1*u3 + alpha*beta*(u1^2*(1 - u1) - u2^2)

with PAR(1..8) = (a, b, c, alpha, beta, gamma, mu, mu~) and an
explicit closed-form homoclinic orbit at a=0, b=1, c=-2, alpha=0,
beta=1, gamma=mu=mu~=0 (STPNT below - unlike every other HomCont demo
in this directory, san.f90's own STPNT builds this orbit
*unconditionally*, not only under `ISTART=2`, since every run in this
demo restarts from either that orbit directly or a point already
descended from it).

`IEQUIB=0` throughout (the origin, supplied via `pvls`, exactly the
convention reversible_fourth_order_homoclinic_continuation.py's own
`rev` and shearing_instability_heteroclinic_continuation.py's own
`she` already establish). san.f90's own `FUNC` fills in `DFDU` (state
derivatives) but never `DFDP` (its own comment: "No parameter
derivatives are specified with this example") - matching Auto-07p's
own `JAC=-1` (not `JAC=1`; the real demo's own script uses `-1`,
correctly, even though this exact chapter's own manual prose still
shows the older `JAC=1` a since-changed Auto-07p version accepted
here - see the manual's own "Auto-07p 0.7" changelog note: "If only
the derivatives with respect to phase space variables are specified
in DFDU, please use JAC=-1"). `bifpy.auto`'s own `jac=-1` handling
(see `bifpy.auto._worker`'s own docstring) means `make_jac` below only
ever needs to return `DFDU` correctly - `DFDP` may be (and is) all
zero, since Auto-07p finite-differences the parameter half itself.

Runs 1-5 form one continuation chain, all following on from the
explicit orbit. Run 1 continues `a` and `mu~` (`PAR(1)`, `PAR(8)`) to
`a=0.25`. Run 2 is the by-now-familiar single dummy Newton step
(`ITWIST` 0 -> 1, `icu=[9, 8]`, `PAR(9)` an otherwise-unused slot) to
generate the adjoint. Run 3 continues the homoclinic orbit plus its
own adjoint in `alpha` and `mu~`, monitoring two HomCont test
functions at once (`ipsi=[1, 13]` - test function 1, resonant
eigenvalues/neutral saddle, and test function 13, an inclination
flip), finding one genuine zero of each in turn.

Run 4 restarts from Run 1's own end point directly and turns `ITWIST`
on in the very same restart, *skipping* Run 2's own dummy-Newton-step
- deliberately, to demonstrate why that step is necessary (the
manual's own words: "if instead we try to continue... directly...  we
obtain a no convergence error"). This run genuinely fails to converge
even at its own first step - Auto-07p's own real output for it is a
single `MX`-type point at its own starting values, unmoved; this port
reproduces that exact non-convergent outcome (`ABNORMAL_TERMINATION`),
which is the *correct*, intended result here, not a defect to
investigate away.

Run 5 restarts from Run 3's own second `uzr` hit (the inclination
flip) and continues in the opposite direction (`ds` negated) in `a`
and `mu~` instead of `alpha` and `mu~`, finding a zero of test
function 1 again - this time a genuinely different codimension-two
point, a *non-orientable* resonant bifurcation (the manual's own
"Non-orientable Resonant Eigenvalues" section).

Runs 6-12 form a second, independent chain, restarting fresh from the
same explicit orbit again (not descended from Runs 1-5 at all).
Runs 6-10 are a sequence of five ordinary homotopy continuations, each
in a different real model parameter alongside `mu~`, walking the
homoclinic orbit to (a, b, alpha, beta, mu) = (0.5, 3, 1, 0, 0.25) one
parameter at a time (`uzstop` bounding each one, no test functions
active). Run 11 continues from there in the negative direction of
`mu`/`mu~`, monitoring test function 11 (orbit flip with respect to
the leading stable direction), finding a genuine orbit flip at
`mu=0` (the manual: "at which parameter value the homoclinic orbit is
contained in the (x,y)-plane"). Run 12 restarts from that orbit flip
and, using `IFIXED=[11]` (fitzhugh_nagumo_inclination_flip_continuation.py's
own mechanism - holding test function 11 fixed at the value it already
has, which is already essentially exactly zero here since Run 11's own
`uzr` crossing already converged it precisely), continues the orbit
flip in a third real parameter, `gamma` (`PAR(6)`) - the first run in
this whole demo to free `gamma` at all.

Every value below matches the real installed Auto-07p (the auto-07p
Debian package) running san.auto unmodified to 5-9 significant digits
throughout all twelve runs, at every labeled point along the way,
including Run 4's own genuine non-convergence and every codimension-
two point discussed above and in the manual's own chapters on this
demo - another well-behaved HomCont port (no run here ends in an
*unintended* `ABNORMAL_TERMINATION`; Run 4's own is the demo's own
deliberate point). Needed no new bifpy feature work: `jac=-1` (this
directory's first use of it - every earlier HomCont port always
provided a complete analytic `DFDP`) is already fully supported,
matching `bifpy.auto._worker`'s own documented contract exactly.

Ends by plotting four panels with bifpy.diagrams.bifurcation_diagram,
one per this demo's own four genuinely distinct headline results - the
real demo's own san.auto saves exactly these same four runs to their
own separate files (r3->'3', r5->'5', r11->'11', r12->'12'; every other
run is only ever a precursor/setup step feeding the next one, never
saved on its own) - each in its own run's own icu[0]/icu[1] plane
(a different real model parameter each time, so, unlike most demos in
this directory, there is no single shared pair of axes every run could
be overlaid onto): Run 3 (alpha against mu~, the inclination flip), Run
5 (a against mu~, the non-orientable resonant point), Run 11 (mu
against mu~, the orbit flip), and Run 12 (mu against gamma, the orbit
flip continued into its own third parameter). san ships no plaut04.rc
of its own and its own san.auto never calls plot() either. Uses
coloring="type" (bifurcation_diagram's own default) throughout, so
each codimension-two point found gets its own distinct marker.

Run this example with:

    source .venv/bin/activate
    python examples/auto/homoclinic_normal_form_orbit_flip_continuation.py
"""

import math

import matplotlib.pyplot as plt

from bifpy import auto, diagrams


def san_test_equation(state, parameters):
    """The general test equation's own right-hand side - matching
    san.f90's own FUNC exactly. state holds (u1, u2, u3); parameters
    holds (a, b, c, alpha, beta, gamma, mu, mu~ = tilde_mu), then
    Auto-07p's own HomCont bookkeeping.
    """
    u1, u2, u3 = state[0], state[1], state[2]
    a, b, c, alpha, beta, gamma, mu, tilde_mu = parameters[0:8]
    return [
        a * u1 + b * u2 - a * u1 ** 2 + (tilde_mu - alpha * u3) * u1 * (2.0 - 3.0 * u1),
        b * u1 + a * u2 - 1.5 * b * u1 ** 2 - 1.5 * a * u1 * u2 - (tilde_mu - alpha * u3) * 2.0 * u2,
        c * u3 + mu * u1 + gamma * u1 * u3 + alpha * beta * (u1 ** 2 * (1.0 - u1) - u2 ** 2),
    ]


def make_jac(icu):
    """Builds san_test_equation's own analytic-derivative pair for the
    given icu, matching san.f90's own DFDU exactly - DFDP is never
    computed at all (san.f90's own comment: "No parameter derivatives
    are specified with this example"), matching settings["jac"]=-1
    below: bifpy.auto only requires the state-derivative half in that
    case, so d_equations_d_icu here is an all-zero placeholder,
    exactly like san.f90's own (unfilled) DFDP.
    """
    def jac(state, parameters):
        u1, u2, u3 = state[0], state[1], state[2]
        a, b, c, alpha, beta, gamma, mu, tilde_mu = parameters[0:8]
        d_equations_d_state = [
            [a - 2.0 * a * u1 + (tilde_mu - alpha * u3) * (2.0 - 6.0 * u1), b, -alpha * u1 * (2.0 - 3.0 * u1)],
            [b - 3.0 * b * u1 - 1.5 * a * u2, a - 1.5 * a * u1 - (tilde_mu - alpha * u3) * 2.0, 2.0 * alpha * u2],
            [mu + gamma * u3 + alpha * beta * u1 * (2.0 - 3.0 * u1), -2.0 * alpha * beta * u2, c + gamma * u1],
        ]
        d_equations_d_icu = [[0.0 for _ in icu] for _ in range(3)]
        return d_equations_d_state, d_equations_d_icu

    return jac


def starting_point(state, parameters, normalized_time):
    """Sets a=0, b=1, c=-2, alpha=0, beta=1, gamma=0, mu=0, mu~=0,
    Auto-07p's own reserved truncated-orbit-length parameter
    (PAR(11)) to 20, and the explicit closed-form homoclinic orbit -
    matching san.f90's own STPNT exactly (unconditionally, not only
    under ISTART=2 - see this module's own docstring for why).
    """
    parameters[0] = 0.0
    parameters[1] = 1.0
    parameters[2] = -2.0
    parameters[3] = 0.0
    parameters[4] = 1.0
    parameters[5] = 0.0
    parameters[6] = 0.0
    parameters[7] = 0.0
    orbit_length_index = auto.HOMCONT_ORBIT_LENGTH_INDEX - 1
    parameters[orbit_length_index] = 20.0
    s = (normalized_time - 0.5) * parameters[orbit_length_index]
    exp_s = math.exp(s)
    state[0] = 1.0 - ((1.0 - exp_s) / (1.0 + exp_s)) ** 2
    state[1] = 4.0 * exp_s * (1.0 - exp_s) / (1.0 + exp_s) ** 3
    state[2] = 0.0


def fixed_equilibrium(state, parameters, extras):
    """Fixes the homoclinic orbit's own reference equilibrium at the
    origin (PAR(12)-PAR(14) = 0), every step - matching san.f90's own
    PVLS exactly (its own IEQUIB=0 case).
    """
    index = auto.HOMCONT_EQUILIBRIUM_STATE_INDEX - 1
    parameters[index] = parameters[index + 1] = parameters[index + 2] = 0.0


def print_points(points, columns):
    for point in points:
        if point.point_type.name == "REGULAR":
            continue
        parameter_values = "  ".join(f"{name}={point.all_parameters[index]:14.8g}" for name, index in columns)
        print(f"  {point.point_type.name:<21}  label={point.label:<3}  {parameter_values}")


def _last_usable_point(points):
    return next(
        point for point in reversed(points)
        if point.point_type.name not in ("REGULAR", "ABNORMAL_TERMINATION")
    )


def main():
    base = dict(
        ips=auto.IPS_HOMCONT,      # HomCont: continuing a homoclinic orbit
        ndim=3,                    # three state variables: u1, u2, u3
        npar=14,                   # matches every c.san.* file's own NPAR=14
        nbc=0, nint=0,             # HomCont's own machinery supplies the boundary/integral conditions a homoclinic orbit needs
        ntst=35, ncol=4, iad=3,    # mesh: 35 intervals, 4 collocation points each, re-adapted every 3rd step
        ilp=0,                     # folds are not exercised by this example
        isp=0,                     # nor other special points
        mxbf=10,                   # matches every c.san.* file's own MXBF=10 (not exercised: no automatic branch-switching happens here regardless)
        iads=1,                    # let Auto-07p adapt its step size automatically
        itmx=9, itnw=7, nwtn=3,    # matches every c.san.* file's own Newton-iteration tuning constants
        jac=-1,                    # DFDU only (see this module's own docstring) - matches the real demo's own JAC=-1
        rl0=-1e300, rl1=1e300,     # no bound beyond uzstop below
        a0=-1e300, a1=1e300,       # no bound on the solution measure
        iplt=0,                    # report the L2-norm as the solution measure (Auto-07p's own default)
        nunstab=-1, nstab=-1,      # detect the origin's own stable/unstable manifold dimensions automatically
        iequib=0,                  # the equilibrium is fixed (at the origin, supplied via pvls below), not itself continued
        isw=1,                     # every run/restart below widens icu or switches ISTART, never a branch switch
        iid=2,                     # matches every c.san.* file's own IID=2
        dsmin=0.005, dsmax=0.1,    # matches every c.san.* file's own DSMIN/DSMAX
        epsl=1e-7, epsu=1e-7, epss=1e-5,  # matches every c.san.* file's own convergence tolerances
    )
    a_columns = [("a", 0), ("tilde_mu", 7)]

    print("=== Chain A: Runs 1-5 ===\n")

    print("Run 1: continuing a and mu~ to a=0.25...")
    settings_1 = dict(base, nmx=99999, npr=99999, ds=0.05, itwist=0)
    icu_1 = [1, 8]
    result_1 = auto.run(
        san_test_equation, starting_point, settings_1,
        icu=icu_1, jac=make_jac(icu_1), pvls=fixed_equilibrium,
        uzstop={1: 0.25},
    )
    print_points(result_1.branches[0].points, a_columns)
    seed_2 = _last_usable_point(result_1.branches[0].points)

    print("\nRun 2: turning on ITWIST and taking a dummy Newton step for the adjoint...")
    settings_2 = dict(base, nmx=2, npr=99999, ds=0.05, itwist=1)
    icu_2 = [9, 8]
    result_2 = auto.restart(
        san_test_equation, settings_2,
        restart_point=seed_2, isw=1,
        icu=icu_2, jac=make_jac(icu_2), pvls=fixed_equilibrium,
    )
    print_points(result_2.branches[0].points, [("PAR(9)", 8), ("tilde_mu", 7)])
    seed_3 = _last_usable_point(result_2.branches[0].points)

    print("\nRun 3: continuing the homoclinic orbit plus its own adjoint in alpha, mu~...")
    test_function_columns = [("alpha", 3), ("tilde_mu", 7), ("PAR(10)", 9), ("PAR(21)", 20), ("PAR(33)", 32)]
    settings_3 = dict(base, nmx=50, npr=20, ds=0.05, itwist=1)
    icu_3 = [4, 8, 10, 21, 33]
    result_3 = auto.restart(
        san_test_equation, settings_3,
        restart_point=seed_3, isw=1,
        icu=icu_3, jac=make_jac(icu_3), pvls=fixed_equilibrium,
        ipsi=[1, 13], uzr={4: 1.0, 21: 0.0, 33: 0.0},
    )
    print_points(result_3.branches[0].points, test_function_columns)
    uz_points_3 = [p for p in result_3.branches[0].points if p.point_type == auto.PointType.USER_SPECIFIED_VALUE]
    inclination_flip_point = uz_points_3[1]
    print(f"  -> inclination flip found at alpha={inclination_flip_point.all_parameters[3]:.6f}")

    print("\nRun 4: turning on ITWIST directly, skipping the dummy Newton step (expected to fail)...")
    settings_4 = dict(base, nmx=50, npr=99999, ds=0.05, itwist=1)
    result_4 = auto.restart(
        san_test_equation, settings_4,
        restart_point=seed_2, isw=1,
        icu=icu_3, jac=make_jac(icu_3), pvls=fixed_equilibrium,
        ipsi=[1, 13], uzr={33: 0.0},
    )
    print_points(result_4.branches[0].points, test_function_columns)
    print(f"  -> {result_4.branches[0].points[-1].point_type.name} (no convergence, as expected without Run 2's own dummy step)")

    print("\nRun 5: continuing in the opposite direction in a, mu~, toward a non-orientable orbit...")
    settings_5 = dict(base, nmx=20, npr=20, ds=-0.05, itwist=1)
    icu_5 = [1, 8, 10, 21, 33]
    result_5 = auto.restart(
        san_test_equation, settings_5,
        restart_point=inclination_flip_point, isw=1,
        icu=icu_5, jac=make_jac(icu_5), pvls=fixed_equilibrium,
        ipsi=[1, 13], uzr={33: 0.0, 4: 1.0, 21: 0.0},
    )
    print_points(result_5.branches[0].points, a_columns + [("PAR(21)", 20)])

    print("\n=== Chain B: Runs 6-12 ===\n")

    print("Run 6: homotopy to alpha=1.0...")
    settings_6 = dict(base, nmx=99999, npr=99999, ds=0.05, itwist=0)
    icu_6 = [4, 8]
    result_6 = auto.run(
        san_test_equation, starting_point, settings_6,
        icu=icu_6, jac=make_jac(icu_6), pvls=fixed_equilibrium,
        uzstop={4: 1.0},
    )
    print_points(result_6.branches[0].points, [("alpha", 3), ("tilde_mu", 7)])
    seed_7 = _last_usable_point(result_6.branches[0].points)

    print("\nRun 7: homotopy to beta=0.0...")
    settings_7 = dict(base, nmx=99999, npr=99999, ds=-0.05, itwist=0)
    icu_7 = [5, 8]
    result_7 = auto.restart(
        san_test_equation, settings_7,
        restart_point=seed_7, isw=1,
        icu=icu_7, jac=make_jac(icu_7), pvls=fixed_equilibrium,
        uzstop={5: 0.0},
    )
    print_points(result_7.branches[0].points, [("beta", 4), ("tilde_mu", 7)])
    seed_8 = _last_usable_point(result_7.branches[0].points)

    print("\nRun 8: homotopy to a=0.5...")
    settings_8 = dict(base, nmx=99999, npr=99999, ds=0.05, itwist=0)
    result_8 = auto.restart(
        san_test_equation, settings_8,
        restart_point=seed_8, isw=1,
        icu=icu_1, jac=make_jac(icu_1), pvls=fixed_equilibrium,
        uzstop={1: 0.5},
    )
    print_points(result_8.branches[0].points, a_columns)
    seed_9 = _last_usable_point(result_8.branches[0].points)

    print("\nRun 9: homotopy to b=3.0...")
    settings_9 = dict(base, nmx=99999, npr=99999, ds=0.05, itwist=0)
    icu_9 = [2, 8]
    result_9 = auto.restart(
        san_test_equation, settings_9,
        restart_point=seed_9, isw=1,
        icu=icu_9, jac=make_jac(icu_9), pvls=fixed_equilibrium,
        uzstop={2: 3.0},
    )
    print_points(result_9.branches[0].points, [("b", 1), ("tilde_mu", 7)])
    seed_10 = _last_usable_point(result_9.branches[0].points)

    print("\nRun 10: homotopy to mu=0.25...")
    settings_10 = dict(base, nmx=99999, npr=99999, ds=0.05, itwist=0)
    icu_10 = [7, 8]
    result_10 = auto.restart(
        san_test_equation, settings_10,
        restart_point=seed_10, isw=1,
        icu=icu_10, jac=make_jac(icu_10), pvls=fixed_equilibrium,
        uzstop={7: 0.25},
    )
    print_points(result_10.branches[0].points, [("mu", 6), ("tilde_mu", 7)])
    seed_11 = _last_usable_point(result_10.branches[0].points)

    print("\nRun 11: continuing in the negative direction of mu, mu~, monitoring for an orbit flip...")
    orbit_flip_columns = [("mu", 6), ("tilde_mu", 7), ("PAR(31)", 30)]
    settings_11 = dict(base, nmx=99999, npr=99999, ds=-0.05, itwist=0)
    icu_11 = [7, 8, 31]
    result_11 = auto.restart(
        san_test_equation, settings_11,
        restart_point=seed_11, isw=1,
        icu=icu_11, jac=make_jac(icu_11), pvls=fixed_equilibrium,
        ipsi=[11], uzr={31: 0.0}, uzstop={7: -0.5},
    )
    print_points(result_11.branches[0].points, orbit_flip_columns)
    uz_points_11 = [p for p in result_11.branches[0].points if p.point_type == auto.PointType.USER_SPECIFIED_VALUE]
    orbit_flip_point = uz_points_11[0]
    print(f"  -> orbit flip found at mu={orbit_flip_point.all_parameters[6]:.6g}")

    print("\nRun 12: continuing the orbit flip in a third parameter, gamma (IFIXED=[11])...")
    settings_12 = dict(base, nmx=20, npr=5, ds=0.05, itwist=0)
    icu_12 = [7, 8, 6]
    result_12 = auto.restart(
        san_test_equation, settings_12,
        restart_point=orbit_flip_point, isw=1,
        icu=icu_12, jac=make_jac(icu_12), pvls=fixed_equilibrium,
        ifixed=[11],
    )
    print_points(result_12.branches[0].points, [("mu", 6), ("tilde_mu", 7), ("gamma", 5)])

    fig, axes = plt.subplots(2, 2, figsize=(12, 10))
    panels = [
        (result_3, "alpha", "mu~", "Run 3: inclination flip"),
        (result_5, "a", "mu~", "Run 5: non-orientable resonant point"),
        (result_11, "mu", "mu~", "Run 11: orbit flip"),
        (result_12, "mu", "gamma", "Run 12: orbit flip in a third parameter"),
    ]
    for ax, (result, xlabel, ylabel, title) in zip(axes.flat, panels):
        y = 1 if ylabel == "mu~" else 2
        diagrams.bifurcation_diagram(result, x=0, y=y, ax=ax, legend=False)
        ax.set_xlabel(xlabel)
        ax.set_ylabel(ylabel)
        ax.set_title(title)

    fig.suptitle("san: homoclinic bifurcations in a general test equation")
    plt.show()


if __name__ == "__main__":
    main()
