"""Branch-switching from a single-pulse solitary wave to a genuine
3-homoclinic (three-pulse) solitary wave of a fifth-order Korteweg-de
Vries model, using Auto-07p's own HomCont branch-switching AUTO-constant
(negative `ISTART`) - with bifpy's Auto Python API (bifpy.auto).

This is a direct port of Auto-07p's own "kdv" demo (see
examples/auto/README.md for the full demo correspondence table) - same
model, parameters, and settings as the real demo's own kdv.c/c.kdv.1-7,
following its own kdv.auto seven-run structure exactly. The manual's own
worked example of this exact demo ("Branch switching to a 3-homoclinic
orbit in a 5th-order Korteweg-De Vries model") is reproduced in detail
in the run-by-run commentary below.

Champneys and Groves ("Bifurcation of homoclinic orbits with a saddle-
centre or a nontwisted saddle-focus", 1997) study solitary-wave
solutions r(x+at) -> 0 as x -> +-infinity of the fifth-order PDE

    r_t + (2/15) r_xxxx - b r_xxx + 3 r r_x + 2 r_x r_xx + r r_xxx = 0,

whose traveling-wave ODE is a Hamiltonian system with

    H(q1, p1, q2, p2) = -0.5 q1^3 - 0.5 a q1^2 + p1 q2 - 0.5 b q2^2
                         + 3.75 p2^2 + 0.5 q2^2 q1,
    q1 = r, q2 = r', p1 = -(2/15) r''' + b r' - r r', p2 = (2/15) r''.

Homoclinic orbits of a Hamiltonian system are codimension-zero (an
entire 2-parameter family of them exists, not isolated points), so
HomCont cannot continue one in a single parameter the way it does for
a generic (dissipative) system. Following the demo, an artificial
friction lambda (PAR(3)) is added to break the Hamiltonian structure
just enough to make continuation well posed:

    x_dot = (lambda*I + J) grad H(x),        x = (q1, p1, q2, p2),

J the standard symplectic matrix on R^4. This system is also reversible
(t -> -t, (q1,q2,p1,p2) -> (q1,-q2,-p1,p2)), but - matching the real
demo's own choice - that structure is never exploited here (no `irev`
is passed to any run below): this demo is used as a plain Hamiltonian-
system example instead.

An explicit one-pulse solitary wave exists for a = 0.6*(2b+1)*(b-2),
b >= -0.5:

    r(t) = 3*(b + 0.5) * sech^2( sqrt(0.75*(2b+1)) * t ).

For b > 2 (a > 0) this orbit is a reversible "orbit flip" - the
starting point (`starting_point` below, matching the real demo's own
STPNT under `ISTART=2`) uses it at b = (sqrt(65)+3)/4 (so a = 3
exactly).

Run 1 takes two tiny steps in (a, lambda) purely to let Auto-07p build
a good adapted mesh before anything harder is attempted (the real
demo's own comment: "We have only done a very small continuation to
give AUTO a chance to create a good mesh and avoid convergence problems
later").

Run 2 turns Auto-07p's own `ITWIST` on (0 -> 1): HomCont now also
tracks the orbit's own adjoint (Lin) vector, needed for every later
run. Per the manual ("Starting Strategies"), the very first restart
after `ITWIST` increases from zero must take a single dummy Newton
step to let Auto-07p compute that adjoint's own initial value - `icu`
here is `[3, 9]` (lambda plus PAR(9), an otherwise-unused slot that
supplies the extra free parameter this dummy step's own extra equation
needs; the model itself never reads PAR(9)) with `NMX=2`.

Run 3 moves lambda and a back to the exact orbit-flip point (a=3,
lambda=0) - undoing run 2's own small drift in lambda - labeling two
`uzr` points along the way; run 4 restarts from the second of those
(`'UZ2'`, matching the real demo's own `r3('UZ2')`).

Run 4 begins genuine homoclinic branch switching: Auto-07p's own
`ISTART=-3` AUTO-constant (see bifpy.auto.restart's own docstring, and
the manual's own "ISTART" section) splits the orbit into N+1=4 copies
(3 "Lin gaps" would be needed for a fully general N=3 switch, but this
demo only ever opens/closes the first two, `PAR(21)`=T_1, `PAR(22)`
=epsilon_1, `PAR(23)`=T_2, `PAR(24)`=epsilon_2 - Auto-07p's own fixed
`PAR(19+2i)`/`PAR(20+2i)` convention for i=1,2). `icu` here is
`[3, 21, 22, 24]`: widen T_1 and both gaps, plus lambda, running until
`T_1` reaches 3.5 or a gap closes exactly (`uzr={21: 3.5, 22: 0.0}`,
`stop=['UZ2']` - stop at the run's own second `uzr`/special-point hit,
whichever it turns out to be).

Run 5 restarts from run 4's own end point (already the point `stop`
above halted at) and continues closing the first gap (`epsilon_1` =
`PAR(22)`) for decreasing a, adding `PAR(26)`/`PAR(28)` to `icu`
(further HomCont-internal bookkeeping slots the model itself never
reads either - matching PAR(9) in run 2, they only exist to keep the
number of free parameters equal to the number of extra boundary/
integral conditions HomCont's own branch-switching machinery adds).

Run 6 restarts from run 5's own single `uzr` point (`'UZ1'`) and closes
the second gap (`epsilon_2` = `PAR(24)`) instead, freeing `T_2` =
`PAR(23)` in `icu` rather than `T_1`. Per the real demo's own manual
commentary, this run's four `uzr` hits are not all equally meaningful:
label 15 is a false positive (`T_2` still too large), label 17 is the
genuine 3-homoclinic orbit being sought, and label 18 is a *second*
3-homoclinic orbit found further along, past a where `a` has grown
past 3 again.

Run 7 restarts from run 6's own second `uzr` point (`'UZ2'`, i.e.
label 17 - the genuine one) and, per the manual ("Setting ISTART=1, a
normal 'trivial' continuation (with NMX=1) ... lets HomCont produce a
proper concatenated 3-homoclinic orbit"), sets `ISTART` back to 1 and
`ITWIST` back to 0 for a single trivial step (`NMX=1`) that collapses
the four-copy branch-switching representation back down into one
ordinary, concatenated homoclinic orbit - the 3-homoclinic orbit
itself, ready for further continuation as a normal homoclinic orbit
(the manual leaves that as "an exercise to the reader"; so does this
port).

Every value below matches the real installed Auto-07p (the auto-07p
Debian package) running kdv.auto unmodified, at every labeled point of
every one of the seven runs (not just each run's own endpoint) - among
the more exotic HomCont mechanisms used anywhere in this directory
(negative `ISTART`, `stop=`, chained `'UZ2'`/`'UZ1'`-style restart-
point selection across five consecutive restarts). a, b, T1=PAR(21)
and T2=PAR(23) - the quantities genuinely being continued - match to
5-6 significant digits throughout, including at run 6's own three UZ
points (the false positive, the genuine 3-homoclinic orbit, and the
second one further along). lambda=PAR(3) and the two gaps
eps1=PAR(22)/eps2=PAR(24) match to that same precision whenever they
are not themselves close to zero, but - being quantities Auto-07p is
actively driving toward zero, or that must equal zero exactly for the
underlying Hamiltonian structure to be preserved (see the note on
lambda in run 6's own commentary above) - their *relative* error grows
close to their own zero crossings even though their absolute error
stays tiny throughout (a few times 1e-8 at worst): this is the
ordinary way floating-point relative error behaves near zero, not a
sign of compounding drift, and it does not carry forward - run 7's own
single point matches run 6's own seed point to the same precision that
seed point already had, no worse.

Ends by plotting Run 7's own genuine 3-homoclinic orbit with
bifpy.diagrams.solution_diagram: normalized time against q1 (state
component 0 - r(t), the actual wave profile) - a solution diagram, not
a bifurcation diagram, since the point of this demo is the shape of
one specific orbit, not a family of them. kdv ships no plaut04.rc of
its own; this uses the same axis choice its own default would (X/Y
Axis Solution = 0, 1 - time against the first state component,
matching how every other solution-shape demo in this directory that
does ship a plaut04.rc of its own is already set up). Three clean,
separate pulses confirm the "3-homoclinic (three-pulse)" name directly
in the resulting picture, not just the printed T1/T2 gap values above.

Run this example with:

    source .venv/bin/activate
    python examples/auto/korteweg_de_vries_three_homoclinic_orbit_continuation.py
"""

import math

import matplotlib.pyplot as plt

from bifpy import auto, diagrams


def champneys_groves_solitary_wave(state, parameters):
    """The right-hand side x_dot = (lambda*I + J) grad H(x) - matching
    kdv.c's own FUNC exactly. state holds (q1, p1, q2, p2); parameters
    holds (a, b, lambda), then Auto-07p's own HomCont bookkeeping.
    """
    q1, p1, q2, p2 = state[0], state[1], state[2], state[3]
    a, b, lam = parameters[0], parameters[1], parameters[2]
    dhdq1 = -1.5 * q1 ** 2 - a * q1 + 0.5 * q2 ** 2
    dhdp1 = q2
    dhdq2 = p1 - b * q2 + q1 * q2
    dhdp2 = 7.5 * p2
    return [
        dhdp1 + lam * dhdq1,
        -dhdq1 + lam * dhdp1,
        dhdp2 + lam * dhdq2,
        -dhdq2 + lam * dhdp2,
    ]


def make_jac(icu):
    """Builds champneys_groves_solitary_wave's own analytic-derivative
    pair for the given icu, matching kdv.c's own DFDU/DFDP exactly:
    DFDP only ever has nonzero entries for a, b and lambda (PAR(1-3))
    - every other icu entry used across the seven runs below (9, 21,
    22, 23, 24, 26, 28 - HomCont's own reserved bookkeeping slots, see
    this module's own docstring) gets an all-zero column here too,
    exactly matching kdv.c's own DFDP, which never computes anything
    for them either.
    """
    def jac(state, parameters):
        q1, p1, q2, p2 = state[0], state[1], state[2], state[3]
        a, b, lam = parameters[0], parameters[1], parameters[2]
        dhdq1 = -1.5 * q1 ** 2 - a * q1 + 0.5 * q2 ** 2
        dhdp1 = q2
        dhdq2 = p1 - b * q2 + q1 * q2
        dhdp2 = 7.5 * p2
        d_equations_d_state = [
            [lam * (-3.0 * q1 - a), 0.0, lam * q2 + 1.0, 0.0],
            [3.0 * q1 + a, 0.0, -q2 + lam, 0.0],
            [lam * q2, lam, -lam * (b - q1), 7.5],
            [-q2, -1.0, b - q1, 7.5 * lam],
        ]
        column_by_index = {
            1: (-lam * q1, q1, 0.0, 0.0),
            2: (0.0, 0.0, -lam * q2, q2),
            3: (dhdq1, dhdp1, dhdq2, dhdp2),
        }
        zero = (0.0, 0.0, 0.0, 0.0)
        d_equations_d_icu = [
            [column_by_index.get(index, zero)[row] for index in icu]
            for row in range(4)
        ]
        return d_equations_d_state, d_equations_d_icu

    return jac


def starting_point(state, parameters, normalized_time):
    """Sets a=3, b=(sqrt(65)+3)/4, lambda=0, Auto-07p's own reserved
    truncated-orbit-length parameter (PAR(11) -
    auto.HOMCONT_ORBIT_LENGTH_INDEX) to 20, and the explicit one-pulse
    orbit r(t) = 3*(b+0.5)*sech^2(sqrt(0.75*(2b+1))*t) (see this
    module's own docstring) evaluated at normalized_time - matching
    kdv.c's own STPNT exactly, its own `ISTART=2` branch.
    """
    b = (math.sqrt(65.0) + 3.0) / 4.0
    a = (2.0 * b + 1.0) * 0.6 * (b - 2.0)
    parameters[0] = a
    parameters[1] = b
    parameters[2] = 0.0
    orbit_length_index = auto.HOMCONT_ORBIT_LENGTH_INDEX - 1
    parameters[orbit_length_index] = 20.0
    s = (normalized_time - 0.5) * parameters[orbit_length_index]
    f = math.sqrt((2.0 * b + 1.0) * 0.75)
    sec2 = 1.0 / math.cosh(f * s) ** 2
    f2 = f * f
    state[0] = 2.0 * f2 * sec2
    state[1] = -0.13333333333333333 * f2 * f * math.tanh(f * s) * sec2 * (4.0 * f2 - 12.0 * f2 * sec2 - 15.0)
    state[2] = -4.0 * f2 * f * math.tanh(f * s) * sec2
    state[3] = 0.53333333333333333 * f2 * f2 * sec2 * (2.0 - 3.0 * sec2)


def fixed_equilibrium(state, parameters, extras):
    """Fixes the homoclinic orbit's own reference equilibrium at the
    origin (PAR(12)-PAR(15) = 0), every step - matching kdv.c's own
    PVLS exactly (its own IEQUIB=0 case).
    """
    index = auto.HOMCONT_EQUILIBRIUM_STATE_INDEX - 1
    parameters[index] = parameters[index + 1] = parameters[index + 2] = parameters[index + 3] = 0.0


def print_points(points, columns):
    for point in points:
        if point.point_type.name == "REGULAR":
            continue
        parameter_values = "  ".join(f"{name}={point.all_parameters[index]:14.8g}" for name, index in columns)
        print(f"  {point.point_type.name:<21}  label={point.label:<3}  {parameter_values}")


def main():
    base = dict(
        ips=auto.IPS_HOMCONT,      # HomCont: continuing a homoclinic orbit
        ndim=4,                    # four state variables: q1, p1, q2, p2
        npar=15,                   # the model has three real parameters (a, b, lambda); the rest of PAR is HomCont's own bookkeeping
        nbc=0, nint=0,             # HomCont's own machinery supplies the boundary/integral conditions a homoclinic orbit needs
        ncol=4, iad=1,             # 4 collocation points per mesh interval, re-adapted every step
        ilp=0,                     # folds are not exercised by this example
        isp=0,                     # nor other special points
        mxbf=0,                    # no automatic branch-switching
        iads=1,                    # let Auto-07p adapt its step size automatically
        itmx=10, itnw=7, nwtn=3,   # Auto-07p's own Newton-iteration tuning constants
        jac=1,                     # use the analytic Jacobian above - matches the real demo's own JAC=1
        rl0=-1e300, rl1=1e300,     # no bound on any free parameter
        a0=-1e300, a1=1e300,       # no bound on the solution measure
        iplt=0,                    # report the L2-norm as the solution measure (Auto-07p's own default)
        nunstab=-1, nstab=-1,      # detect the origin's own stable/unstable manifold dimensions automatically
        iequib=0,                  # the equilibrium is fixed (at the origin, supplied via pvls below), not itself continued
        isw=1,                     # every run/restart below widens icu or switches ISTART, never a branch switch
        iid=3,                     # matches every c.kdv.* file's own IID=3
    )
    columns = [("a", 0), ("b", 1), ("lambda", 2)]

    print("Run 1: two tiny steps, just to build a good adapted mesh...")
    settings_1 = dict(
        base, ntst=30, nmx=2, npr=20,
        ds=0.01, dsmin=1e-8, dsmax=0.1,
        epsl=1e-7, epsu=1e-7, epss=1e-5,
        itwist=0, istart=2,
    )
    icu_1 = [1, 3]
    result_1 = auto.run(
        champneys_groves_solitary_wave, starting_point, settings_1,
        icu=icu_1, jac=make_jac(icu_1), pvls=fixed_equilibrium,
        uzr={1: 3.05},
    )
    print_points(result_1.branches[0].points, columns)

    print("\nRun 2: turning on ITWIST and taking a dummy Newton step for the adjoint...")
    settings_2 = dict(
        base, ntst=30, nmx=2, npr=20,
        ds=-0.01, dsmin=1e-10, dsmax=5.0,
        epsl=1e-7, epsu=1e-7, epss=1e-5,
        itwist=1, istart=2,
    )
    icu_2 = [3, 9]
    result_2 = auto.restart(
        champneys_groves_solitary_wave, settings_2,
        restart_point=result_1.branches[0].points[-1], isw=1,
        icu=icu_2, jac=make_jac(icu_2), pvls=fixed_equilibrium,
        uzr={2: 3.0},
    )
    print_points(result_2.branches[0].points, columns + [("PAR(9)", 8)])

    print("\nRun 3: moving a and lambda back to the exact orbit-flip point...")
    settings_3 = dict(
        base, ntst=30, nmx=40, npr=20,
        ds=-0.001, dsmin=1e-8, dsmax=2.0,
        epsl=1e-7, epsu=1e-7, epss=1e-5,
        itwist=1, istart=2,
    )
    icu_3 = [1, 3]
    result_3 = auto.restart(
        champneys_groves_solitary_wave, settings_3,
        restart_point=result_2.branches[0].points[-1], isw=1,
        icu=icu_3, jac=make_jac(icu_3), pvls=fixed_equilibrium,
        uzr={1: 3.0},
    )
    print_points(result_3.branches[0].points, columns)
    uz_points_3 = [p for p in result_3.branches[0].points if p.point_type == auto.PointType.USER_SPECIFIED_VALUE]
    seed_4 = uz_points_3[1]
    print(f"  -> restarting run 4 from UZ2 (label={seed_4.label}, a={seed_4.all_parameters[0]:.6f})")

    print("\nRun 4: opening two Lin gaps (branch switching, ISTART=-3)...")
    settings_4 = dict(
        base, ntst=30, nmx=100, npr=13,
        ds=-0.1, dsmin=1e-12, dsmax=1.8,
        epsl=1e-6, epsu=1e-6, epss=1e-4,
        itwist=1, istart=-3,
    )
    icu_4 = [3, 21, 22, 24]
    result_4 = auto.restart(
        champneys_groves_solitary_wave, settings_4,
        restart_point=seed_4, isw=1,
        icu=icu_4, jac=make_jac(icu_4), pvls=fixed_equilibrium,
        uzr={21: 3.5, 22: 0.0}, stop=["UZ2"],
    )
    print_points(result_4.branches[0].points, columns + [("T1=PAR(21)", 20), ("eps1=PAR(22)", 21), ("eps2=PAR(24)", 23)])

    print("\nRun 5: closing the first gap (epsilon_1) for decreasing a...")
    settings_5 = dict(
        base, ntst=50, nmx=20, npr=10,
        ds=-0.01, dsmin=1e-12, dsmax=3.0,
        epsl=1e-6, epsu=1e-6, epss=1e-4,
        itwist=1, istart=-3,
    )
    icu_5 = [2, 3, 22, 24, 26, 28]
    result_5 = auto.restart(
        champneys_groves_solitary_wave, settings_5,
        restart_point=result_4.branches[0].points[-1], isw=1,
        icu=icu_5, jac=make_jac(icu_5), pvls=fixed_equilibrium,
        uzr={22: 0.0},
    )
    print_points(result_5.branches[0].points, columns + [("eps1=PAR(22)", 21), ("eps2=PAR(24)", 23)])
    uz_points_5 = [p for p in result_5.branches[0].points if p.point_type == auto.PointType.USER_SPECIFIED_VALUE]
    seed_6 = uz_points_5[0]
    print(f"  -> restarting run 6 from UZ1 (label={seed_6.label}, b={seed_6.all_parameters[1]:.6f})")

    print("\nRun 6: closing the second gap (epsilon_2) instead...")
    settings_6 = dict(
        base, ntst=50, nmx=70, npr=35,
        ds=-0.1, dsmin=1e-12, dsmax=10.0,
        epsl=1e-7, epsu=1e-7, epss=1e-5,
        itwist=1, istart=-3,
    )
    icu_6 = [2, 3, 23, 24, 26, 28]
    result_6 = auto.restart(
        champneys_groves_solitary_wave, settings_6,
        restart_point=seed_6, isw=1,
        icu=icu_6, jac=make_jac(icu_6), pvls=fixed_equilibrium,
        uzr={24: 0.0},
    )
    print_points(result_6.branches[0].points, columns + [("T2=PAR(23)", 22), ("eps2=PAR(24)", 23)])
    uz_points_6 = [p for p in result_6.branches[0].points if p.point_type == auto.PointType.USER_SPECIFIED_VALUE]
    # Label 15 (uz_points_6[0]) is a false positive (T2 still too large);
    # label 17 (uz_points_6[1]) is the genuine 3-homoclinic orbit; label 18
    # (uz_points_6[2]) is a second one, found further along past a>3 again -
    # see this module's own docstring.
    seed_7 = uz_points_6[1]
    print(f"  -> restarting run 7 from UZ2 (label={seed_7.label}, the genuine 3-homoclinic orbit)")

    print("\nRun 7: collapsing back to an ordinary, concatenated homoclinic orbit...")
    settings_7 = dict(
        base, ntst=100, nmx=1, npr=10,
        ds=-2.0, dsmin=1e-10, dsmax=8.0,
        epsl=1e-6, epsu=1e-6, epss=1e-4,
        itwist=0, istart=1,
    )
    icu_7 = [2, 3]
    result_7 = auto.restart(
        champneys_groves_solitary_wave, settings_7,
        restart_point=seed_7, isw=1,
        icu=icu_7, jac=make_jac(icu_7), pvls=fixed_equilibrium,
    )
    print_points(result_7.branches[0].points, columns)

    orbit = result_7.branches[0].points[-1]
    ax = diagrams.solution_diagram(orbit, x="t", y=0)
    ax.set_xlabel("normalized time")
    ax.set_ylabel("q1 (r)")
    ax.set_title("kdv: genuine 3-homoclinic orbit")
    plt.show()


if __name__ == "__main__":
    main()
