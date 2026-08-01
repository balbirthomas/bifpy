"""Branch-switching from a homotopy-derived single-pulse homoclinic
orbit at a Shil'nikov bifurcation of the FitzHugh-Nagumo traveling-wave
equations to a genuine 2-homoclinic orbit, using Auto-07p's own HomCont
homoclinic branch-switching AUTO-constant - with bifpy's Auto Python
API (bifpy.auto).

This is a direct port of Auto-07p's own "fnb" demo (see
examples/auto/README.md for the full demo correspondence table) - same
model, parameters, and settings as the real demo's own fhn.c/c.fhn.1-7,
following its own fnb.auto seven-run structure exactly. The manual's
own worked example of this exact demo ("Branch switching for a
Shil'nikov type homoclinic orbit in the FitzHugh-Nagumo equations") is
reproduced in detail in the run-by-run commentary below - though this
port's own labeled points do not always land on the same raw label
numbers the manual's own text quotes (a different Auto-07p micro-
version than the one installed here), the selection rule each run
below applies (`'UZ1'`, `'UZ5'`, or `[-3]` on the full list of `UZ`-
type points) is the demo's own `fnb.auto` script's actual rule, not a
label number, so it reproduces the same orbits regardless.

The FitzHugh-Nagumo (FHN) equations model nerve axon dynamics:

    u_t = u_xx - f_a(u) - w,      f_a(u) = u*(u-a)*(u-1),
    w_t = epsilon*(u - gamma*w).

Traveling-wave solutions (u, w)(x, t) = (u, w)(xi), xi = x + c*t, of
this PDE solve the ODE system (gamma = 0 throughout this demo):

    u' = v
    v' = c*v + f_a(u) + w
    w' = (epsilon/c) * u

Solitary waves of the PDE are orbits homoclinic to the origin
(u, v, w) = 0 of this ODE, an equilibrium for every (c, a, epsilon).
Unlike korteweg_de_vries_three_homoclinic_orbit_continuation.py's own
`kdv` (where the equilibrium is always fixed at the origin, supplied
via `pvls`), this demo uses Auto-07p's own `IEQUIB=1` (the *default*,
and the only value this directory has not exercised before): the
origin is still the equilibrium sought, but its own coordinates are
genuine continuation unknowns, solved for alongside the orbit itself,
starting from the initial guess (0, 0, 0) `starting_point` (matching
the real demo's own STPNT) provides via
`auto.HOMCONT_EQUILIBRIUM_STATE_INDEX` - no `pvls` callback is needed
at all here (unlike every `IEQUIB=0`/`-1`/`-2` port in this directory
so far).

Run 1 uses Auto-07p's own homotopy starting method (`ISTART=3`, see
`auto.restart`'s own docstring and the manual's own "Starting
Strategies" section): starting from a tiny step into the origin's own
one-dimensional unstable manifold (`epsilon_0` = 1e-5, stored at
`PAR(12 + IEQUIB*NDIM)` = `PAR(15)` here), it continues the truncated
orbit's own length (`PAR(11)`, Auto-07p's own reserved "PERIOD" column
for a HomCont run) together with `PAR(17)` (`omega_1`, this method's
own dummy "distance from the stable manifold" parameter) until
`omega_1` reaches zero - meaning the orbit's own right-hand end point
has landed back in the plane tangent to the stable manifold, giving a
genuine (if still short) homoclinic orbit.

Run 2 restarts from there (`'UZ1'`) and continues growing the
truncated orbit's own length in `PAR(11)` and `a` (still using the
homotopy method, `ISTART=3`, to keep `omega_1` pinned at zero) until
the length reaches 300, then Run 3 continues further, to 1000 - each
run only needs its own single `uzr` hit (`'UZ1'`) since the orbit's
own length only ever grows.

Run 4 stops using the homotopy method (`ISTART=0`) and continues in
`a` (`PAR(2)`) and `c` (`PAR(1)`) toward `a=0`, monitoring one of
Auto-07p's own HomCont "test functions" (`ipsi=[2]`, the same `PAR(22)`
= `IPSI(i)+20` convention `homoclinic_bifurcation_electronic_circuit.py`
already establishes) to locate a Belyakov point (a codimension-two
point where a real leading stable eigenvalue becomes complex) along
the way. `a` crosses each of its own six `uzr` targets twice (once as
it decreases toward a fold, once again as it increases back past the
fold) - the fifth crossing chronologically (`'UZ5'`, not a fixed label
number - see this module's own docstring header) lands almost exactly
at `a=0`, the target orbit: past the Belyakov point, this equilibrium
has one positive eigenvalue and a complex-conjugate pair with negative
real part, a genuine Shil'nikov saddle-focus.

Run 5 turns `ITWIST` on (0 -> 1) and takes the same single dummy
Newton step for the adjoint every other `ITWIST`-enabling run in this
directory takes (see, e.g., korteweg_de_vries_three_homoclinic_orbit_
continuation.py's own Run 2) - `icu` here is `[9, 3]` (`PAR(9)`, an
otherwise-unused dummy slot, plus `epsilon` itself, included only to
keep the free-parameter count matched to what turning on the adjoint
needs; `epsilon` barely moves) with `NMX=2`.

Run 6 restarts from there and begins 2-homoclinic branch switching:
`ISTART=-2` (see this module's own Korteweg-de Vries sibling's
docstring for the general N-homoclinic mechanism - here N=2, so the
orbit splits into 3 copies, with a single intermediate "Lin gap"
`T_1=PAR(21)`, `epsilon_1=PAR(22)`). `icu` is `[21, 1, 22]`: widen
`T_1` and `c`, and drive `epsilon_1` toward zero. Because a Shil'nikov
saddle-focus has *infinitely* many 2-homoclinic orbits accumulating on
the original 1-homoclinic one (Shil'nikov's own theorem), `epsilon_1`
crosses zero *many* times as `T_1` decreases - each crossing (`uzr={22:
0.0}`) is a distinct, genuine 2-homoclinic orbit, differing from its
neighbors by roughly one extra half-turn around the equilibrium before
the orbit's own big excursion through phase space (this is why
successive `uzr` hits' own `T_1` values are each roughly 20 apart
throughout the run, while `c` itself barely moves at all).

Run 7 restarts from one specific 2-homoclinic orbit found this way -
the real demo's own `fnb.auto` picks the third-from-last `uzr` hit
(`r6('UZ')[-3]`, reproduced below as `uz_points_6[-3]`, not any
particular label number) - and, following the manual's own suggested
"exercise to the reader" (turning `ISTART` back to an ordinary value
and `ITWIST` back to 0, the same collapse-back-to-an-ordinary-orbit
idiom `kdv`'s own Run 7 already demonstrates), continues this genuine
2-homoclinic orbit as a normal homoclinic orbit in `a` and `c`,
crossing the same six `a` targets Run 4 already used, now with fold
detection turned on (`ilp=1`) since Run 4 already found one.

Every value below matches the real installed Auto-07p (the auto-07p
Debian package) running fnb.auto unmodified to 5-7 significant digits
throughout Runs 1-5 and 7, at every labeled point along the way (not
just each run's own endpoint) - including reproducing the same
restart-label selections (`'UZ1'`/`'UZ5'`/`[-3]`) to the same
underlying orbits `fnb.auto` itself selects. Run 6 - a fixed-step run
(`DSMIN` equals `abs(DS)`, so a corrector failure can never be worked
around by retrying with a smaller step) tracing the same genuine
2-homoclinic orbit through 24 consecutive `uzr` hits (`T1` matching
real Auto-07p to 3-5 significant digits at each one, since - much like
korteweg_de_vries_three_homoclinic_orbit_continuation.py's own Run 4 -
small differences compound over hundreds of steps between two
otherwise-identical implementations near this kind of repeatedly-
crossing structure) - reaches its own genuine `ABNORMAL_TERMINATION`
one step before real Auto-07p's own final, ordinary end point; Run 7
(which restarts from the third-from-last of those 24 already-matching
orbits, found identically either way) is unaffected and matches real
Auto-07p to 5-6 significant digits throughout regardless. Needed no
new bifpy feature work: `IEQUIB=1` (this demo's own, and this
directory's first use of it) is, like `ITWIST`/`ISTART`, already a
plain pass-through settings entry - no bifpy code change was needed to
exercise it correctly end-to-end for the first time.

Ends by plotting Runs 4 and 7 together with bifpy.diagrams.bifurcation_diagram:
a against c (icu_4's and icu_7's own shared first two entries). fnb
ships no plaut04.rc of its own, and the real demo's own fnb.auto script
never calls plot() either - there is no reference view of any kind to
match here, the same situation
fitzhugh_nagumo_inclination_flip_continuation.py's own docstring
already covers. Run 4's own branch is the one that finds the
Shil'nikov saddle-focus in the first place (its own UZ5 - see this
module's own docstring above); Run 7's own branch is the genuine
2-homoclinic orbit found by branch-switching there, continued as an
ordinary homoclinic orbit in the same two parameters - the two share
one axis pair naturally, showing how the 2-homoclinic branch relates
to the original 1-homoclinic one in (a, c) space. Uses coloring="type"
rather than stability - IPS_HOMCONT has no evaluated stability,
matching homoclinic_bifurcation_electronic_circuit.py's own reasoning.

Run this example with:

    source .venv/bin/activate
    python examples/auto/fitzhugh_nagumo_shilnikov_branch_switching_continuation.py
"""

import matplotlib.pyplot as plt

from bifpy import auto, diagrams


def fitzhugh_nagumo_traveling_wave(state, parameters):
    """The traveling-wave ODE's own right-hand side, evaluated at the
    given state (containing u, v, w) and parameters (containing c, a,
    epsilon, then Auto-07p's own HomCont bookkeeping) - matching
    fhn.c's own FUNC exactly (its own gamma=0 already folded in: the
    real FUNC never subtracts a gamma*w term at all).
    """
    u, v, w = state[0], state[1], state[2]
    c, a, epsilon = parameters[0], parameters[1], parameters[2]
    return [
        v,
        c * v + u * (u - a) * (u - 1.0) + w,
        epsilon * u / c,
    ]


def make_jac(icu):
    """Builds fitzhugh_nagumo_traveling_wave's own analytic-derivative
    pair for the given icu, matching fhn.c's own DFDU/DFDP exactly:
    DFDP only ever has nonzero entries for c, a and epsilon (PAR(1-3))
    - every other icu entry used across the seven runs below (9, 17,
    21, 22 - HomCont's own reserved bookkeeping slots) gets an all-zero
    column here too, exactly matching fhn.c's own DFDP, which never
    computes anything for them either.
    """
    def jac(state, parameters):
        u, v = state[0], state[1]
        c, a, epsilon = parameters[0], parameters[1], parameters[2]
        d_equations_d_state = [
            [0.0, 1.0, 0.0],
            [3.0 * u ** 2 - 2.0 * (a + 1.0) * u + a, c, 1.0],
            [epsilon / c, 0.0, 0.0],
        ]
        column_by_index = {
            1: (0.0, v, -epsilon * u / c ** 2),
            2: (0.0, -u * (u - 1.0), 0.0),
            3: (0.0, 0.0, u / c),
        }
        zero = (0.0, 0.0, 0.0)
        d_equations_d_icu = [
            [column_by_index.get(index, zero)[row] for index in icu]
            for row in range(3)
        ]
        return d_equations_d_state, d_equations_d_icu

    return jac


def starting_point(state, parameters, normalized_time):
    """Sets c=0.21, a=0.2, epsilon=0.0025, Auto-07p's own reserved
    truncated-orbit-length parameter (PAR(11) -
    auto.HOMCONT_ORBIT_LENGTH_INDEX) to 0.1, an initial guess of
    (0, 0, 0) for the equilibrium being solved for (PAR(12)-PAR(14) -
    auto.HOMCONT_EQUILIBRIUM_STATE_INDEX, IEQUIB=1's own convention -
    see this module's own docstring), and the homotopy-method's own
    epsilon_0=1e-5 at PAR(12+IEQUIB*NDIM)=PAR(15) (IEQUIB=1, NDIM=3
    here) - matching fhn.c's own STPNT exactly, its own `ISTART=3`
    branch. state itself is left untouched: Run 1's own homotopy start
    (ISTART=3) builds its own tiny initial orbit internally from these
    parameter values alone, not from any explicit U=...(T) formula.
    """
    parameters[0] = 0.21
    parameters[1] = 0.2
    parameters[2] = 0.0025
    orbit_length_index = auto.HOMCONT_ORBIT_LENGTH_INDEX - 1
    parameters[orbit_length_index] = 0.1
    equilibrium_index = auto.HOMCONT_EQUILIBRIUM_STATE_INDEX - 1
    parameters[equilibrium_index] = 0.0
    parameters[equilibrium_index + 1] = 0.0
    parameters[equilibrium_index + 2] = 0.0
    parameters[equilibrium_index + 3] = 1e-5


def print_points(points, columns):
    for point in points:
        if point.point_type.name == "REGULAR":
            continue
        parameter_values = "  ".join(f"{name}={point.all_parameters[index]:14.8g}" for name, index in columns)
        print(f"  {point.point_type.name:<21}  label={point.label:<3}  {parameter_values}")


def main():
    base = dict(
        ips=auto.IPS_HOMCONT,      # HomCont: continuing a homoclinic orbit
        ndim=3,                    # three state variables: u, v, w
        npar=14,                   # the model has three real parameters (c, a, epsilon); the rest of PAR is HomCont's own bookkeeping
        nbc=0, nint=0,             # HomCont's own machinery supplies the boundary/integral conditions a homoclinic orbit needs
        ncol=4, iad=1,             # 4 collocation points per mesh interval, re-adapted every step
        isp=0,                     # detect no special points beyond folds
        mxbf=0,                    # no automatic branch-switching
        iads=1,                    # let Auto-07p adapt its step size automatically
        itmx=10, itnw=7, nwtn=3,   # Auto-07p's own Newton-iteration tuning constants
        jac=1,                     # use the analytic Jacobian above - matches the real demo's own JAC=1
        rl0=-1e300, rl1=1e300,     # no bound on any free parameter
        a0=-1e300, a1=1e300,       # no bound on the solution measure
        iplt=0,                    # report the L2-norm as the solution measure (Auto-07p's own default)
        nunstab=-1, nstab=-1,      # detect the origin's own stable/unstable manifold dimensions automatically
        iequib=1,                  # the equilibrium is solved for during continuation - see this module's own docstring
        isw=1,                     # every run/restart below widens icu or switches ISTART, never a branch switch
        iid=3,                     # matches every c.fhn.* file's own IID=3
    )
    period_columns = [("period", auto.HOMCONT_ORBIT_LENGTH_INDEX - 1), ("PAR(17)", 16)]

    print("Run 1: homotopy start from the unstable manifold (ISTART=3)...")
    settings_1 = dict(
        base, ilp=0, ntst=25, nmx=50, npr=10,
        ds=0.1, dsmin=0.001, dsmax=2.0,
        epsl=1e-7, epsu=1e-7, epss=1e-5,
        itwist=0, istart=3,
    )
    icu_1 = [11, 17]
    result_1 = auto.run(
        fitzhugh_nagumo_traveling_wave, starting_point, settings_1,
        icu=icu_1, jac=make_jac(icu_1), uzr={17: 0.0},
    )
    print_points(result_1.branches[0].points, period_columns)
    uz_points_1 = [p for p in result_1.branches[0].points if p.point_type == auto.PointType.USER_SPECIFIED_VALUE]
    seed_2 = uz_points_1[0]

    print("\nRun 2: growing the truncated orbit's own length to 300...")
    settings_2 = dict(
        base, ilp=0, ntst=25, nmx=200, npr=50,
        ds=0.2, dsmin=0.001, dsmax=5.0,
        epsl=1e-7, epsu=1e-7, epss=1e-5,
        itwist=0, istart=3,
    )
    icu_2 = [11, 2]
    result_2 = auto.restart(
        fitzhugh_nagumo_traveling_wave, settings_2,
        restart_point=seed_2, isw=1,
        icu=icu_2, jac=make_jac(icu_2), uzr={11: [300.0, 1000.0]},
    )
    print_points(result_2.branches[0].points, [("period", auto.HOMCONT_ORBIT_LENGTH_INDEX - 1), ("a", 1)])
    uz_points_2 = [p for p in result_2.branches[0].points if p.point_type == auto.PointType.USER_SPECIFIED_VALUE]
    seed_3 = uz_points_2[0]

    print("\nRun 3: growing the truncated orbit's own length further, to 1000...")
    settings_3 = dict(
        base, ilp=0, ntst=25, nmx=100, npr=50,
        ds=1.0, dsmin=0.001, dsmax=10.0,
        epsl=1e-7, epsu=1e-7, epss=1e-5,
        itwist=0, istart=0,
    )
    icu_3 = [11, 2]
    result_3 = auto.restart(
        fitzhugh_nagumo_traveling_wave, settings_3,
        restart_point=seed_3, isw=1,
        icu=icu_3, jac=make_jac(icu_3), uzr={11: [300.0, 1000.0]},
    )
    print_points(result_3.branches[0].points, [("period", auto.HOMCONT_ORBIT_LENGTH_INDEX - 1), ("a", 1)])
    uz_points_3 = [p for p in result_3.branches[0].points if p.point_type == auto.PointType.USER_SPECIFIED_VALUE]
    seed_4 = uz_points_3[0]

    print("\nRun 4: continuing in a and c toward a=0, monitoring for a Belyakov point...")
    settings_4 = dict(
        base, ilp=1, ntst=80, nmx=195, npr=200,
        ds=-0.01, dsmin=0.0001, dsmax=0.01,
        epsl=1e-8, epsu=1e-8, epss=1e-6,
        itwist=0, istart=0,
    )
    icu_4 = [2, 1, 22]
    result_4 = auto.restart(
        fitzhugh_nagumo_traveling_wave, settings_4,
        restart_point=seed_4, isw=1,
        icu=icu_4, jac=make_jac(icu_4), ipsi=[2],
        uzr={22: 0.0, 2: [0.0, -0.01, 0.02, 0.05, 0.1, 0.2]},
    )
    print_points(result_4.branches[0].points, [("a", 1), ("c", 0), ("PAR(22)", 21)])
    uz_points_4 = [p for p in result_4.branches[0].points if p.point_type == auto.PointType.USER_SPECIFIED_VALUE]
    seed_5 = uz_points_4[4]
    print(f"  -> restarting run 5 from UZ5 (label={seed_5.label}, a={seed_5.all_parameters[1]:.6f} - the Shil'nikov saddle-focus)")

    print("\nRun 5: turning on ITWIST and taking a dummy Newton step for the adjoint...")
    settings_5 = dict(
        base, ilp=0, ntst=80, nmx=2, npr=20,
        ds=-1.0, dsmin=0.0001, dsmax=15.0,
        epsl=1e-8, epsu=1e-8, epss=1e-6,
        itwist=1, istart=0,
    )
    icu_5 = [9, 3]
    result_5 = auto.restart(
        fitzhugh_nagumo_traveling_wave, settings_5,
        restart_point=seed_5, isw=1,
        icu=icu_5, jac=make_jac(icu_5), uzr={22: [-0.1, 0.1]},
    )
    print_points(result_5.branches[0].points, [("PAR(9)", 8), ("epsilon", 2)])
    seed_6 = result_5.branches[0].points[-1]

    print("\nRun 6: opening a Lin gap (branch switching, ISTART=-2)...")
    settings_6 = dict(
        base, ilp=0, ntst=80, nmx=1000, npr=200,
        ds=-1.3, dsmin=1.3, dsmax=5.0,
        epsl=1e-8, epsu=1e-8, epss=1e-6,
        itwist=1, istart=-2,
    )
    icu_6 = [21, 1, 22]
    result_6 = auto.restart(
        fitzhugh_nagumo_traveling_wave, settings_6,
        restart_point=seed_6, isw=1,
        icu=icu_6, jac=make_jac(icu_6), uzr={22: 0.0},
    )
    print_points(result_6.branches[0].points, [("T1=PAR(21)", 20), ("c", 0), ("eps1=PAR(22)", 21)])
    uz_points_6 = [p for p in result_6.branches[0].points if p.point_type == auto.PointType.USER_SPECIFIED_VALUE]
    seed_7 = uz_points_6[-3]
    print(f"  -> restarting run 7 from the third-from-last UZ (label={seed_7.label}, T1={seed_7.all_parameters[20]:.4f})")

    print("\nRun 7: continuing this 2-homoclinic orbit as an ordinary homoclinic orbit...")
    settings_7 = dict(
        base, ilp=1, ntst=80, nmx=100, npr=20,
        ds=-0.2, dsmin=0.0001, dsmax=15.0,
        epsl=1e-7, epsu=1e-7, epss=1e-5,
        itwist=0, istart=0,
    )
    icu_7 = [2, 1]
    result_7 = auto.restart(
        fitzhugh_nagumo_traveling_wave, settings_7,
        restart_point=seed_7, isw=1,
        icu=icu_7, jac=make_jac(icu_7),
        uzr={2: [0.0, -0.01, 0.02, 0.05, 0.1, 0.2]},
    )
    print_points(result_7.branches[0].points, [("a", 1), ("c", 0)])

    ax = diagrams.bifurcation_diagram(result_4, x=0, y=1)
    diagrams.bifurcation_diagram(result_7, x=0, y=1, ax=ax, legend=False)
    ax.set_xlabel("a")
    ax.set_ylabel("c")
    ax.set_title("fnb: FitzHugh-Nagumo Shil'nikov branch switching")
    plt.show()


if __name__ == "__main__":
    main()
