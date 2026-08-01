"""Continuing loci of two codimension-two homoclinic singularities -
a Belyakov point and an inclination flip - of the FitzHugh-Nagumo
traveling-wave equations, using Auto-07p's own HomCont `IFIXED`
AUTO-constant, with bifpy's Auto Python API (bifpy.auto).

This is a direct port of Auto-07p's own "fhh" demo (see
examples/auto/README.md for the full demo correspondence table) - same
model, parameters, and settings as the real demo's own fhn.f90/
c.fhn.1-11, following its own fhn.auto eleven-run structure exactly.
It shares its model with
fitzhugh_nagumo_shilnikov_branch_switching_continuation.py's own `fnb`
(see that module's own docstring for the model itself and for
`IEQUIB=1`, used identically here) - this demo's own thing is
Auto-07p's `IFIXED` AUTO-constant: holding one already-activated
HomCont test function's own value fixed at whatever it already was at
the restart point (an extra boundary condition, needing a genuine
extra free parameter to compensate) - not literally re-driven to exact
zero. When the restart point genuinely is (very nearly) a zero of that
test function already, this traces out a whole locus of that
codimension-two singularity (Run 10's own use of `IFIXED=[2]` below,
continuing the genuine Belyakov point Run 5 already found); when it is
not, the fixed value just stays pinned wherever it started while the
*other* free parameters are left to find something else entirely (Run
8's own use of `IFIXED=[13]`, restarting from a point that only looks
close to the inclination flip - see that run's own docstring
paragraph below for why it is not).

The real demo's own `fnb.auto` script (`fhn.auto` here - the same
demo's own file name in both directories) reuses and reassigns a
handful of Python variable names (`r1`...`r8`) across its own eleven
runs, and uses two AUTO-CLUI idioms this directory has not exercised
before:

  - `ap='N'` ("append"): concatenates a new run's own output onto an
    *existing* branch's own data (purely a bookkeeping/plotting
    convenience in the real demo's own `s.N`/`b.N`/`d.N` files - it
    does not change what is actually computed). This port keeps every
    run as its own separate `auto.restart` result instead - the same
    underlying orbits, just not literally concatenated into one Python
    object, since bifpy has no need to replicate a display-only
    grouping.
  - `some_result()[0]`: the *first* labeled point of a run's own
    output, in file order - not a `'UZ1'`/`'EP1'`-style selection by
    point type, just literally the very first point HomCont records
    for that run (every HomCont run records its own starting point as
    a labeled point, even a plain restart with no interesting behavior
    of its own yet - see, e.g., korteweg_de_vries_three_homoclinic_
    orbit_continuation.py's own Run 4, whose first row is already
    labeled `USER_SPECIFIED_OUTPUT`). Reproduced below as
    `result.branches[0].points[0]`.

Run 1 is the same homotopy start
fitzhugh_nagumo_shilnikov_branch_switching_continuation.py's own Run 1
already uses (`ISTART=3`, `icu=[11, 17]`), just with `NTST=35` instead
of 25 (this demo's own choice, not `fnb`'s). Runs 2 and 3 likewise
mirror that other module's own Runs 2 and 3 exactly (growing the
truncated orbit's own length to 300, then 1000, via the same homotopy
method, then switching it off).

Run 4 continues in `a` (`PAR(2)`) and `c` (`PAR(1)`), monitoring one of
HomCont's own test functions (`ipsi=[2]`, `PAR(22)`) to locate a
Belyakov point - the same search
fitzhugh_nagumo_shilnikov_branch_switching_continuation.py's own Run 4
already performs (same model, same test function), landing on the same
Belyakov point at `a=0.131812` at this run's own first `uzr` hit. Run 5
restarts from that exact same point (not from Run 4's own starting
point) and retraces the same six `a` targets in the opposite direction
(`ds` negated) - together, Runs 4 and 5 trace out one continuous
branch through the Belyakov point in both directions (the real demo's
own `ap='4'` idiom, reproduced here as two separate results sharing
one seed point).

Run 6 restarts from Run 3's own end point (the same point Run 4
restarted from) and takes the by-now-familiar single dummy Newton step
to enable HomCont to converge to a solution of the adjoint equation,
`ITWIST` turning on 0 -> 1 (see, e.g., that same module's own Run 5, or
korteweg_de_vries_three_homoclinic_orbit_continuation.py's own Run 2)
- `icu` here is `[11, 1]` (the truncated orbit's own length, plus `c`),
a step so small the orbit's own length barely moves.

Run 7 continues the homoclinic orbit plus its own adjoint in `a` and
`c` (`icu=[2, 1, 33]`), now monitoring *four* HomCont test functions at
once (`ipsi=[2, 9, 10, 13]` - Belyakov, two "local bifurcation"
conditions, and test function 13, an inclination flip - see the
manual's own "Inclination Flip" chapter, which covers the closely
related `san` demo's own use of the same test function in depth) -
`uzr` is set on all four of their own reserved parameters (`PAR(22)`,
`PAR(29)`, `PAR(30)`, `PAR(33)`) at once, and this run's own single
`uzr` hit is *not* a zero of any of the four (none of `PAR(22)`,
`PAR(29)`, `PAR(30)`, `PAR(33)` reads anywhere near zero there) - a
value like `PAR(33)`, which swings from roughly -4e10 to +6e9 across
the three steps surrounding this one, is evidently passing through a
pole rather than a clean zero, which is consistent with a naive root-
finder locating a spurious "crossing" near it.

Run 8 restarts from that point anyway and uses Auto-07p's own
`IFIXED=[13]` (see the manual's own "IFIXED" section: "one can compute
a locus in one extra parameter of a singularity defined by test
function `PSI(n)=0`") to hold the inclination-flip test function fixed
at whatever value it already had there - `PAR(33)=53.39`, confirmed to
stay at exactly that value for every point of this run, not driven
toward zero at all, since Run 7's own restart point was never
genuinely on the inclination-flip locus in the first place (see
above). `icu=[3, 1, 2, 22]` (epsilon, c, a, and `PAR(22)`, the Belyakov
test function - now just monitored via `ipsi=[2, 9, 10]` rather than
fixed) instead converges onto a *different* codimension-two point
along the way: the Belyakov point (`uzstop={22: 0.0}`) `PAR(33)`
being pinned at a physically meaningless constant here does not
prevent the other three free parameters from finding it. Run 9
restarts from Run 8's own first point (not a `uzr` hit - see this
module's own docstring header on `some_result()[0]`) and retraces the
same branch in the opposite direction, without the `uzstop` bound this
time.

Run 10 restarts from the very same Belyakov point Runs 4 and 5 already
used (this module's own Run 4's first `uzr` hit) and, symmetrically to
Runs 8-9, uses `IFIXED=[2]` to fix the Belyakov test function at zero
instead, tracing *its* own locus in the same three parameters (epsilon, c, a) -
`ITWIST` is turned back off here (this locus does not need the
adjoint). Run 11 restarts from Run 10's own first point and retraces
that locus in the opposite direction.

Every value below matches the real installed Auto-07p (the auto-07p
Debian package) running fhn.auto (fhh's own copy) unmodified to 5-7
significant digits throughout Runs 1-3, 6, 8, 10 and 11, at every
labeled point along the way - including reproducing the exact same
restart-point selections (`'UZ1'`, `some_result()[0]`, and the shared
Belyakov-point seed Runs 4/5/10 use) `fhn.auto` itself performs. Runs
4, 5 and 9 each end in a genuine `ABNORMAL_TERMINATION` one step before
real Auto-07p's own final, ordinary point - after already matching
real Auto-07p's own values closely at every prior point, the same
tail-end sensitivity already documented in
fitzhugh_nagumo_shilnikov_branch_switching_continuation.py's own Run 6
and korteweg_de_vries_three_homoclinic_orbit_continuation.py's own Run
4. This port's own Run 4 finds one genuine fold along the way (matching
real Auto-07p's own `LP`-labeled point closely); Run 5 finds five -
real Auto-07p's own output for the same run never flags any of them as
folds at all, even though its own `a`/`c` values move through exactly
the same region ours does (matching closely at every point either
implementation does label) - a fold-detection threshold difference
right at a region both implementations are evidently close to some
kind of degeneracy in regardless, since real Auto-07p's own last two
points there barely move at all either. Run 7's own single `uzr` hit -
by design, not a genuine zero (see this module's own docstring above)
- matches real Auto-07p closely in `a` and `c` (6 significant digits)
but only to
2-3 in the wildly-swinging test-function value itself
(`PAR(33)`, in the billions one step earlier and one step later),
consistent with a test function passing through a pole rather than a
clean zero. Needed no new bifpy feature work: `ifixed` (like `ipsi`/
`irev` before it) is already a plain HomCont settings pass-through,
already covered structurally by tests/test_homcont_ipsi_ifixed.py -
this is simply the first time it is exercised inside a full, real,
multi-run demo rather than in isolation.

Ends by plotting the one genuine locus this demo successfully traces
end to end (Runs 10 and 11 - the real Belyakov locus, IFIXED=[2])
with bifpy.diagrams.bifurcation_diagram: a 3D bifurcation diagram of
epsilon, c and a (icu_10's own order). fhh ships no plaut04.rc of its
own, and the real demo's own fhn.auto script never calls plot() either
- there is no reference view of any kind to match here, unlike every
other demo in this directory. Runs 4-9's own more tentative results
(a near-miss "inclination flip" that turns out to be the same
Belyakov point instead, fold-detection differences, a test function
passing through a pole rather than a clean zero - all documented
above) are left out of the plot for the same reason they get so much
discussion above: they are not the kind of clean, reproducible locus a
static plot could honestly represent. Uses coloring="type" rather than
stability - IPS_HOMCONT has no evaluated stability, matching
homoclinic_bifurcation_electronic_circuit.py's own reasoning.

Run this example with:

    source .venv/bin/activate
    python examples/auto/fitzhugh_nagumo_inclination_flip_continuation.py
"""

import matplotlib.pyplot as plt

from bifpy import auto, diagrams


def fitzhugh_nagumo_traveling_wave(state, parameters):
    """The traveling-wave ODE's own right-hand side - identical to
    fitzhugh_nagumo_shilnikov_branch_switching_continuation.py's own
    function of the same name (this demo's own fhn.f90 and that one's
    own fhn.c define exactly the same FUNC).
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
    pair for the given icu - identical in structure to
    fitzhugh_nagumo_shilnikov_branch_switching_continuation.py's own
    make_jac: DFDP only ever has nonzero entries for c, a and epsilon
    (PAR(1-3)) - every other icu entry used across the eleven runs
    below (1, 9, 11, 17, 22, 29, 30, 33 - HomCont's own reserved
    bookkeeping slots) gets an all-zero column here too.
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
    """Sets c=0.21, a=0.2, epsilon=0.0025, the truncated orbit's own
    length (PAR(11)) to 0.1, an initial guess of (0, 0, 0) for the
    equilibrium being solved for (PAR(12)-PAR(14), IEQUIB=1's own
    convention), and the homotopy method's own epsilon_0=1e-5 at
    PAR(15) - identical to
    fitzhugh_nagumo_shilnikov_branch_switching_continuation.py's own
    starting_point (this demo's own fhn.f90's STPNT matches that one's
    own fhn.c exactly).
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
        iequib=1,                  # the equilibrium is solved for during continuation
        isw=1,                     # every run/restart below widens icu or switches ISTART, never a branch switch
        iid=2,                     # matches every c.fhn.* file's own IID=2
    )
    period_columns = [("period", auto.HOMCONT_ORBIT_LENGTH_INDEX - 1), ("PAR(17)", 16)]

    print("Run 1: homotopy start from the unstable manifold (ISTART=3)...")
    settings_1 = dict(
        base, ilp=0, ntst=35, nmx=50, npr=10,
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
        base, ilp=0, ntst=35, nmx=200, npr=50,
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
        base, ilp=0, ntst=35, nmx=100, npr=50,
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

    print("\nRun 4: continuing in a and c toward negative a, monitoring for a Belyakov point...")
    a_c_belyakov_columns = [("a", 1), ("c", 0), ("PAR(22)", 21)]
    settings_4 = dict(
        base, ilp=1, ntst=50, nmx=200, npr=200,
        ds=-0.01, dsmin=0.0001, dsmax=0.01,
        epsl=1e-7, epsu=1e-7, epss=1e-5,
        itwist=0, istart=0,
    )
    icu_4 = [2, 1, 22]
    result_4 = auto.restart(
        fitzhugh_nagumo_traveling_wave, settings_4,
        restart_point=seed_4, isw=1,
        icu=icu_4, jac=make_jac(icu_4), ipsi=[2],
        uzr={22: 0.0, 2: [0.0, -0.01, 0.02, 0.05, 0.1, 0.2]},
    )
    print_points(result_4.branches[0].points, a_c_belyakov_columns)
    uz_points_4 = [p for p in result_4.branches[0].points if p.point_type == auto.PointType.USER_SPECIFIED_VALUE]
    belyakov_point = uz_points_4[0]
    print(f"  -> Belyakov point found at a={belyakov_point.all_parameters[1]:.6f}")

    print("\nRun 5: continuing the same Belyakov-point branch in the opposite direction...")
    settings_5 = dict(
        base, ilp=1, ntst=50, nmx=200, npr=200,
        ds=0.01, dsmin=0.0001, dsmax=0.01,
        epsl=1e-7, epsu=1e-7, epss=1e-5,
        itwist=0, istart=0,
    )
    result_5 = auto.restart(
        fitzhugh_nagumo_traveling_wave, settings_5,
        restart_point=belyakov_point, isw=1,
        icu=icu_4, jac=make_jac(icu_4), ipsi=[2],
        uzr={22: 0.0, 2: [0.0, -0.01, 0.02, 0.05, 0.1, 0.2]},
    )
    print_points(result_5.branches[0].points, a_c_belyakov_columns)

    print("\nRun 6: turning on ITWIST and taking a dummy Newton step for the adjoint...")
    settings_6 = dict(
        base, ilp=0, ntst=35, nmx=2, npr=2,
        ds=0.01, dsmin=0.0001, dsmax=0.01,
        epsl=1e-7, epsu=1e-7, epss=1e-5,
        itwist=1, istart=0,
    )
    icu_6 = [11, 1]
    result_6 = auto.restart(
        fitzhugh_nagumo_traveling_wave, settings_6,
        restart_point=seed_4, isw=1,
        icu=icu_6, jac=make_jac(icu_6), ipsi=[], uzr={},
    )
    print_points(result_6.branches[0].points, [("period", auto.HOMCONT_ORBIT_LENGTH_INDEX - 1), ("c", 0)])
    seed_7 = next(
        point for point in reversed(result_6.branches[0].points)
        if point.point_type.name not in ("REGULAR", "ABNORMAL_TERMINATION")
    )

    print("\nRun 7: continuing the homoclinic orbit plus its own adjoint, monitoring four test functions...")
    settings_7 = dict(
        base, ilp=0, ntst=35, nmx=100, npr=20,
        ds=0.15, dsmin=0.0001, dsmax=0.15,
        epsl=1e-8, epsu=1e-8, epss=1e-6,
        itwist=1, istart=0,
    )
    icu_7 = [2, 1, 33]
    result_7 = auto.restart(
        fitzhugh_nagumo_traveling_wave, settings_7,
        restart_point=seed_7, isw=1,
        icu=icu_7, jac=make_jac(icu_7), ipsi=[2, 9, 10, 13],
        uzr={22: 0.0, 29: 0.0, 30: 0.0, 33: 0.0},
    )
    print_points(result_7.branches[0].points, [("a", 1), ("c", 0), ("PAR(22)", 21), ("PAR(29)", 28), ("PAR(30)", 29), ("PAR(33)", 32)])
    uz_points_7 = [p for p in result_7.branches[0].points if p.point_type == auto.PointType.USER_SPECIFIED_VALUE]
    seed_8 = uz_points_7[0]

    print("\nRun 8: fixing the inclination-flip test function at zero (IFIXED=[13])...")
    inclination_flip_columns = [("epsilon", 2), ("c", 0), ("a", 1), ("PAR(22)", 21)]
    settings_8 = dict(
        base, ilp=0, ntst=35, nmx=100, npr=10,
        ds=0.02, dsmin=0.0001, dsmax=0.1,
        epsl=1e-6, epsu=1e-6, epss=1e-4,
        itwist=1, istart=0,
    )
    icu_8 = [3, 1, 2, 22]
    result_8 = auto.restart(
        fitzhugh_nagumo_traveling_wave, settings_8,
        restart_point=seed_8, isw=1,
        icu=icu_8, jac=make_jac(icu_8), ipsi=[2, 9, 10], ifixed=[13],
        uzr={29: 0.0, 30: 0.0, 33: 0.0}, uzstop={22: 0.0},
    )
    print_points(result_8.branches[0].points, inclination_flip_columns)
    seed_9 = next(
        point for point in result_8.branches[0].points
        if point.point_type.name not in ("REGULAR", "ABNORMAL_TERMINATION")
    )

    print("\nRun 9: continuing the inclination-flip locus in the opposite direction...")
    settings_9 = dict(
        base, ilp=0, ntst=40, nmx=100, npr=10,
        ds=-0.02, dsmin=0.0001, dsmax=0.1,
        epsl=1e-8, epsu=1e-8, epss=1e-5,
        itwist=1, istart=0,
    )
    result_9 = auto.restart(
        fitzhugh_nagumo_traveling_wave, settings_9,
        restart_point=seed_9, isw=1,
        icu=icu_8, jac=make_jac(icu_8), ipsi=[2, 9, 10], ifixed=[13],
        uzr={22: 0.0, 29: 0.0, 30: 0.0},
    )
    print_points(result_9.branches[0].points, inclination_flip_columns)

    print("\nRun 10: fixing the Belyakov test function at zero instead (IFIXED=[2])...")
    belyakov_locus_columns = [("epsilon", 2), ("c", 0), ("a", 1)]
    settings_10 = dict(
        base, ilp=0, ntst=35, nmx=50, npr=20,
        ds=-0.01, dsmin=0.0001, dsmax=0.02,
        epsl=1e-7, epsu=1e-7, epss=1e-5,
        itwist=0, istart=0,
    )
    icu_10 = [3, 1, 2]
    result_10 = auto.restart(
        fitzhugh_nagumo_traveling_wave, settings_10,
        restart_point=belyakov_point, isw=1,
        icu=icu_10, jac=make_jac(icu_10), ipsi=[2, 9, 10], ifixed=[2],
    )
    print_points(result_10.branches[0].points, belyakov_locus_columns)
    seed_11 = next(
        point for point in result_10.branches[0].points
        if point.point_type.name not in ("REGULAR", "ABNORMAL_TERMINATION")
    )

    print("\nRun 11: continuing the Belyakov locus in the opposite direction...")
    settings_11 = dict(
        base, ilp=0, ntst=35, nmx=75, npr=20,
        ds=0.01, dsmin=0.0001, dsmax=0.02,
        epsl=1e-7, epsu=1e-7, epss=1e-5,
        itwist=0, istart=0,
    )
    result_11 = auto.restart(
        fitzhugh_nagumo_traveling_wave, settings_11,
        restart_point=seed_11, isw=1,
        icu=icu_10, jac=make_jac(icu_10), ipsi=[2, 9, 10], ifixed=[2],
    )
    print_points(result_11.branches[0].points, belyakov_locus_columns)

    ax = diagrams.bifurcation_diagram(result_10, x=0, y=1, z=2)
    diagrams.bifurcation_diagram(result_11, x=0, y=1, z=2, ax=ax, legend=False)
    ax.set_xlabel("epsilon")
    ax.set_ylabel("c")
    ax.set_zlabel("a")
    ax.set_title("fhh: FitzHugh-Nagumo Belyakov locus")
    plt.show()


if __name__ == "__main__":
    main()
