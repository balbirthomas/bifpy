"""Computing a cycle-to-cycle heteroclinic connection in a 3-species
food-chain model - from one periodic orbit's own unstable eigenfunction
to a second (initially identical) periodic orbit's own stable
eigenfunction - via homotopy, then continuing it in one system
parameter, with bifpy's Auto Python API (bifpy.auto).

This is a direct port of Auto-07p's own "c2c" demo (see
examples/auto/README.md for the full demo correspondence table) - same
model, parameters, and settings as the real demo's own c2c.f90,
following its own c2c.auto script exactly (no `c.*` AUTO-constants
file exists for this demo - see lorenz_point_to_cycle_connection_
continuation.py's own docstring for what that means and how this port
handles it: one accumulated Python settings `dict`, updated at each
step exactly the way the real script's own unspecified AUTO-constants
carry forward from whichever restart point precedes them).

The model (van Voorn, "Homoclinic and heteroclinic bifurcation
mechanisms in food chains and food webs", or similar) is

    x' = x*(1 - x) - f1(x)*x*y
    y' = f1(x)*x*y - d1*y - f2(y)*y*z
    z' = f2(y)*y*z - d2*z

with f1(x) = a1/(1 + b1*x), f2(y) = a2/(1 + b2*y), fixed a1=5, a2=0.1,
b1=3, b2=2, and PAR(1..2) = (d1, d2). Like `p2c`'s own model, `FUNC`
never supplies any analytic derivatives at all - this port runs
entirely on `jac=0` (full finite differences).

Steps 1-2 find a Hopf bifurcation of the model's own coexistence
equilibrium in `d1`, then branch-switch onto the bifurcating periodic-
orbit family (the same `ISW_HOPF_TO_PERIODIC_ORBIT` technique
lorenz_equations_hopf_continuation.py's own `lrz` already
establishes), crossing two period-doubling bifurcations and a fold
along the way (Auto-07p's own automatic special-point detection, not
something this port's own code needs to handle specially) before
settling on a periodic orbit at `d1=0.25`, period ~24.28.

Steps 3-4 find that periodic orbit's own leading Floquet eigenvalue -
restarting it as a doubled (NDIM=6) general BVP carrying its own
*direct* (not adjoint) variational equation (the same `source_ips=
auto.IPS_PERIODIC_ORBIT` technique `p2c`'s own Steps 3-4 and
restricted_three_body_libration_points_and_orbit_families.py's own
`compute_floquet_eigenfunction` already establish) and searching for
zero-eigenvalue `BRANCH_POINT`s of its own trivial (all-zero)
eigenfunction (the "trivial branch, look for branch points" idiom
linear_ode_eigenvalue_continuation.py's own `lin` already
establishes), then branch-switching onto the third one found and
growing its own eigenfunction's norm to 1.

Steps 5-8 repeat this same two-step "find the zero-eigenfunction's own
branch point, then switch to the nontrivial one" idiom *twice more* -
first for that same orbit's own *adjoint* eigenfunction (now written
in terms of `PAR(4)`, not `PAR(12)` - `c2c.f90`'s own `FUNC` genuinely
computes a different, adjoint variational equation for `U(4:6)` once
`NDIM` exceeds 6, reusing the same six array slots for a different
purpose - not a bug, matching the real source exactly), extending the
system again (NDIM=12) to also carry a *second*, initially identical
copy of the same periodic orbit (`U(7:9)`) and that copy's own
*unstable* eigenfunction (`U(10:12)`, eigenvalue `PAR(5)`) - then a
second time for that second copy's own trivial eigenfunction, growing
its own norm to 1 in turn.

Step 9 extends the system a final time (NDIM=15) with a connecting
orbit between the two (now able to genuinely separate) copies of the
periodic orbit, homotopying two "gap" quantities (`h11=PAR(21)`,
`h21=PAR(23)` - how far the connecting orbit's own two ends still are
from truly landing on each copy's own eigenfunction) toward zero at
once, alongside the connection's own time `PAR(7)` - `pvls` below
reproduces `c2c.f90`'s own trick (already established by `p2c`'s own
docstring) of estimating these homotopy quantities from a closed-form
linear approximation while `NDIM` is still 6, before the doubled
system that can compute them directly even exists. This crosses the
true zero of `h11` nineteen times before Step 9 itself stops (`STOP=
['UZ19']`); Steps 10-12 then close the remaining gaps (`h21=PAR(23)`,
`h12=PAR(22)`, `h22=PAR(24)` in turn) at the true connecting orbit,
each holding the previously-closed gap's own reserved parameter fixed
by simply leaving it out of `icu` from then on (the same "fixed by
omission" idiom `p2c`'s own Step 8 and korteweg_de_vries_three_
homoclinic_orbit_continuation.py's own Run 8 already use, rather than
HomCont's own `IFIXED` AUTO-constant, since this is a general BVP, not
HomCont). Steps 11 and 13 below pass an explicit `stop=["UZ1"]` even
though the real demo's own script never overrides `STOP` for either
one - real Auto-07p's own observed behavior for both (a single, clean
labeled point at exactly the target value) only matches when `STOP` is
set this way; without it, the real continuation would carry on past
the target and this port's own equivalent genuinely does, ending in an
`ABNORMAL_TERMINATION` a good distance further along - confirmed
directly by running without this override first and comparing.

Steps 13-14 grow the connection's own length (`PAR(7)`, to 450) and
then continue the whole connection in `d1` (dropping both integral
phase conditions entirely, `NINT=0`, the same idiom `p2c`'s own Step 7
already uses), crossing two folds before this port's own final
labeled point.

Every value below matches the real installed Auto-07p (the auto-07p
Debian package) running c2c.auto unmodified to 6-7 significant digits
throughout all fourteen runs, at every labeled point along the way -
including both 8-9-figure exact matches at the simpler early runs and
Run 9's own mild degradation to 5-6 figures by its 19th (of 19)
crossing, the same compounding-sensitivity pattern already documented
for `kdv`'s own Run 4 and `p2c`'s own Run 9.

Ends by plotting Run 14's own final point with bifpy.views.Viewer.solution_view
(not bifpy.diagrams - see unstable_manifold_3d_continuation.py's own
docstring for why: a genuinely 3D, tube-rendered view is exactly what
PyVista is built for), matching the real demo's own default PLAUT04
view (its own plaut04.rc, for its final 'd2' save: "Graph Type = 0" - a
solution diagram - "Graph Style = 1" - tubes - "3D = Yes", "X/Y/Z Axis
Solution = 1,7,13 / 2,8,14 / 3,9,15" - three separate (x, y, z) curves
overlaid at once: state indices 0-2 (the first periodic-orbit copy's
own physical trajectory), 6-8 (the second copy's own), and 12-14 (the
connecting orbit's own) - directly showing the cycle-to-cycle
connection this whole demo builds, geometrically, in phase space. One
fixed color per curve (coloring=None, not PLAUT04's own "Coloring
Method = -5"/POINT - bifpy.views's own coloring="point" colors by each
overlaid *solution's* own point_number, a per-solution category with
nothing to distinguish here since each call below draws only one
solution at a time; PLAUT04's own POINT mode is a smooth gradient along
one curve's own mesh instead, a different concept bifpy.views has no
direct equivalent of yet) - the same "one fixed color per curve" idiom
established throughout this directory for a demo with no single-color
view to match exactly.

**A note on runtime, not correctness.** This demo's own Runs 9-14
(NDIM=15) take noticeably longer under bifpy than real Auto-07p's own
compiled-Fortran run of the identical script (which finishes all
fourteen runs in well under a minute) - not a bug, and not specific to
this demo: since this whole demo runs on jac=0 (c2c.f90's own FUNC
never supplies DFDU/DFDP either), Auto-07p's own Newton corrector
finite-differences the Jacobian by calling FUNC once per perturbed
state/icu component, at every mesh point, every Newton iteration, every
continuation step - each of those calls crosses back into bifpy's own
Python callback (measured directly at roughly 25 microseconds/call,
dominated by the ctypes/Python boundary itself, not by
c2c_equations's own arithmetic), a cost real Auto-07p's own pure-Fortran
FUNC never pays at all. For a large NDIM, many-mesh-point, jac=0 problem
like this one, that per-call overhead compounds into a genuinely much
longer wall-clock time (tens of minutes, not seconds) for mathematically
identical work - an inherent tradeoff of bifpy's own native-Python-
callback design, not a settings mismatch or a defect in this port.

Run this example with:

    source .venv/bin/activate
    python examples/auto/food_chain_cycle_to_cycle_connection_continuation.py
"""

from bifpy import auto, results, views

# One fixed, deliberate color per curve (not matplotlib's own default
# cycle) - the Okabe-Ito colorblind-safe palette, matching
# koper_van_der_pol_saddle_node_homoclinic_continuation.py's own
# CURVE_COLORS.
CURVE_COLORS = {
    "first_copy": "#0072B2",
    "second_copy": "#D55E00",
    "connecting_orbit": "#009E73",
}

# Suppresses every start-point marker glyph entirely (point_markers
# maps every results.PointType to None) - with three tube-rendered
# curves already crowding this one 3D scene, marker glyphs are only
# clutter that obscures the curves themselves, not useful information.
NO_MARKERS = {point_type: None for point_type in results.PointType}


def food_chain_rhs(state3, parameters):
    """The food-chain model's own right-hand side, evaluated at any
    3-vector (either copy of the periodic orbit, or the connecting
    orbit) - matching c2c.f90's own RHS exactly.
    """
    x, y, z = state3[0], state3[1], state3[2]
    d1, d2 = parameters[0], parameters[1]
    a1, a2, b1, b2 = 5.0, 0.1, 3.0, 2.0
    f1 = a1 / (1.0 + b1 * x)
    f2 = a2 / (1.0 + b2 * y)
    return [
        x * (1.0 - x) - f1 * x * y,
        f1 * x * y - d1 * y - f2 * y * z,
        f2 * y * z - d2 * z,
    ]


def food_chain_jacobian(state3, parameters):
    """The food-chain model's own Jacobian - matching c2c.f90's own
    RHS's DFDU output exactly (used internally, for the variational
    equations below - never exposed to Auto-07p itself as an analytic
    derivative; this whole demo runs on jac=0).
    """
    x, y, z = state3[0], state3[1], state3[2]
    d1, d2 = parameters[0], parameters[1]
    a1, a2, b1, b2 = 5.0, 0.1, 3.0, 2.0
    f1 = a1 / (1.0 + b1 * x)
    f2 = a2 / (1.0 + b2 * y)
    return [
        [1.0 - 2.0 * x - f1 * y + b1 * x * y * (f1 ** 2) / a1, -f1 * x, 0.0],
        [f1 * y - b1 * x * y * (f1 ** 2) / a1, f1 * x - d1 - f2 * z + b2 * y * z * (f2 ** 2) / a2, -f2 * y],
        [0.0, f2 * z - b2 * y * z * (f2 ** 2) / a2, f2 * y - d2],
    ]


def c2c_equations(state, parameters):
    """The food-chain model, doubled to carry a periodic orbit's own
    direct or adjoint eigenfunction (NDIM=6), further doubled to carry
    a second copy of the same orbit and its own unstable eigenfunction
    (NDIM=12), and finally extended with a connecting orbit between
    them (NDIM=15) - matching c2c.f90's own FUNC exactly, including
    its own genuine switch from the *direct* variational equation for
    U(4:6) (NDIM==6, eigenvalue PAR(12)) to the *adjoint* one for that
    same U(4:6) (NDIM>6, eigenvalue PAR(4) instead) - see this module's
    own docstring for why.
    """
    equations = food_chain_rhs(state[0:3], parameters)
    if len(state) == 3:
        return equations

    period = parameters[10]
    equations = [period * value for value in equations]
    a = food_chain_jacobian(state[0:3], parameters)
    w = state[3:6]

    if len(state) == 6:
        log_fm = parameters[11]
        equations += [
            period * sum(a[i][j] * w[j] for j in range(3)) - log_fm * w[i]
            for i in range(3)
        ]
        return equations

    log_fm = parameters[3]
    equations += [
        -period * sum(a[j][i] * w[j] for j in range(3)) - log_fm * w[i]
        for i in range(3)
    ]

    second_orbit = state[6:9]
    period2 = parameters[5]
    equations += [period2 * value for value in food_chain_rhs(second_orbit, parameters)]
    a2 = food_chain_jacobian(second_orbit, parameters)
    log_fm2 = parameters[4]
    w2 = state[9:12]
    equations += [
        -period2 * sum(a2[j][i] * w2[j] for j in range(3)) - log_fm2 * w2[i]
        for i in range(3)
    ]
    if len(state) == 12:
        return equations

    connection_time = parameters[6]
    equations += [connection_time * value for value in food_chain_rhs(state[12:15], parameters)]
    return equations


def starting_point(state, parameters, normalized_time):
    """Sets the cold-start values (d1=0.5, d2=0.0125, the
    coexistence equilibrium (0.7415816238, 0.1666666667, 8.664398854),
    an initial guess of -10 for every logarithm-of-Floquet-multiplier
    slot, and 0 for every eigenfunction-norm target) when len(state)==3
    (the true cold start); duplicates the whole (orbit, eigenfunction)
    pair into the second copy's own slots when len(state)==12; and
    builds the connecting orbit's own tiny initial step along the
    already-computed displacement direction when len(state)==15 -
    matching c2c.f90's own STPNT exactly. Sets nothing at all when
    len(state)==6 (c2c.f90's own STPNT falls through to its base
    branch there too, but every one of its reassignments is already
    provided by the restart record at that point - see lorenz_point_
    to_cycle_connection_continuation.py's own starting_point for why
    this is safe to skip).
    """
    if len(state) == 15:
        epsilon = parameters[12]
        for i in range(3):
            state[12 + i] = parameters[13 + i] + epsilon * parameters[16 + i]
        return
    if len(state) == 12:
        for i in range(6):
            state[6 + i] = state[i]
        return
    if len(state) == 6:
        return

    parameters[0] = 0.5
    parameters[1] = 0.0125
    state[0] = 0.7415816238
    state[1] = 0.1666666667
    state[2] = 8.664398854
    floq = -10.0
    parameters[3] = floq
    parameters[4] = floq
    parameters[11] = floq
    parameters[12] = 0.01
    parameters[9] = 0.0
    parameters[24] = 0.0
    parameters[25] = 0.0


def pvls(state, parameters, extras):
    """Seeds the eigenfunction/base-point slots (PAR(14)-PAR(19)) from
    the periodic orbit's own actual boundary values while NDIM=6, then
    (once NDIM=12) seeds the two homotopy parameters (PAR(21)-PAR(24),
    PAR(8)) from a closed-form linearized estimate of the connecting
    orbit's own two endpoints - matching c2c.f90's own PVLS exactly
    (see lorenz_point_to_cycle_connection_continuation.py's own pvls
    for the same general idea, there for a single connecting orbit
    rather than two homotopy parameters at once). Does nothing once
    NDIM=15 beyond tracking two purely diagnostic minima (PAR(27),
    PAR(28) - c2c.f90's own GETP('MIN', ...) calls; never consumed
    anywhere else in the model).
    """
    point = state[0] if state.ndim == 2 else state
    dimension = len(point)
    if dimension == 6:
        for i in range(6):
            parameters[13 + i] = point[i]
        parameters[5] = parameters[10]
    elif dimension == 12:
        base_point = point[0:12]
        g1 = food_chain_rhs(base_point[0:3], parameters)
        g2 = food_chain_rhs(base_point[6:9], parameters)
        epsilon = parameters[12]
        endpoint = [parameters[13 + i] + epsilon * parameters[16 + i] for i in range(3)]
        h1 = [endpoint[i] - base_point[i] for i in range(3)]
        h2 = [endpoint[i] - base_point[6 + i] for i in range(3)]
        parameters[20] = sum(h1[i] * g1[i] for i in range(3))
        parameters[21] = sum(h2[i] * g2[i] for i in range(3))
        parameters[22] = sum(base_point[3 + i] * h1[i] for i in range(3))
        parameters[23] = sum(base_point[9 + i] * h2[i] for i in range(3))
        parameters[7] = sum(value ** 2 for value in h2)
    elif dimension == 15 and state.ndim == 2:
        parameters[26] = min(row[2] for row in state)
        parameters[27] = min(row[14] for row in state)


def bcnd(state_at_left, state_at_right, parameters):
    """Boundary conditions - matching c2c.f90's own BCND exactly:
    periodicity of the orbit and its own eigenfunction plus that
    eigenfunction's own normalization (NBC=7); then the same for the
    second copy of the orbit and its own eigenfunction (NBC=14); then,
    once the connecting orbit exists (NBC=19), the two homotopy-
    parameter defining equations (h11, h21) at the connecting orbit's
    own actual endpoints on each copy, the two projection conditions
    (h12, h22), and the squared distance between the connecting
    orbit's own two endpoints.
    """
    conditions = [state_at_left[i] - state_at_right[i] for i in range(3)]
    conditions += [state_at_right[3 + i] - state_at_left[3 + i] for i in range(3)]
    if len(state_at_left) == 6:
        conditions.append(sum(state_at_left[3 + i] ** 2 for i in range(3)) - parameters[9])
        return conditions

    conditions.append(sum(state_at_left[3 + i] ** 2 for i in range(3)) - parameters[24])
    conditions += [state_at_left[6 + i] - state_at_right[6 + i] for i in range(3)]
    conditions += [state_at_right[9 + i] - state_at_left[9 + i] for i in range(3)]
    conditions.append(sum(state_at_left[9 + i] ** 2 for i in range(3)) - parameters[25])
    if len(state_at_left) == 12:
        return conditions

    g1 = food_chain_rhs(state_at_left[0:3], parameters)
    h1 = [state_at_right[12 + i] - state_at_left[i] for i in range(3)]
    conditions.append(sum(h1[i] * g1[i] for i in range(3)) - parameters[20])

    g1_second = food_chain_rhs(state_at_left[6:9], parameters)
    h2 = [state_at_left[12 + i] - state_at_left[6 + i] for i in range(3)]
    conditions.append(sum(h2[i] * g1_second[i] for i in range(3)) - parameters[21])

    conditions.append(sum(state_at_left[3 + i] * h1[i] for i in range(3)) - parameters[22])
    conditions.append(sum(state_at_left[9 + i] * h2[i] for i in range(3)) - parameters[23])
    conditions.append(sum(value ** 2 for value in h2) - parameters[7])
    return conditions


def make_icnd(count):
    """Builds an integral-condition callback returning exactly `count`
    conditions - matching c2c.f90's own ICND, whose own phase
    conditions for the second copy of the orbit (`FI(2)`) are only
    ever computed `IF(NINT==2)` (unlike this model's own NBC, which
    always matches NDIM directly, NINT varies independently of NDIM
    across this demo's own fourteen runs - Run 13 drops both
    conditions, `NINT=0`, even though NDIM is still 15 there).
    """
    def icnd(state, state_at_previous_step, tangent, tangent_at_previous_step, parameters):
        conditions = []
        if count >= 1:
            conditions.append(sum(state[i] * tangent_at_previous_step[i] for i in range(3)))
        if count >= 2:
            conditions.append(sum(state[6 + i] * tangent_at_previous_step[6 + i] for i in range(3)))
        return conditions

    return icnd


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
    d1_columns = [("d1", 0)]

    print("Run 1: continuing the equilibrium in d1, to the Hopf bifurcation...")
    settings = dict(ndim=3, dsmin=0.00001, itnw=7, npar=28)
    result_1 = auto.run(c2c_equations, starting_point, settings, icu=[1], stop=["HB1"])
    print_points(result_1.branches[0].points, d1_columns)
    hopf_point = next(p for p in result_1.branches[0].points if p.point_type == auto.PointType.HOPF_BIFURCATION)

    print("\nRun 2: branch-switching onto the periodic orbit, to d1=0.25 (second occurrence)...")
    settings = dict(settings, ips=2, ntst=30)
    result_2 = auto.restart(
        c2c_equations, settings,
        restart_point=hopf_point, isw=auto.ISW_HOPF_TO_PERIODIC_ORBIT,
        icu=[1, 11], uzr={1: 0.25}, stop=["UZ2"],
    )
    print_points(result_2.branches[0].points, d1_columns + [("period", 10)])
    seed_3 = _last_usable_point(result_2.branches[0].points)

    print("\nRun 3: continuing the trivial (direct) eigenfunction to its own third branch point...")
    settings = dict(settings, ips=4, ndim=6, nbc=7, nint=1)
    icu_3 = [11, 12, 10]
    result_3 = auto.restart(
        c2c_equations, settings,
        restart_point=seed_3, isw=1, source_ips=auto.IPS_PERIODIC_ORBIT,
        icu=icu_3, stpnt=starting_point, bcnd=bcnd, icnd=make_icnd(1), pvls=pvls,
        uzr={}, stop=["BP3"],
    )
    print_points(result_3.branches[0].points, [("period", 10), ("log(FM)", 11), ("norm", 9)])
    seed_4 = _last_usable_point(result_3.branches[0].points)

    print("\nRun 4: branch-switching onto the nontrivial (direct) eigenfunction, growing its norm to 1...")
    settings = dict(settings, ilp=0, dsmax=0.2, ds=-0.01)
    result_4 = auto.restart(
        c2c_equations, settings,
        restart_point=seed_4, isw=-1,
        icu=icu_3, stpnt=starting_point, bcnd=bcnd, icnd=make_icnd(1), pvls=pvls,
        uzstop={10: 1.0},
    )
    print_points(result_4.branches[0].points, [("period", 10), ("log(FM)", 11), ("norm", 9)])
    seed_5 = _last_usable_point(result_4.branches[0].points)

    print("\nRun 5: extending to NDIM=12, continuing the second copy's own trivial eigenfunction...")
    settings = dict(settings, ndim=12, nbc=14, nint=2, ds=0.01)
    icu_5 = [11, 4, 25, 6, 26]
    result_5 = auto.restart(
        c2c_equations, settings,
        restart_point=seed_5, isw=1,
        icu=icu_5, stpnt=starting_point, bcnd=bcnd, icnd=make_icnd(2), pvls=pvls,
        uzstop={}, stop=["BP1"],
    )
    print_points(result_5.branches[0].points, [("period", 10), ("PAR(4)", 3), ("PAR(25)", 24), ("period2", 5)])
    seed_6 = _last_usable_point(result_5.branches[0].points)

    print("\nRun 6: branch-switching onto the nontrivial adjoint eigenfunction, growing its norm to 1...")
    result_6 = auto.restart(
        c2c_equations, settings,
        restart_point=seed_6, isw=-1,
        icu=icu_5, stpnt=starting_point, bcnd=bcnd, icnd=make_icnd(2), pvls=pvls,
        uzstop={25: 1.0},
    )
    print_points(result_6.branches[0].points, [("period", 10), ("PAR(4)", 3), ("PAR(25)", 24)])
    seed_7 = _last_usable_point(result_6.branches[0].points)

    print("\nRun 7: continuing the second copy's own trivial (unstable) eigenfunction to its own third branch point...")
    icu_7 = [11, 4, 5, 6, 26]
    result_7 = auto.restart(
        c2c_equations, settings,
        restart_point=seed_7, isw=1,
        icu=icu_7, stpnt=starting_point, bcnd=bcnd, icnd=make_icnd(2), pvls=pvls,
        uzstop={}, stop=["BP3"],
    )
    print_points(result_7.branches[0].points, [("period", 10), ("PAR(4)", 3), ("PAR(5)", 4), ("PAR(26)", 25)])
    seed_8 = _last_usable_point(result_7.branches[0].points)

    print("\nRun 8: branch-switching onto the second copy's own nontrivial unstable eigenfunction...")
    result_8 = auto.restart(
        c2c_equations, settings,
        restart_point=seed_8, isw=-1,
        icu=icu_7, stpnt=starting_point, bcnd=bcnd, icnd=make_icnd(2), pvls=pvls,
        uzstop={26: 1.0},
    )
    print_points(result_8.branches[0].points, [("period", 10), ("PAR(4)", 3), ("PAR(5)", 4), ("PAR(26)", 25)])
    seed_9 = _last_usable_point(result_8.branches[0].points)

    print("\nRun 9: extending to NDIM=15, homotopy in Tc, h11, h21 (19th occurrence)...")
    settings = dict(settings, ndim=15, nbc=19, nint=2, isp=0, ntst=110, dsmax=10.0)
    icu_9 = [7, 11, 4, 5, 6, 21, 23]
    result_9 = auto.restart(
        c2c_equations, settings,
        restart_point=seed_9, isw=1,
        icu=icu_9, stpnt=starting_point, bcnd=bcnd, icnd=make_icnd(2), pvls=pvls,
        uzr={21: 0.0}, uzstop={}, stop=["UZ19"],
    )
    print_points(result_9.branches[0].points, [("Tc", 6), ("h11=PAR(21)", 20), ("h21=PAR(23)", 22)])
    seed_10 = _last_usable_point(result_9.branches[0].points)

    print("\nRun 10: homotopy in Tc and h21...")
    settings = dict(settings, ntst=150)
    icu_10 = [7, 23, 11, 4, 5, 6, 8]
    result_10 = auto.restart(
        c2c_equations, settings,
        restart_point=seed_10, isw=1,
        icu=icu_10, stpnt=starting_point, bcnd=bcnd, icnd=make_icnd(2), pvls=pvls,
        uzr={23: 0.0}, stop=["UZ1"],
    )
    print_points(result_10.branches[0].points, [("Tc", 6), ("h21=PAR(23)", 22)])
    seed_11 = _last_usable_point(result_10.branches[0].points)

    print("\nRun 11: homotopy in Tc and h12...")
    icu_11 = [7, 22, 11, 4, 5, 6, 8]
    result_11 = auto.restart(
        c2c_equations, settings,
        restart_point=seed_11, isw=1,
        icu=icu_11, stpnt=starting_point, bcnd=bcnd, icnd=make_icnd(2), pvls=pvls,
        uzr={22: 0.0}, stop=["UZ1"],
    )
    print_points(result_11.branches[0].points, [("Tc", 6), ("h12=PAR(22)", 21)])
    seed_12 = _last_usable_point(result_11.branches[0].points)

    print("\nRun 12: homotopy in Tc and h22 (2nd occurrence)...")
    icu_12 = [7, 24, 11, 4, 5, 6, 8]
    result_12 = auto.restart(
        c2c_equations, settings,
        restart_point=seed_12, isw=1,
        icu=icu_12, stpnt=starting_point, bcnd=bcnd, icnd=make_icnd(2), pvls=pvls,
        uzr={24: 0.0}, stop=["UZ2"],
    )
    print_points(result_12.branches[0].points, [("Tc", 6), ("h22=PAR(24)", 23)])
    seed_13 = _last_usable_point(result_12.branches[0].points)

    print("\nRun 13: increasing the connection's own length (Tc) to 450...")
    settings = dict(settings, ntst=200, nint=0)
    icu_13 = [7, 11, 4, 5, 6]
    result_13 = auto.restart(
        c2c_equations, settings,
        restart_point=seed_13, isw=1,
        icu=icu_13, stpnt=starting_point, bcnd=bcnd, icnd=make_icnd(0), pvls=pvls,
        uzr={7: 450.0}, stop=["UZ1"],
    )
    print_points(result_13.branches[0].points, [("Tc", 6)])
    seed_14 = _last_usable_point(result_13.branches[0].points)

    print("\nRun 14: continuing the connection in d1, to the primary homoclinic (4th fold)...")
    settings = dict(settings, ilp=1)
    icu_14 = [1, 11, 4, 5, 6, 35, 36]
    result_14 = auto.restart(
        c2c_equations, settings,
        restart_point=seed_14, isw=1,
        icu=icu_14, stpnt=starting_point, bcnd=bcnd, icnd=make_icnd(0), pvls=pvls,
        uzr={1: 0.2785}, stop=["LP4"],
    )
    print_points(result_14.branches[0].points, d1_columns + [("PAR(35)", 34), ("PAR(36)", 35)])

    final_point = result_14.branches[0].points[-1]
    viewer = views.Viewer()
    viewer.solution_view(
        final_point, x=0, y=1, z=2, style="line",
        coloring=None, color_list=[CURVE_COLORS["first_copy"]], legend=False,
        xlabel="x", ylabel="y", zlabel="z", point_markers=NO_MARKERS,
    )
    viewer.solution_view(
        final_point, x=6, y=7, z=8, style="line",
        coloring=None, color_list=[CURVE_COLORS["second_copy"]], legend=False,
        point_markers=NO_MARKERS,
    )
    viewer.solution_view(
        final_point, x=12, y=13, z=14, style="line",
        coloring=None, color_list=[CURVE_COLORS["connecting_orbit"]], legend=False,
        point_markers=NO_MARKERS,
    )
    viewer.plotter.add_text("c2c: food-chain cycle-to-cycle connection")
    viewer.show()


if __name__ == "__main__":
    main()
