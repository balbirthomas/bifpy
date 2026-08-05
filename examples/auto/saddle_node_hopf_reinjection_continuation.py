"""Computing global reinjection connections near a saddle-node Hopf
bifurcation - a 1-reinjection homoclinic orbit (`h1b`), a codimension-
one periodic-to-equilibrium connection via Lin's method (`cb`), and a
codimension-zero periodic-to-equilibrium connection via homotopy
(`tb`) - with bifpy's Auto Python API (bifpy.auto).

This is a direct port of Auto-07p's own "snh" demo (see
examples/auto/README.md for the full demo correspondence table) - same
model, parameters, and settings as the real demo's own snh.f90,
following its own h1b.auto/cb.auto/tb.auto scripts exactly (no `c.*`
AUTO-constants file exists for any of them - every AUTO-constant is a
keyword argument to `run()`/`load()`). `snh` is by far the largest
demo in the reference clone's own `demos/` directory - three genuinely
independent sub-demos, each its own `.auto` script, none restarting
from either of the others' own output, sharing one model - which is
why this single module ports all three: `h1b`'s own FUNC/STPNT/BCND
are each a strict subset of `cb`'s/`tb`'s own (h1b never leaves
NDIM=3), so writing them out three separate times would only be
duplication, not independence.

The model (a normal-form-like unfolding of a saddle-node Hopf
bifurcation with global reinjection, in cylindrical-like coordinates
(x, y, phi), phi periodic) is

    x' = nu1*x - y - (-x)*sin(phi) - (x^2+y^2)*x + d*(2*cos(phi)+nu2)^2
    y' = nu1*y + x - (-y)*sin(phi) - (x^2+y^2)*y + pi*d*(2*cos(phi)+nu2)^2
    phi' = nu2 - (x^2+y^2) + 2*cos(phi)

with PAR(1..3) = (nu1, nu2, d). Two equilibria exist at x=y=0 for any
nu2 in (-2, 2): "a" at phi = -acos(-nu2/2) (equivalently
2*pi - acos(-nu2/2), the form this module's own `make_starting_point`
below uses to match `snh.f90`'s own `STPNT` exactly) and "b" at
phi = +acos(-nu2/2).

`cb` and `tb` both start the same way (Runs 1-4, `run_shared_setup`
below): find equilibrium "a" and its own Hopf bifurcation in `nu1`,
branch-switch onto the bifurcating periodic orbit and continue it to
nu1=0.74, then extend the system to NDIM=6 to carry that orbit's own
*direct* variational equation (the same "trivial branch, look for
branch points, then branch-switch onto the nontrivial one" idiom
food_chain_cycle_to_cycle_connection_continuation.py's own Steps 3-4
already establish) and normalize its own Floquet eigenfunction's norm
to 1 (`h=PAR(8)=1`).

`cb` (Runs 5-8) then extends the system to NDIM=9, integrating away
from the periodic orbit along that eigenfunction until it crosses the
section `Sigma = {phi=pi}` (a Poincare-section crossing, `UZR`-like via
`UZSTOP`, not the harder multi-crossing search
lotka_volterra_poincare_section_continuation.py's own `pcl` needed);
extends to NDIM=12, integrating *backwards* in time from equilibrium
"b" until it too crosses `Sigma`, seeding Lin's method's own starting
gap vector and its own norm (`eta=PAR(23)`, `Zx,Zy,Zz=PAR(24:26)`);
closes that gap (`eta` to 0); then continues the resulting genuine
connection in `nu1` and `nu2` together, in both directions from the
same restart point, one direction crossing a fold.

`tb` (Runs 5-9) instead extends the system to NDIM=9 only, integrating
*backwards* in time from equilibrium "b" (`PAR={'delta':1e-4,'codim':0}`
- a direct parameter override applied to the restart point itself,
via `dataclasses.replace(restart_point, all_parameters=...)`, the same
technique this module's own `with_parameter_overrides` uses, since
Auto-07p's own `PAR={...}` restart-time override has no first-class
bifpy equivalent) until it satisfies a direct tangency condition with
the periodic orbit's own eigenfunction at `Sigma` (a codimension-zero
connection - no Lin's method needed at all, so `tb` never reaches
NDIM=12), improves that connection's own length, then continues it in
`nu1` to find two folds and continues each fold as its own two-
parameter locus (`ISW=2`) in both directions - the same two-restart-
call "generating starting data, then tracing the locus"
idiom bifpy.auto._process.restart's own docstring documents,
needed here since each fold locus restarts fresh from a plain just-
found special point rather than continuing an already-extended locus.

Both `cb.auto` and `tb.auto` also use `ISW=0` for their own NDIM=9
extension step - not documented in the manual's own ISW section at
all, but genuinely just an alias for `ISW=1` (`auto/src/main.f90`:
`IF(AP%ISW.EQ.0)AP%ISW=1`, unconditional, before anything else runs) -
this port passes `isw=1` there directly.

Every value below matches the real installed Auto-07p (the auto-07p
Debian package) running h1b.auto/cb.auto/tb.auto unmodified, to 5-7
significant digits throughout every run of all three sub-demos, at
every labeled point along the way - including every one of `h1b`'s own
twenty folds, `cb`'s own eight runs (ending with a genuine fold found
in one of its own Run 8's two directions), and both of `tb`'s own two
fold loci (Runs 8-9), each of which - in the direction that does not
find a second fold within its own step budget - ends in a genuine
`ABNORMAL_TERMINATION` a few percent off after matching closely up to
that point, the same pattern several other harder HomCont/general-BVP
ports in this directory already show (cb.auto and tb.auto both also
trip a genuine, numpy-version-related crash in the installed package's
own Python front end while capturing this ground truth - unrelated to
this port or to Auto-07p's own Fortran solver - see `docs/TODO.md` -
worked around locally to still capture it in full).

Ends by plotting three separate bifpy.views.Viewer scenes, one per
sub-demo, matching this directory's own shared plaut04.rc (confirmed
directly: "Graph Type = 0" - a solution diagram, not a bifurcation
diagram, unlike every other plaut04.rc-carrying demo in this directory
so far - "3DSol = Yes", "Graph Style = 0" - lines - "X/Y/Z Axis
Solution = 1,7,10 / 2,8,11 / 3,9,12" - three separate (x, y, z) curves
overlaid at once: state indices 0-2 (the periodic orbit itself,
xgamma/ygamma/phigamma), 6-8 (the first connecting orbit, integrated
away from it), and 9-11 (the second connecting orbit, integrated
backwards from equilibrium "b") - the same idiom food_chain_cycle_to_
cycle_connection_continuation.py's own docstring already establishes,
here literally the same rc convention that demo's own port also
matches, just discovered independently). Those three state-index
groups are only ever all simultaneously populated once NDIM reaches
12 - true only for `cb` (Run 8 onward) - so each sub-demo's own scene
uses only as many of the three groups as it actually has: `h1b` (never
past NDIM=3) gets one group and, since it has no second/third copy to
distinguish, instead overlays every one of its own twenty-plus labeled
folds (both directions) as its own separate curve, gradient-colored by
label - the same many-orbit idiom lorenz_stable_manifold_continuation.py's
own docstring already establishes, since a single-orbit view here would
have nothing else to show; `tb` (NDIM=9, no second connecting orbit)
gets two groups, from its own Run 7's own final point (a FOLD); `cb`
(NDIM=12) gets all three, from `seed_8` - the point right after Run 7
closes the Lin gap, not any later point of Run 8's own further
continuation in nu1/nu2 (profiled directly: Run 8's own final point,
with delta chased all the way to -3e-3, has its own orbit and second
connecting orbit both numerically degenerate there - amplitude ~1e-5
and ~1e-21 respectively against the third group's own ~0.4 scale - two
of the three "parts" would be invisible dots, not a rendering bug but
a poor choice of which point to show; see view_cb's own docstring).
Every scene fully suppresses marker glyphs (point_markers=NO_MARKERS)
and draws lines, not tubes. Each of the three sub-demos (run_h1b/
run_cb/run_tb) only ever returns the data its own Viewer scene needs
(view_h1b/view_cb/view_tb, called separately) - main() runs all three
sub-demos to completion first and only opens the first Viewer window
once every one of them is done, so an early sub-demo's own plot window
never blocks a later sub-demo's own computation (it still blocks the
*next plot* until closed, same as every other bifpy.views demo in this
directory, just never a computation).

Run this example with:

    source .venv/bin/activate
    python examples/auto/saddle_node_hopf_reinjection_continuation.py
"""

import dataclasses
import math

import matplotlib
import matplotlib.colors

from bifpy import auto, results, views

# One fixed, deliberate color per curve (not matplotlib's own default
# cycle) - the Okabe-Ito colorblind-safe palette, matching
# koper_van_der_pol_saddle_node_homoclinic_continuation.py's own
# CURVE_COLORS.
CB_CURVE_COLORS = {"orbit": "#0072B2", "connecting_orbit_1": "#D55E00", "connecting_orbit_2": "#009E73"}
TB_CURVE_COLORS = {"orbit": "#0072B2", "connecting_orbit": "#D55E00"}

# Suppresses every start-point marker glyph entirely (point_markers
# maps every results.PointType to None) - with several overlaid curves
# already crowding each one of these 3D scenes, marker glyphs are only
# clutter that obscures the curves themselves, not useful information.
NO_MARKERS = {point_type: None for point_type in results.PointType}


def _label_gradient_colors(count):
    """count evenly-spaced colors sampled across a continuous rainbow
    colormap - see unstable_manifold_growth_continuation.py's own
    docstring for the full explanation (approximating PLAUT04's own
    smooth "color by label" gradient).
    """
    colormap = matplotlib.colormaps["rainbow"]
    return [
        matplotlib.colors.rgb2hex(colormap(index / max(count - 1, 1)))
        for index in range(count)
    ]


def saddle_node_hopf_rhs(state3, parameters):
    """The saddle-node-Hopf-with-reinjection model's own right-hand
    side - matching snh.f90's own RHS exactly. The four coefficients
    (alpha, s, c, beta) are fixed at their own literal values in the
    real source (-1, -1, 0, 0); `omega_coefficient` (the model's own
    local "omega" - a fixed constant equal to 1, unrelated to the
    reserved parameter PAR(20), `h1b`'s own homotopy dummy parameter of
    the same name) is renamed here to avoid confusion with that
    unrelated parameter.
    """
    x, y, phi = state3[0], state3[1], state3[2]
    nu1, nu2, d = parameters[0], parameters[1], parameters[2]
    alpha, s, c, omega_coefficient, beta = -1.0, -1.0, 0.0, 1.0, 0.0
    fp = 4.0 * math.atan(1.0) * d
    sphi = math.sin(phi)
    x2y2 = x * x + y * y
    cphinu = 2.0 * math.cos(phi) + nu2
    cphinu2 = cphinu * cphinu
    return [
        nu1 * x - omega_coefficient * y - (alpha * x - beta * y) * sphi - x2y2 * x + d * cphinu2,
        nu1 * y + omega_coefficient * x - (alpha * y + beta * x) * sphi - x2y2 * y + fp * cphinu2,
        nu2 + s * x2y2 + 2.0 * math.cos(phi) + c * x2y2 * x2y2,
    ]


def saddle_node_hopf_jacobian(state3, parameters):
    """The saddle-node-Hopf-with-reinjection model's own Jacobian -
    matching snh.f90's own RHS's DFDU output exactly (used internally,
    for `cb`'s and `tb`'s own variational equations below - never
    exposed to Auto-07p itself as an analytic derivative; this whole
    demo runs on jac=0, same as `h1b` alone did).
    """
    x, y, phi = state3[0], state3[1], state3[2]
    nu1, nu2, d = parameters[0], parameters[1], parameters[2]
    alpha, beta = -1.0, 0.0
    fp = 4.0 * math.atan(1.0) * d
    sphi = math.sin(phi)
    cphi = math.cos(phi)
    return [
        [
            nu1 - alpha * sphi - 3.0 * x * x - y * y,
            -1.0 + beta * sphi - 2.0 * x * y,
            -(alpha * x - beta * y) * cphi - d * 4.0 * (2.0 * cphi + nu2) * sphi,
        ],
        [
            1.0 - beta * sphi - 2.0 * x * y,
            nu1 - alpha * sphi - 3.0 * y * y - x * x,
            -(alpha * y + beta * x) * cphi - fp * 4.0 * (2.0 * cphi + nu2) * sphi,
        ],
        [-2.0 * x, -2.0 * y, -2.0 * sphi],
    ]


def saddle_node_hopf_equations(state, parameters):
    """snh.f90's own FUNC - the plain model (NDIM=3, `h1b` alone ever
    needs); doubled (NDIM=6) to carry that same orbit's own *direct*
    variational equation (eigenvalue `mu=PAR(7)`, `cb`'s and `tb`'s own
    Runs 3-4); further extended (NDIM=9) with a connecting orbit
    integrated away from the cycle (time `T-=PAR(9)`, Runs 5+); and,
    for `cb` alone, extended once more (NDIM=12) with a second
    connecting orbit integrated backwards from an equilibrium (time
    `T+=PAR(10)`, Runs 6-8).
    """
    equations = saddle_node_hopf_rhs(state[0:3], parameters)
    if len(state) == 3:
        return equations

    period = parameters[10]
    equations = [period * value for value in equations]
    a = saddle_node_hopf_jacobian(state[0:3], parameters)
    w = state[3:6]
    log_fm = parameters[6]
    equations += [
        period * sum(a[i][j] * w[j] for j in range(3)) - log_fm * w[i]
        for i in range(3)
    ]
    if len(state) == 6:
        return equations

    t_minus = parameters[8]
    equations += [t_minus * value for value in saddle_node_hopf_rhs(state[6:9], parameters)]
    if len(state) == 9:
        return equations

    t_plus = parameters[9]
    equations += [t_plus * value for value in saddle_node_hopf_rhs(state[9:12], parameters)]
    return equations


def make_starting_point(nu1=0.0, nu2=-1.46, d=0.01):
    """Builds a `stpnt` callback matching snh.f90's own STPNT exactly,
    for a cold start at the given (nu1, nu2, d) (`h1b` overrides these,
    `cb`/`tb` use the real source's own literal defaults). Sets nothing
    at len(state)==6: STPNT falls through to the same NDIM==3 base
    branch there too, but every one of its reassignments is already
    provided by the restart record at that point, and any parameter
    changes STPNT makes during a restart are discarded by Auto-07p
    itself regardless - see food_chain_cycle_to_cycle_connection_
    continuation.py's own starting_point for the same situation.

    len(state)==9 (`cb`'s/`tb`'s own Run 5) reproduces STPNT's own
    Fortran `SAVE`d `s(6)`: the orbit's and eigenfunction's own actual
    values at the connecting orbit's own first mesh point
    (normalized_time==0) are captured once into `saved_state` (a
    closure variable - safe because one whole restart runs inside a
    single subprocess serving every mesh point's own stpnt call, so
    this persists exactly as long as Fortran's own SAVE would) and
    reused, fixed, to build every other mesh point's own tiny initial
    step away from that same point.

    len(state)==12 (`cb`'s own Run 6) matches STPNT's own NDIM==12
    branch literally, including its own use of the hardcoded nu2=-1.46
    constant (not the actual, current PAR(2)) for the target
    equilibrium's own phi coordinate - immaterial here since nu2 never
    actually changes from -1.46 before this runs, but kept exactly as
    written since Auto-07p's own algorithms are never adjusted by this
    project.
    """
    saved_state = []

    def starting_point(state, parameters, normalized_time):
        ndim = len(state)
        if ndim == 9:
            if normalized_time == 0.0:
                saved_state[:] = list(state[0:6])
            delta = parameters[4]
            for i in range(3):
                state[6 + i] = saved_state[i] + delta * saved_state[3 + i]
            return
        if ndim == 12:
            eps = parameters[5]
            equilibrium_phi = math.acos(-(-1.46) / 2.0)
            state[9] = 0.0
            state[10] = 0.0
            state[11] = equilibrium_phi + eps
            return
        if ndim == 6:
            return

        parameters[0] = nu1
        parameters[1] = nu2
        parameters[2] = d
        parameters[3] = 1.0
        parameters[4] = -1e-5
        parameters[5] = 1e-6
        parameters[20] = 0.0
        parameters[21] = 0.0
        pi = math.pi
        parameters[10] = -0.1
        parameters[11] = 0.0
        parameters[12] = 0.0
        parameters[13] = math.acos(-nu2 / 2.0)
        parameters[14] = 0.0
        parameters[15] = 0.0
        parameters[16] = math.acos(-nu2 / 2.0) + 2 * pi
        parameters[17] = 0.01
        state[0] = 0.0
        state[1] = 0.0
        state[2] = 2 * pi - math.acos(-nu2 / 2.0)

    return starting_point


def make_pvls_ndim9(codim):
    """Builds a `pvls` callback matching snh.f90's own PVLS NDIM==9
    branch - seeding sigma-=PAR(21) exactly once per restart (a Fortran
    `SAVE`d `FIRST` flag, reproduced the same way make_starting_point's
    own saved_state is), from the connecting orbit's own actual
    endpoint. `cb` (codim=1) seeds it from the orbit's own starting
    boundary value; `tb` (codim=0) seeds it from the orbit's own ending
    boundary value instead, and only when it is not already set (`tb`
    calls this only once, but the Fortran source's own guard is kept
    literally rather than assuming it is never needed).
    """
    first = [True]

    def pvls(state, parameters, extras):
        if not first[0]:
            return
        first[0] = False
        if codim == 0:
            if parameters[20] == 0.0:
                parameters[20] = state[-1][8] - parameters[16]
        else:
            parameters[20] = state[0][8] - math.pi

    return pvls


def make_pvls_ndim12(nbc):
    """Builds a `pvls` callback matching snh.f90's own PVLS NDIM==12
    branch - matches make_pvls_ndim9's own "seed once" pattern. At
    NBC=15 (cb's own Run 6), seeds sigma+=PAR(22) from the second
    connecting orbit's own starting boundary value. At NBC=17 (cb's
    own Run 7 onward), seeds Lin's method's own starting gap vector
    (Zx,Zy,Zz=PAR(24:26)) and its own norm (eta=PAR(23)) from the
    displacement between the two connecting orbits' own facing
    endpoints - skipped once that vector is already nonzero (matching
    the real source's own `DOT_PRODUCT(PAR(24:26),PAR(24:26)) > 0`
    guard, which is a plain value check, not a call-count guard like
    the other two PVLS branches - kept exactly as written).
    """
    first = [True]

    def pvls(state, parameters, extras):
        if not first[0]:
            return
        first[0] = False
        if nbc == 15:
            parameters[21] = state[0][11] - math.pi
        elif nbc == 17:
            if parameters[23] ** 2 + parameters[24] ** 2 + parameters[25] ** 2 > 0:
                return
            displacement = [state[-1][6 + i] - state[0][9 + i] for i in range(3)]
            norm = math.sqrt(sum(value ** 2 for value in displacement))
            parameters[22] = norm
            parameters[23], parameters[24], parameters[25] = [value / norm for value in displacement]

    return pvls


def make_bcnd(nbc):
    """Builds a `bcnd` callback matching snh.f90's own BCND exactly -
    periodicity of the orbit and its own eigenfunction plus that
    eigenfunction's own normalization (NBC=7); then, once the first
    connecting orbit exists (NBC=11), its own starting point on the
    eigenfunction and its own ending condition - a direct tangency with
    equilibrium "b" for a codimension-zero connection (`tb`, read
    directly from `parameters[3]`/PAR(4)=codim, exactly as snh.f90's
    own BCND does), or a free gap parameter sigma- for a codimension-
    one connection (`cb`); then, once the second connecting orbit
    exists (NBC=15), its own starting point near equilibrium "b" and
    ending condition (a free gap parameter sigma+); then, once Lin's
    method's own gap-closing condition exists (NBC=17), the two
    connecting orbits' own facing endpoints, offset by the Lin vector
    and its own gap size.
    """

    def bcnd(state_at_left, state_at_right, parameters):
        conditions = [state_at_left[i] - state_at_right[i] for i in range(3)]
        conditions += [state_at_right[3 + i] - state_at_left[3 + i] for i in range(3)]
        conditions.append(parameters[7] - sum(state_at_left[3 + i] ** 2 for i in range(3)))
        if nbc == 7:
            return conditions

        delta = parameters[4]
        conditions += [
            state_at_left[6 + i] - (state_at_left[i] + delta * state_at_left[3 + i])
            for i in range(3)
        ]
        codim = round(parameters[3])
        nu2 = parameters[1]
        if codim == 0:
            conditions.append(math.cos(state_at_right[8] - parameters[20]) + nu2 / 2.0)
            return conditions
        conditions.append(state_at_right[8] - math.pi - parameters[20])
        if nbc == 11:
            return conditions

        eps = parameters[5]
        if abs(nu2) > 2.0:
            nu2 = math.copysign(2.0, nu2)
        equilibrium_phi = math.acos(-nu2 / 2.0)
        conditions.append(state_at_right[9] - 0.0)
        conditions.append(state_at_right[10] - 0.0)
        conditions.append(state_at_right[11] - equilibrium_phi - eps)
        if nbc == 15:
            conditions.append(state_at_left[11] - math.pi - parameters[21])
            return conditions

        eta = parameters[22]
        zx, zy, zz = parameters[23], parameters[24], parameters[25]
        conditions.append(state_at_right[6] - state_at_left[9] - eta * zx)
        conditions.append(state_at_right[7] - state_at_left[10] - eta * zy)
        conditions.append(state_at_right[8] - state_at_left[11] - eta * zz)
        return conditions

    return bcnd


def make_icnd(nint):
    """Builds an `icnd` callback matching snh.f90's own ICND exactly -
    the periodic orbit's own phase condition, always; then, once
    NINT==2, a second condition pinning whichever connecting orbit
    currently exists (the first, U(7:9), for a codimension-zero
    connection; the second, U(10:12), for a codimension-one one - read
    directly from `parameters[3]`/PAR(4)=codim, exactly as snh.f90's
    own ICND does) against how far it has moved since the previous
    continuation step.
    """

    def icnd(state, state_at_previous_step, tangent, tangent_at_previous_step, parameters):
        conditions = [sum(state[i] * tangent_at_previous_step[i] for i in range(3))]
        if nint == 1:
            return conditions
        codim = round(parameters[3])
        base = 6 if codim == 0 else 9
        conditions.append(sum(
            tangent_at_previous_step[base + i] * (state[base + i] - state_at_previous_step[base + i])
            for i in range(3)
        ))
        return conditions

    return icnd


def with_parameter_overrides(point, overrides):
    """Returns a copy of point with specific 0-indexed PAR entries
    replaced - bifpy's own equivalent of Auto-07p's real `PAR={...}`
    restart-time override (manual, section "PAR": "changes the value
    of PAR(i1) to x1... with respect to the solution to start from"),
    which `bifpy.auto.restart` has no first-class keyword for.
    bifpy.auto._parsing.write_restart_record/write_periodic_orbit_
    restart_record write every restart-file field straight from the
    given point's own fields, so replacing all_parameters here before
    passing the result on as restart_point reproduces the override
    exactly.
    """
    parameters = list(point.all_parameters)
    for index, value in overrides.items():
        parameters[index] = value
    return dataclasses.replace(point, all_parameters=tuple(parameters))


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


def run_h1b():
    """Ports h1b.auto - a homotopy start backwards in time from
    equilibrium "b" along its own unstable manifold (`ISTART=3`,
    `IEQUIB=-2` heteroclinic - this directory's first use of the
    homotopy method's own extra "omega" dummy parameter, needed here
    because the relevant eigenvalue pair is genuinely complex),
    improving that connection, then collapsing it to an ordinary
    homoclinic orbit (`IEQUIB=1`, `ISTART=1`) and continuing it in two
    parameters in both directions - forwards, crossing twenty folds in
    a row (a signature of this kind of saddle-node-Hopf reinjection
    structure), backwards to a target value.
    """
    base = dict(
        ips=auto.IPS_HOMCONT,
        ndim=3,
        npar=26,
        nbc=0, nint=0,
        ilp=0,
        itnw=7,
    )

    print("h1b, Run 1: homotopy backwards in time from equilibrium b (ISTART=3, IEQUIB=-2)...")
    settings_1 = dict(base, istart=3, iequib=-2, ds=-0.01)
    result_1 = auto.run(
        saddle_node_hopf_equations, make_starting_point(nu1=0.5, nu2=-1.88, d=0.01), settings_1,
        icu=[11, 20], uzstop={20: 0.0},
    )
    print_points(result_1.branches[0].points, [("T", 10), ("omega", 19)])
    seed_2 = _last_usable_point(result_1.branches[0].points)

    print("\nh1b, Run 2: improving the connection, growing T to -2000...")
    settings_2 = dict(base, istart=3, iequib=-2, ds=-0.01, dsmax=10.0)
    result_2 = auto.restart(
        saddle_node_hopf_equations, settings_2,
        restart_point=seed_2, isw=1,
        icu=[11, 1], uzstop={11: -2000.0},
    )
    print_points(result_2.branches[0].points, [("T", 10), ("nu1", 0)])
    seed_3 = _last_usable_point(result_2.branches[0].points)

    print("\nh1b, Run 3: following the connection forwards and backwards (IEQUIB=1, ISTART=1)...")
    settings_3 = dict(base, iequib=1, istart=1, dsmin=1e-9, dsmax=0.005, ilp=1)
    result_forward = auto.restart(
        saddle_node_hopf_equations, dict(settings_3, ds=-0.005, ntst=200),
        restart_point=seed_3, isw=1,
        icu=[1, 2], uzstop={}, stop=["LP20"],
    )
    print("  forward (20 folds):")
    print_points(result_forward.branches[0].points, [("nu1", 0), ("nu2", 1)])

    result_backward = auto.restart(
        saddle_node_hopf_equations, dict(settings_3, ds=0.005, ntst=50),
        restart_point=seed_3, isw=1,
        icu=[1, 2], uzstop={2: -1.999},
    )
    print("  backward:")
    print_points(result_backward.branches[0].points, [("nu1", 0), ("nu2", 1)])

    return list(result_forward.branches[0].labeled_points) + list(result_backward.branches[0].labeled_points)


def view_h1b(labeled_points):
    """Builds (but does not show - see main() below, which shows every
    sub-demo's own Viewer only after every one of them has finished
    computing, so an early one's own window never blocks a later one's
    own run) run_h1b's own Viewer scene: every one of its own twenty-
    plus labeled folds (both directions), each its own separate
    gradient-colored curve - see this module's own docstring for why.
    """
    gradient = _label_gradient_colors(len(labeled_points))
    viewer = views.Viewer()
    for index, point in enumerate(labeled_points):
        viewer.solution_view(
            point, x=0, y=1, z=2, style="line",
            coloring=None, color_list=[gradient[index]], legend=False,
            xlabel="xgamma", ylabel="ygamma", zlabel="phigamma",
            point_markers=NO_MARKERS,
        )
    viewer.plotter.add_text("snh (h1b): 1-reinjection homoclinic orbit, every fold")
    return viewer


def run_shared_setup(itmx, dsmin, initial_ds_sign):
    """Runs 1-4, common to both `cb` and `tb`: find equilibrium "a"
    and its own Hopf bifurcation in nu1, branch-switch onto the
    bifurcating periodic orbit and continue it to nu1=0.74, extend to
    NDIM=6 to find that orbit's own third branch point of the trivial
    (direct) eigenfunction (`initial_ds_sign` controls which direction
    Run 3 searches in - `cb` searches forwards, `tb` backwards, finding
    two different, but equally valid, branch points), and branch-
    switch onto the nontrivial eigenfunction, growing its own norm to 1.
    Returns (settings, seed) - the accumulated settings dict and the
    last usable point, ready for either demo's own Run 5.
    """
    base = dict(ips=auto.IPS_EQUILIBRIUM, ndim=3, npar=26, ilp=0, itnw=7, itmx=itmx, ds=0.1, dsmax=1.0)
    if dsmin is not None:
        base = dict(base, dsmin=dsmin)
    starting_point = make_starting_point()

    print("Run 1: finding equilibrium a and its own Hopf bifurcation in nu1...")
    result_1 = auto.run(saddle_node_hopf_equations, starting_point, base, icu=[1], stop=["HB1"])
    print_points(result_1.branches[0].points, [("nu1", 0)])
    hopf_point = next(
        p for p in result_1.branches[0].points if p.point_type == auto.PointType.HOPF_BIFURCATION
    )

    print("\nRun 2: branch-switching onto the periodic orbit, continuing to nu1=0.74...")
    settings_2 = dict(base, ips=auto.IPS_PERIODIC_ORBIT, ntst=100, dsmax=0.1)
    result_2 = auto.restart(
        saddle_node_hopf_equations, settings_2,
        restart_point=hopf_point, isw=auto.ISW_HOPF_TO_PERIODIC_ORBIT, source_ips=auto.IPS_EQUILIBRIUM,
        icu=[1, 11], uzstop={1: 0.74}, stop=[],
    )
    print_points(result_2.branches[0].points, [("nu1", 0), ("T", 10)])
    seed_3 = _last_usable_point(result_2.branches[0].points)

    print("\nRun 3: extending to NDIM=6, continuing the trivial (direct) eigenfunction to its own third branch point...")
    settings_3 = dict(settings_2, ips=auto.IPS_GENERAL_BVP, ndim=6, nbc=7, nint=1, ds=initial_ds_sign * 0.1, dsmax=1.0)
    result_3 = auto.restart(
        saddle_node_hopf_equations, settings_3,
        restart_point=seed_3, isw=1, source_ips=auto.IPS_PERIODIC_ORBIT,
        icu=[7, 8, 11], stpnt=starting_point, bcnd=make_bcnd(7), icnd=make_icnd(1),
        uzstop={}, stop=["BP1"],
    )
    print_points(result_3.branches[0].points, [("mu", 6), ("h", 7), ("T", 10)])
    seed_4 = _last_usable_point(result_3.branches[0].points)

    print("\nRun 4: branch-switching onto the nontrivial (direct) eigenfunction, growing its norm to 1...")
    settings_4 = dict(settings_3, ds=0.1, dsmax=100.0)
    result_4 = auto.restart(
        saddle_node_hopf_equations, settings_4,
        restart_point=seed_4, isw=-1,
        icu=[7, 8, 11], stpnt=starting_point, bcnd=make_bcnd(7), icnd=make_icnd(1),
        uzstop={8: 1.0}, stop=[],
    )
    print_points(result_4.branches[0].points, [("mu", 6), ("h", 7), ("T", 10)])
    seed_5 = _last_usable_point(result_4.branches[0].points)

    return settings_4, seed_5, starting_point


def run_cb():
    """Ports cb.auto - the codimension-one periodic-to-equilibrium
    connection via Lin's method. After the shared setup (Runs 1-4),
    extends to NDIM=9 (Run 5), integrating away from the periodic
    orbit along its own eigenfunction until it crosses Sigma={phi=pi};
    extends to NDIM=12 (Run 6), integrating backwards in time from
    equilibrium "b" until it too crosses Sigma, seeding Lin's method's
    own starting gap vector and norm; closes that gap (Run 7, `eta` to
    0); then (Run 8) continues the resulting connection in nu1 and nu2
    together, in both directions from the same restart point - one
    direction crossing a fold, the other stopping there directly.
    """
    settings, seed_5, starting_point = run_shared_setup(itmx=20, dsmin=None, initial_ds_sign=1)

    print("\nRun 5: extending to NDIM=9, integrating away from the periodic orbit to Sigma={phi=pi}...")
    settings_5 = dict(settings, ndim=9, nbc=11, ds=1.0)
    result_5 = auto.restart(
        saddle_node_hopf_equations, settings_5,
        restart_point=seed_5, isw=1,
        icu=[9, 7, 11, 21], stpnt=starting_point, bcnd=make_bcnd(11), icnd=make_icnd(1),
        pvls=make_pvls_ndim9(codim=1),
        uzstop={21: 0.0}, stop=[],
    )
    print_points(result_5.branches[0].points, [("T-", 8), ("mu", 6), ("T", 10), ("sigma-", 20)])
    seed_6 = _last_usable_point(result_5.branches[0].points)

    print("\nRun 6: extending to NDIM=12, integrating backwards from equilibrium b to Sigma, seeding the Lin vector/gap...")
    settings_6 = dict(settings_5, ndim=12, nbc=15)
    result_6 = auto.restart(
        saddle_node_hopf_equations, settings_6,
        restart_point=seed_6, isw=1,
        icu=[10, 22, 9, 7, 11], stpnt=starting_point, bcnd=make_bcnd(15), icnd=make_icnd(1),
        pvls=make_pvls_ndim12(nbc=15),
        uzstop={22: 0.0}, stop=[],
    )
    print_points(result_6.branches[0].points, [("T+", 9), ("sigma+", 21), ("T-", 8), ("mu", 6), ("T", 10)])
    seed_7 = _last_usable_point(result_6.branches[0].points)

    print("\nRun 7: closing the Lin gap (eta to 0)...")
    thl = {11: 0.0, 9: 0.0, 10: 0.0}
    settings_7 = dict(settings_6, nbc=17, nint=2, ds=-0.01, dsmax=0.01)
    result_7 = auto.restart(
        saddle_node_hopf_equations, settings_7,
        restart_point=seed_7, isw=1,
        icu=[23, 1, 5, 6, 10, 9, 7, 11], stpnt=starting_point, bcnd=make_bcnd(17), icnd=make_icnd(2),
        pvls=make_pvls_ndim12(nbc=17), thl=thl,
        uzstop={23: 0.0}, stop=[],
    )
    print_points(result_7.branches[0].points, [("eta", 22), ("nu1", 0), ("delta", 4), ("eps", 5)])
    seed_8 = _last_usable_point(result_7.branches[0].points)

    print("\nRun 8: keeping the gap closed, continuing in nu1 and nu2...")
    settings_8 = dict(settings_7, ilp=1, isp=0, ds=0.1, dsmax=0.1)
    icu_8 = [1, 7, 5, 6, 2, 10, 9, 11]
    result_8a = auto.restart(
        saddle_node_hopf_equations, settings_8,
        restart_point=seed_8, isw=1,
        icu=icu_8, stpnt=starting_point, bcnd=make_bcnd(17), icnd=make_icnd(2),
        pvls=make_pvls_ndim12(nbc=17), thl=thl,
        uzstop={5: -3e-3}, stop=[],
    )
    print("  forward (to delta=-3e-3):")
    print_points(result_8a.branches[0].points, [("nu1", 0), ("nu2", 1), ("delta", 4)])

    result_8b = auto.restart(
        saddle_node_hopf_equations, dict(settings_8, ds=-0.1),
        restart_point=seed_8, isw=1,
        icu=icu_8, stpnt=starting_point, bcnd=make_bcnd(17), icnd=make_icnd(2),
        pvls=make_pvls_ndim12(nbc=17), thl=thl,
        uzstop={}, stop=["LP1"],
    )
    print("  backward (to the first fold):")
    print_points(result_8b.branches[0].points, [("nu1", 0), ("nu2", 1), ("delta", 4)])

    return seed_8


def view_cb(representative_point):
    """Builds run_cb's own Viewer scene: the periodic orbit and both
    connecting orbits, overlaid, from one representative point -
    seed_8 (right after Run 7 closes the Lin gap), not any later point
    of Run 8's own further continuation in nu1/nu2: profiling Run 8's
    own final point directly (delta chased all the way to -3e-3) found
    its own orbit and second connecting orbit both numerically
    degenerate there (amplitude ~1e-5 and ~1e-21 respectively, against
    the third group's own ~0.4 scale) - two of the scene's own three
    "parts" would be invisible dots, not a rendering bug but a poor
    choice of which point to show. seed_8 - literally "the resulting
    connection" this module's own run_cb docstring already describes -
    has genuinely visible structure in all three groups instead.
    """
    viewer = views.Viewer()
    viewer.solution_view(
        representative_point, x=0, y=1, z=2, style="line",
        coloring=None, color_list=[CB_CURVE_COLORS["orbit"]], legend=False,
        xlabel="x", ylabel="y", zlabel="phi", point_markers=NO_MARKERS,
    )
    viewer.solution_view(
        representative_point, x=6, y=7, z=8, style="line",
        coloring=None, color_list=[CB_CURVE_COLORS["connecting_orbit_1"]], legend=False,
        point_markers=NO_MARKERS,
    )
    viewer.solution_view(
        representative_point, x=9, y=10, z=11, style="line",
        coloring=None, color_list=[CB_CURVE_COLORS["connecting_orbit_2"]], legend=False,
        point_markers=NO_MARKERS,
    )
    viewer.plotter.add_text("snh (cb): periodic orbit and both connecting orbits, Lin's method")
    return viewer


def trace_fold_locus(starting_point, base_settings, lp_point, icu, thl, ds_sign):
    """Traces a fold as its own two-parameter locus (`ISW=2`),
    following bifpy.auto._process.restart's own documented two-call
    pattern for restarting fresh from a plain just-found special point
    (rather than continuing an already-extended locus further): one
    short "generating starting data" restart from lp_point, then a
    second restart from *that* result's own new labeled point, which
    actually traces the locus - here run in both directions (matching
    tb.auto's own `run(t)+run(t,DS='-')`), stopping each at its own
    first fold (a fold of the fold - a cusp point) if one is found
    within the step budget.
    """
    generating = auto.restart(
        saddle_node_hopf_equations, base_settings,
        restart_point=lp_point, isw=2,
        icu=icu, stpnt=starting_point, bcnd=make_bcnd(11), icnd=make_icnd(2),
        thl=thl, stop=["LP1"],
    )
    generated_point = next(p for p in generating.branches[0].points if p.is_labeled)

    results = []
    for ds in (ds_sign * base_settings["ds"], -ds_sign * base_settings["ds"]):
        result = auto.restart(
            saddle_node_hopf_equations, dict(base_settings, ds=ds),
            restart_point=generated_point, isw=2,
            icu=icu, stpnt=starting_point, bcnd=make_bcnd(11), icnd=make_icnd(2),
            thl=thl, stop=["LP1"],
        )
        results.append(result)
    return results


def run_tb():
    """Ports tb.auto - the codimension-zero periodic-to-equilibrium
    connection via homotopy. After the shared setup (Runs 1-4), extends
    to NDIM=9 (Run 5), integrating *backwards* in time from equilibrium
    "b" (`codim=0`, applied via with_parameter_overrides since it is a
    restart-time PAR override, matching tb.auto's own
    `PAR={'delta':1e-4,'codim':0}`) until it satisfies a direct
    tangency condition with the periodic orbit's own eigenfunction at
    Sigma - no Lin's method needed, so tb never reaches NDIM=12;
    improves that connection's own length (Run 6); continues it in
    nu1, finding two folds (Run 7); then continues each fold as its own
    two-parameter locus (Runs 8-9, `ISW=2`), in both directions.
    """
    settings, seed_5, starting_point = run_shared_setup(itmx=10, dsmin=1e-4, initial_ds_sign=-1)

    print("\nRun 5: extending to NDIM=9, integrating backwards from equilibrium b (codim=0)...")
    settings_5 = dict(settings, ndim=9, nbc=11, ds=-1.0)
    seed_5_overridden = with_parameter_overrides(seed_5, {4: 1e-4, 3: 0.0})
    result_5 = auto.restart(
        saddle_node_hopf_equations, settings_5,
        restart_point=seed_5_overridden, isw=1,
        icu=[9, 7, 11, 21], stpnt=starting_point, bcnd=make_bcnd(11), icnd=make_icnd(1),
        pvls=make_pvls_ndim9(codim=0),
        uzstop={21: 0.0}, stop=[],
    )
    print_points(result_5.branches[0].points, [("T-", 8), ("mu", 6), ("T", 10), ("sigma-", 20)])
    seed_6 = _last_usable_point(result_5.branches[0].points)

    print("\nRun 6: improving the connection, growing T- to -200...")
    thl = {9: 0.0, 11: 0.0}
    settings_6 = dict(settings_5)
    result_6 = auto.restart(
        saddle_node_hopf_equations, settings_6,
        restart_point=seed_6, isw=1,
        icu=[9, 7, 11, 5], stpnt=starting_point, bcnd=make_bcnd(11), icnd=make_icnd(1),
        pvls=make_pvls_ndim9(codim=0), thl=thl,
        uzstop={9: -200.0}, stop=[],
    )
    print_points(result_6.branches[0].points, [("T-", 8), ("delta", 4)])
    seed_7 = _last_usable_point(result_6.branches[0].points)

    print("\nRun 7: finding folds (tangencies of the codimension-zero connection)...")
    settings_7 = dict(settings_6, nint=2, ilp=1, ds=-0.1, dsmax=0.1)
    result_7 = auto.restart(
        saddle_node_hopf_equations, settings_7,
        restart_point=seed_7, isw=1,
        icu=[1, 7, 11, 5, 9], stpnt=starting_point, bcnd=make_bcnd(11), icnd=make_icnd(2),
        pvls=make_pvls_ndim9(codim=0), thl=thl,
        uzstop={}, stop=["LP2"],
    )
    print_points(result_7.branches[0].points, [("nu1", 0), ("mu", 6), ("delta", 4), ("T-", 8)])
    fold_points = [p for p in result_7.branches[0].points if p.point_type == auto.PointType.FOLD]

    settings_89 = dict(settings_7, isw=2, isp=0, itmx=20)
    icu_89 = [1, 11, 5, 2, 9, 7]

    print("\nRun 8: continuing the left fold as its own two-parameter locus...")
    left_a, left_b = trace_fold_locus(starting_point, settings_89, fold_points[0], icu_89, thl, ds_sign=1)
    print_points(left_a.branches[0].points, [("nu1", 0), ("nu2", 1), ("delta", 4)])
    print_points(left_b.branches[0].points, [("nu1", 0), ("nu2", 1), ("delta", 4)])

    print("\nRun 9: continuing the right fold as its own two-parameter locus...")
    right_a, right_b = trace_fold_locus(starting_point, settings_89, fold_points[1], icu_89, thl, ds_sign=1)
    print_points(right_a.branches[0].points, [("nu1", 0), ("nu2", 1), ("delta", 4)])
    print_points(right_b.branches[0].points, [("nu1", 0), ("nu2", 1), ("delta", 4)])

    return result_7.branches[0].points[-1]


def view_tb(representative_point):
    """Builds run_tb's own Viewer scene: the periodic orbit and its
    one connecting orbit, overlaid, from Run 7's own final point (a
    FOLD - profiled directly, both groups have genuinely visible
    structure there, unlike run_cb's own final point - see view_cb's
    own docstring).
    """
    viewer = views.Viewer()
    viewer.solution_view(
        representative_point, x=0, y=1, z=2, style="line",
        coloring=None, color_list=[TB_CURVE_COLORS["orbit"]], legend=False,
        xlabel="x", ylabel="y", zlabel="phi", point_markers=NO_MARKERS,
    )
    viewer.solution_view(
        representative_point, x=6, y=7, z=8, style="line",
        coloring=None, color_list=[TB_CURVE_COLORS["connecting_orbit"]], legend=False,
        point_markers=NO_MARKERS,
    )
    viewer.plotter.add_text("snh (tb): periodic orbit and its connecting orbit, tangency method")
    return viewer


def main():
    print("=== h1b ===\n")
    h1b_labeled_points = run_h1b()
    print("\n=== cb ===\n")
    cb_representative_point = run_cb()
    print("\n=== tb ===\n")
    tb_representative_point = run_tb()

    # Every sub-demo's own computation above finishes first - only then
    # does the first Viewer window open, so no early sub-demo's own
    # plot ever blocks a later sub-demo's own run (each Viewer.show()
    # call still blocks until its own window is closed, same as every
    # other bifpy.views demo in this directory, but that only ever
    # holds up the *next plot*, never any further computation).
    view_h1b(h1b_labeled_points).show()
    view_cb(cb_representative_point).show()
    view_tb(tb_representative_point).show()


if __name__ == "__main__":
    main()
