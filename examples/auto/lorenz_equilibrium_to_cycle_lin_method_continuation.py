"""Computing an equilibrium-to-cycle heteroclinic connection in the
Lorenz equations - from the origin's own unstable manifold to a
periodic orbit - via Lin's method, then continuing it in two system
parameters, with bifpy's Auto Python API (bifpy.auto).

This is a direct port of Auto-07p's own "pcl" demo (see
examples/auto/README.md for the full demo correspondence table) - same
model, parameters, and settings as the real demo's own pcl.f90,
following its own pcl.auto script exactly - the demo's own alternate,
self-contained inline script (unlike `p2c`, which has no other form,
`pcl` also has a file-based `pclc.auto`/`c.pcl.1-8` chain computing the
same eight runs; this port follows `pcl.auto` instead, since every
AUTO-constant already appears directly as a keyword argument there,
matching the convention lorenz_point_to_cycle_connection_
continuation.py's own docstring already establishes for `p2c`, which
truly has no `c.*` file at all). `pcl` computes the same kind of connection
lorenz_point_to_cycle_connection_continuation.py's own `p2c` already
does (the same classic Lorenz equations, the same origin-to-cycle
connection), but via Lin's method - splitting the connecting orbit
into two pieces at a Poincare section, rather than one continuous
homotopy - so the two ports share the same `lorenz_rhs`/
`lorenz_jacobian` but otherwise little code, `pcl`'s own NDIM=9/12
extensions being genuinely different from `p2c`'s own NDIM=9 alone.

The model is the classic Lorenz equations:

    x' = sigma*(y - x)
    y' = rho*x - y - x*z
    z' = x*y - beta*z

with PAR(1..3) = (rho, beta, sigma). Like `p2c`, `pcl.f90`'s own `FUNC`
never fills in `DFDU`/`DFDP` at all - this port runs entirely on
`jac=0`, full finite differences.

Run 1 continues the trivial equilibrium (the origin) in `rho` from 0,
relying on bifpy's own automatic `mxbf`-driven branch-tracing (the same
mechanism lorenz_equations_hopf_continuation.py's own `lrz` already
establishes) rather than explicit restarts: a pitchfork branch point at
rho=1 (the origin's own two mirror-image nontrivial equilibria
branching off - never restarted from directly, since this demo's own
target is the origin's own unstable manifold, not those wings) and,
along each of those two automatically-traced wings, a genuine Hopf
bifurcation at the classic value rho=24.736842 - `stop=["HB1"]` bounds
*each* automatically-traced branch at its own first Hopf point, not the
whole run globally (confirmed directly: both wings' own Hopf points,
labeled fourth and fifth overall, appear in bifpy's own result), so
Run 2 restarts from the *second* Hopf point found overall (matching
the real demo's own `r1('HB2')`) - the other wing's mirror image would
have worked identically, by the same symmetry
lorenz_equations_hopf_continuation.py's own docstring already
describes.

Run 2 branch-switches onto the bifurcating periodic-orbit family and
continues it to rho=24.0579 (a value close to, but before, the true
connection this whole demo is looking for). Runs 3-4 repeat the
familiar "trivial branch, look for branch points, then branch-switch
onto the nontrivial one" idiom (extending to NDIM=6 to carry the
orbit's own direct variational equation, searching for a `BRANCH_POINT`
of its own trivial eigenfunction, then growing the nontrivial one's own
norm to 1).

Run 5 extends the system to NDIM=9, integrating *backwards* in time
from the periodic orbit along its own eigenfunction until it crosses
the Poincare section Sigma={x=10} (`UZR`+`stop=["UZ1"]`, not `UZSTOP`
- Auto-07p's own real distinction between "label a zero-crossing" and
"also stop there", both needed together here, unlike every other
Poincare-section-style search in this directory so far, which used
`UZSTOP` alone).

Run 6 extends the system to NDIM=12, integrating *away* from the
origin along its own unstable eigenvector (a closed-form direction,
recomputed directly from the *current* rho/beta/sigma at every
`stpnt`/`bcnd` call - unlike `p2c`'s own equilibrium/eigenvector, which
are themselves genuine continuation unknowns, `pcl`'s own origin stays
fixed at (0,0,0) for every rho, with no extra free parameters or
boundary equations needed for it) until it too crosses Sigma - genuinely
finding *two* crossings here (`stop=["UZ2"]`, the second one is "the
one we want", per the real demo's own script comment) - the concrete
case that first surfaced a genuine, since-fixed upstream Auto-07p bug
in an older installed version (see `docs/TODO.md`): the currently
installed Debian package finds only one crossing here, but the
reference git clone's current `HEAD`, rebuilt from source, finds both,
matching this port and the real demo's own intent exactly. bifpy's own
vendored `auto/src/*.f90` already matches that fixed `HEAD`, so this
port was never at risk of the older bug itself.

Run 7 seeds Lin's method's own starting gap vector and norm from the
two connecting orbits' own facing endpoints, then closes that gap
(`eta` to 0) while homotopying `rho` towards the true connection's own
value (rho=24.0579, matching Run 2's own approximate target almost
exactly). Run 8 keeps the gap closed and continues the resulting
genuine connection in `rho` and `beta` together, in both directions
from the same restart point - forwards to rho=80 (crossing rho=25
along the way, `UZR`-labeled, matching `p2c`'s own already-known
"literature value" for this connection - see that module's own
docstring), backwards to a fold.

Every value below matches Auto-07p's own reference git clone (rebuilt
from source at its own current `HEAD`, not the older installed Debian
package - see above) running pcl.auto unmodified to 6-8 significant
digits throughout every run, at every labeled point along the way,
including both of Run 6's own two Poincare-section crossings and both
directions of Run 8's own two-parameter continuation - no
`ABNORMAL_TERMINATION` anywhere, on the first full attempt.

Ends by plotting one bifpy.views.Viewer scene, matching pcl.auto's own
final save() call ('cont', Run 8's own two-parameter locus) and this
directory's own plaut04.rc directly (confirmed against a live real
plaut04 window): "Graph Type = 0" (a solution diagram), "3DSol = Yes",
"Graph Style = 1" - tubes, drawn as lines here instead, the same
substitution every other bifpy.views demo in this directory already
makes - "X/Y/Z Axis Solution = 1,7,10 / 2,8,11 / 3,9,12" - three
separate (x, y, z) curves per solution: state indices 0-2 (the
periodic orbit itself), 6-8 (the first connecting orbit, integrated
backwards from it), and 9-11 (the second connecting orbit, integrated
away from the origin) - the eigenfunction (indices 3-5) is not one of
the rc's own three groups here, unlike p2c's own analogous scene.
"Labels = -3" (every labeled solution) - the same many-orbit idiom
lorenz_point_to_cycle_connection_continuation.py's own p2c scene
already establishes (confirmed live there too): every labeled point of
Run 8's own forward and backward directions together gets its own
single gradient color, shared across its own three groups, so the
three curves belonging to one connection stay visually associated
while still distinguishable from every other one. "Coloring Method =
-5" (POINT, a smooth per-mesh gradient) has no direct bifpy.views
equivalent yet - approximated by the per-solution gradient instead,
the same approximation p2c's own docstring already explains.

Run this example with:

    source .venv/bin/activate
    python examples/auto/lorenz_equilibrium_to_cycle_lin_method_continuation.py
"""

import math

import matplotlib
import matplotlib.colors

from bifpy import auto, results, views


def _label_gradient_colors(count):
    """count evenly-spaced colors sampled across a continuous rainbow
    colormap - see unstable_manifold_growth_continuation.py's own
    docstring for the full explanation (approximating PLAUT04's own
    smooth "color by label"/"color by point" gradient).
    """
    colormap = matplotlib.colormaps["rainbow"]
    return [
        matplotlib.colors.rgb2hex(colormap(index / max(count - 1, 1)))
        for index in range(count)
    ]


# Suppresses every start-point marker glyph entirely (point_markers
# maps every results.PointType to None) - with many overlaid orbits
# already crowding this one 3D scene, marker glyphs are only clutter
# that obscures the curves themselves, not useful information.
NO_MARKERS = {point_type: None for point_type in results.PointType}


def lorenz_rhs(state3, parameters):
    """The classic Lorenz equations' own right-hand side, evaluated at
    any 3-vector (a point on the cycle, either connecting orbit, or the
    origin equilibrium) - matching pcl.f90's own RHS exactly.
    """
    x, y, z = state3[0], state3[1], state3[2]
    rho, beta, sigma = parameters[0], parameters[1], parameters[2]
    return [sigma * (y - x), rho * x - y - x * z, x * y - beta * z]


def lorenz_jacobian(state3, parameters):
    """The classic Lorenz equations' own Jacobian - matching pcl.f90's
    own RHS's DFDU output exactly (used internally, for the variational
    equation below - never exposed to Auto-07p itself as an analytic
    derivative; this whole demo runs on jac=0).
    """
    x, y, z = state3[0], state3[1], state3[2]
    rho, beta, sigma = parameters[0], parameters[1], parameters[2]
    return [
        [-sigma, sigma, 0.0],
        [rho - z, -1.0, -x],
        [y, x, -beta],
    ]


def origin_unstable_eigenvector(parameters):
    """The origin's own unstable eigenvector, in closed form - matching
    pcl.f90's own literal formula exactly (both in STPNT and BCND):
    `ev(1) = rho/(-0.5+0.5*sigma+0.5*sqrt(1-2*sigma+sigma**2+4*rho*sigma))`,
    `ev(2)=1`, `ev(3)=0`, normalized. This is *not* the same closed form
    p2c_equations's own starting_point uses for the same equilibrium
    (that one solves for the true eigenvector's own first component in
    terms of sigma; this one has rho there instead) - kept exactly as
    written in the real source rather than "corrected" to the
    mathematically-derived form, since Lin's method's own starting
    direction only needs to be close to the true unstable manifold, not
    exactly on it (the method's own gap-closing homotopy accounts for
    the difference), and this project never adjusts Auto-07p's own
    algorithms.
    """
    rho, beta, sigma = parameters[0], parameters[1], parameters[2]
    ev0 = rho / (-0.5 + 0.5 * sigma + 0.5 * math.sqrt(1.0 - 2.0 * sigma + sigma * sigma + 4.0 * rho * sigma))
    ev1, ev2 = 1.0, 0.0
    norm = math.sqrt(ev0 * ev0 + ev1 * ev1 + ev2 * ev2)
    return [ev0 / norm, ev1 / norm, ev2 / norm]


def pcl_equations(state, parameters):
    """The Lorenz equations, doubled to carry the periodic orbit's own
    direct variational equation (NDIM=6), further extended with a
    connecting orbit integrated backwards from the cycle (NDIM=9), and
    finally a second connecting orbit integrated away from the origin
    (NDIM=12) - matching pcl.f90's own FUNC exactly.
    """
    equations = lorenz_rhs(state[0:3], parameters)
    if len(state) == 3:
        return equations

    period = parameters[10]
    equations = [period * value for value in equations]
    a = lorenz_jacobian(state[0:3], parameters)
    w = state[3:6]
    log_fm = parameters[11]
    equations += [
        period * sum(a[i][j] * w[j] for j in range(3)) - log_fm * w[i]
        for i in range(3)
    ]
    if len(state) == 6:
        return equations

    t_plus = parameters[13]
    equations += [t_plus * value for value in lorenz_rhs(state[6:9], parameters)]
    if len(state) == 9:
        return equations

    t_minus = parameters[15]
    equations += [t_minus * value for value in lorenz_rhs(state[9:12], parameters)]
    return equations


def make_starting_point():
    """Builds a `stpnt` callback matching pcl.f90's own STPNT exactly.
    Sets nothing at len(state)==6 (the restart record already has
    everything needed there - see lorenz_point_to_cycle_connection_
    continuation.py's own starting_point for why this is safe).

    len(state)==9 (Run 5) reproduces STPNT's own Fortran `SAVE`d
    `s(6)`: the orbit's and eigenfunction's own actual values at the
    connecting orbit's own first mesh point (normalized_time==0) are
    captured once into `saved_state` (a closure variable - see
    saddle_node_hopf_reinjection_continuation.py's own
    make_starting_point for why this is safe) and reused, fixed, to
    build every other mesh point's own tiny initial step away from that
    same point - using the fixed literal delta=1e-7 (matching STPNT's
    own local PARAMETER, not PAR(15), even though both hold the same
    value).

    len(state)==12 (Run 6) builds a tiny step from the origin along its
    own unstable eigenvector (origin_unstable_eigenvector, using
    whatever rho/beta/sigma are already set to by that point in the
    restart chain).
    """
    saved_state = []

    def starting_point(state, parameters, normalized_time):
        ndim = len(state)
        if ndim == 9:
            if normalized_time == 0.0:
                saved_state[:] = list(state[0:6])
            delta = 1e-7
            for i in range(3):
                state[6 + i] = saved_state[i] + delta * saved_state[3 + i]
            return
        if ndim == 12:
            eps = 1e-7
            ev = origin_unstable_eigenvector(parameters)
            for i in range(3):
                state[9 + i] = eps * ev[i]
            return
        if ndim == 6:
            return

        parameters[0] = 0.0
        parameters[1] = 8.0 / 3.0
        parameters[2] = 10.0
        parameters[14] = 1e-7   # PAR(15): delta
        parameters[16] = 1e-7   # PAR(17): eps
        parameters[20] = 0.0    # PAR(21): sigma+
        parameters[21] = 0.0    # PAR(22): sigma-
        state[0] = state[1] = state[2] = 0.0

    return starting_point


def make_pvls_ndim9():
    """Builds a `pvls` callback matching pcl.f90's own PVLS NDIM==9
    branch - seeding sigma+=PAR(21) exactly once per restart (a
    Fortran `SAVE`d `FIRST` flag, reproduced the same way
    make_starting_point's own saved_state is) from the connecting
    orbit's own starting boundary value.
    """
    first = [True]

    def pvls(state, parameters, extras):
        if not first[0]:
            return
        first[0] = False
        parameters[20] = state[0][6] - 10.0

    return pvls


def make_pvls_ndim12(nbc):
    """Builds a `pvls` callback matching pcl.f90's own PVLS NDIM==12
    branch - matches make_pvls_ndim9's own "seed once" pattern. At
    NBC=15 (Run 6), seeds sigma-=PAR(22) from the second connecting
    orbit's own ending boundary value. At NBC=17 (Run 7 onward), seeds
    Lin's method's own starting gap vector (Zx,Zy,Zz=PAR(24:26)) and
    its own norm (eta=PAR(23)) from the displacement between the two
    connecting orbits' own facing endpoints (BV0 of the first minus BV1
    of the second - the opposite order from saddle_node_hopf_
    reinjection_continuation.py's own equivalent, matching pcl.f90's
    own literal `GETP("BV0",6+i,U) - GETP("BV1",9+i,U)`) - skipped once
    that vector is already nonzero, matching the real source's own
    guard.
    """
    first = [True]

    def pvls(state, parameters, extras):
        if not first[0]:
            return
        first[0] = False
        if nbc == 15:
            parameters[21] = state[-1][9] - 10.0
        elif nbc == 17:
            if parameters[23] ** 2 + parameters[24] ** 2 + parameters[25] ** 2 > 0:
                return
            displacement = [state[0][6 + i] - state[-1][9 + i] for i in range(3)]
            norm = math.sqrt(sum(value ** 2 for value in displacement))
            parameters[22] = norm
            parameters[23], parameters[24], parameters[25] = [value / norm for value in displacement]

    return pvls


def make_bcnd(nbc):
    """Builds a `bcnd` callback matching pcl.f90's own BCND exactly -
    periodicity of the orbit and its own eigenfunction plus that
    eigenfunction's own normalization (NBC=7); then, once the first
    connecting orbit exists (NBC=11), its own starting point on the
    eigenfunction and its own ending condition (a free gap parameter
    sigma+); then, once the second connecting orbit exists (NBC=15),
    its own starting point on the origin's own unstable eigenvector and
    ending condition (a free gap parameter sigma-); then, once Lin's
    method's own gap-closing condition exists (NBC=17), the two
    connecting orbits' own facing endpoints, offset by the Lin vector
    and its own gap size.
    """

    def bcnd(state_at_left, state_at_right, parameters):
        conditions = [state_at_left[i] - state_at_right[i] for i in range(3)]
        conditions += [state_at_right[3 + i] - state_at_left[3 + i] for i in range(3)]
        conditions.append(parameters[12] - sum(state_at_left[3 + i] ** 2 for i in range(3)))
        if nbc == 7:
            return conditions

        delta = parameters[14]
        conditions += [
            state_at_right[6 + i] - (state_at_left[i] + delta * state_at_left[3 + i])
            for i in range(3)
        ]
        conditions.append(state_at_left[6] - 10.0 - parameters[20])
        if nbc == 11:
            return conditions

        eps = parameters[16]
        ev = origin_unstable_eigenvector(parameters)
        conditions += [state_at_left[9 + i] - eps * ev[i] for i in range(3)]
        if nbc == 15:
            conditions.append(state_at_right[9] - 10.0 - parameters[21])
            return conditions

        eta = parameters[22]
        zx, zy, zz = parameters[23], parameters[24], parameters[25]
        conditions.append(state_at_left[6] - state_at_right[9] - eta * zx)
        conditions.append(state_at_left[7] - state_at_right[10] - eta * zy)
        conditions.append(state_at_left[8] - state_at_right[11] - eta * zz)
        return conditions

    return bcnd


def make_icnd(nint):
    """Builds an `icnd` callback matching pcl.f90's own ICND exactly -
    the periodic orbit's own phase condition, always; then, once
    NINT==2, a second condition pinning the second connecting orbit
    (U(10:12), unconditionally - unlike saddle_node_hopf_reinjection_
    continuation.py's own equivalent, pcl has no codimension choice at
    all) against how far it has moved since the previous continuation
    step.
    """

    def icnd(state, state_at_previous_step, tangent, tangent_at_previous_step, parameters):
        conditions = [sum(state[i] * tangent_at_previous_step[i] for i in range(3))]
        if nint == 1:
            return conditions
        conditions.append(sum(
            tangent_at_previous_step[9 + i] * (state[9 + i] - state_at_previous_step[9 + i])
            for i in range(3)
        ))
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
    starting_point = make_starting_point()

    print("Run 1: continuing the origin, automatically tracing both of its own bifurcating wings to their Hopf points...")
    settings_1 = dict(ips=auto.IPS_EQUILIBRIUM, ndim=3, npar=26, ilp=0, itnw=7, ds=0.1, dsmax=2.0)
    result_1 = auto.run(pcl_equations, starting_point, settings_1, icu=[1], uzstop={1: 31.6}, stop=["HB1"])
    for index, branch in enumerate(result_1.branches):
        print(f"  branch {index}:")
        print_points(branch.points, [("rho", 0)])
    hopf_points = [
        point for branch in result_1.branches for point in branch.points
        if point.point_type == auto.PointType.HOPF_BIFURCATION
    ]
    hopf_point = hopf_points[1]

    print("\nRun 2: branch-switching onto the periodic orbit, continuing to rho=24.0579...")
    settings_2 = dict(settings_1, ips=auto.IPS_PERIODIC_ORBIT, ntst=50)
    result_2 = auto.restart(
        pcl_equations, settings_2,
        restart_point=hopf_point, isw=auto.ISW_HOPF_TO_PERIODIC_ORBIT, source_ips=auto.IPS_EQUILIBRIUM,
        icu=[1, 11], uzstop={1: 24.0579}, stop=[],
    )
    print_points(result_2.branches[0].points, [("rho", 0), ("T", 10)])
    seed_3 = _last_usable_point(result_2.branches[0].points)

    print("\nRun 3: extending to NDIM=6, continuing the trivial (direct) eigenfunction to its own first branch point...")
    settings_3 = dict(settings_2, ips=auto.IPS_GENERAL_BVP, ndim=6, nbc=7, nint=1, ds=-0.1, dsmin=1e-7, dsmax=1.0)
    result_3 = auto.restart(
        pcl_equations, settings_3,
        restart_point=seed_3, isw=1, source_ips=auto.IPS_PERIODIC_ORBIT,
        icu=[12, 13, 11], stpnt=starting_point, bcnd=make_bcnd(7), icnd=make_icnd(1),
        uzstop={}, stop=["BP1"],
    )
    print_points(result_3.branches[0].points, [("mu", 11), ("h", 12), ("T", 10)])
    seed_4 = _last_usable_point(result_3.branches[0].points)

    print("\nRun 4: branch-switching onto the nontrivial (direct) eigenfunction, growing its norm to 1...")
    settings_4 = dict(settings_3, ds=1.0, dsmin=1e-5, dsmax=100.0)
    result_4 = auto.restart(
        pcl_equations, settings_4,
        restart_point=seed_4, isw=-1,
        icu=[12, 13, 11], stpnt=starting_point, bcnd=make_bcnd(7), icnd=make_icnd(1),
        uzstop={13: 1.0}, stop=[],
    )
    print_points(result_4.branches[0].points, [("mu", 11), ("h", 12), ("T", 10)])
    seed_5 = _last_usable_point(result_4.branches[0].points)

    print("\nRun 5: extending to NDIM=9, integrating backwards from the periodic orbit to Sigma={x=10}...")
    settings_5 = dict(settings_4, ndim=9, nbc=11, ds=1.0)
    result_5 = auto.restart(
        pcl_equations, settings_5,
        restart_point=seed_5, isw=1,
        icu=[14, 12, 11, 21], stpnt=starting_point, bcnd=make_bcnd(11), icnd=make_icnd(1),
        pvls=make_pvls_ndim9(),
        uzr={21: 0.0}, uzstop={}, stop=["UZ1"],
    )
    print_points(result_5.branches[0].points, [("T+", 13), ("mu", 11), ("T", 10), ("sigma+", 20)])
    seed_6 = _last_usable_point(result_5.branches[0].points)

    print("\nRun 6: extending to NDIM=12, integrating away from the origin to Sigma (second crossing is the one we want)...")
    settings_6 = dict(settings_5, ndim=12, nbc=15)
    result_6 = auto.restart(
        pcl_equations, settings_6,
        restart_point=seed_6, isw=1,
        icu=[16, 22, 14, 12, 11], stpnt=starting_point, bcnd=make_bcnd(15), icnd=make_icnd(1),
        pvls=make_pvls_ndim12(nbc=15),
        uzr={22: 0.0}, stop=["UZ2"],
    )
    print_points(result_6.branches[0].points, [("T-", 15), ("sigma-", 21), ("T+", 13), ("mu", 11), ("T", 10)])
    seed_7 = _last_usable_point(result_6.branches[0].points)

    print("\nRun 7: seeding and closing the Lin gap (eta to 0), homotopying rho towards the true connection...")
    thl = {11: 0.0, 14: 0.0, 16: 0.0}
    settings_7 = dict(settings_6, nbc=17, nint=2, npr=10, ds=-0.01, dsmin=1e-7, dsmax=0.1)
    result_7 = auto.restart(
        pcl_equations, settings_7,
        restart_point=seed_7, isw=1,
        icu=[23, 1, 15, 17, 16, 14, 12, 11], stpnt=starting_point, bcnd=make_bcnd(17), icnd=make_icnd(2),
        pvls=make_pvls_ndim12(nbc=17), thl=thl,
        uzr={23: 0.0}, stop=["UZ1"],
    )
    print_points(result_7.branches[0].points, [("eta", 22), ("rho", 0), ("delta", 14), ("eps", 16)])
    seed_8 = _last_usable_point(result_7.branches[0].points)

    print("\nRun 8: keeping the gap closed, continuing in rho and beta...")
    settings_8 = dict(settings_7, ilp=1, npr=200, ds=0.1, dsmax=1.0)
    icu_8 = [1, 2, 15, 17, 16, 14, 12, 11]
    result_8a = auto.restart(
        pcl_equations, settings_8,
        restart_point=seed_8, isw=1,
        icu=icu_8, stpnt=starting_point, bcnd=make_bcnd(17), icnd=make_icnd(2),
        pvls=make_pvls_ndim12(nbc=17), thl=thl,
        uzr={1: 25.0}, uzstop={1: 80.0}, stop=["LP1"],
    )
    print("  forward (to rho=80):")
    print_points(result_8a.branches[0].points, [("rho", 0), ("beta", 1), ("delta", 14)])

    result_8b = auto.restart(
        pcl_equations, dict(settings_8, ds=-0.1),
        restart_point=seed_8, isw=1,
        icu=icu_8, stpnt=starting_point, bcnd=make_bcnd(17), icnd=make_icnd(2),
        pvls=make_pvls_ndim12(nbc=17), thl=thl,
        uzr={1: 25.0}, uzstop={1: 80.0}, stop=["LP1"],
    )
    print("  backward (to the first fold):")
    print_points(result_8b.branches[0].points, [("rho", 0), ("beta", 1), ("delta", 14)])

    labeled_points = list(result_8a.branches[0].labeled_points) + list(result_8b.branches[0].labeled_points)
    gradient = _label_gradient_colors(len(labeled_points))
    viewer = views.Viewer()
    for index, point in enumerate(labeled_points):
        color = gradient[index]
        viewer.solution_view(
            point, x=0, y=1, z=2, style="line",
            coloring=None, color_list=[color], legend=False,
            xlabel="x", ylabel="y", zlabel="z", point_markers=NO_MARKERS,
        )
        viewer.solution_view(
            point, x=6, y=7, z=8, style="line",
            coloring=None, color_list=[color], legend=False,
            point_markers=NO_MARKERS,
        )
        viewer.solution_view(
            point, x=9, y=10, z=11, style="line",
            coloring=None, color_list=[color], legend=False,
            point_markers=NO_MARKERS,
        )
    viewer.plotter.add_text("pcl: Lorenz equilibrium-to-cycle connection, Lin's method")
    viewer.show()


if __name__ == "__main__":
    main()
