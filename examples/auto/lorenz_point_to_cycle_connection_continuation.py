"""Computing a point-to-cycle heteroclinic connection in the Lorenz
equations - from the origin's own unstable manifold to a periodic
orbit - via homotopy, then continuing it in two system parameters,
with bifpy's Auto Python API (bifpy.auto).

This is a direct port of Auto-07p's own "p2c" demo (see
examples/auto/README.md for the full demo correspondence table) - same
model, parameters, and settings as the real demo's own p2c.f90,
following its own p2c.auto script exactly. Unlike every other demo in
this directory, p2c.auto has no `c.*` AUTO-constants file at all - it
passes every AUTO-constant directly as a keyword argument to `run()`
across a chain of ten restarts, each one (when not overridden) simply
inheriting whatever the previous step's own constants already were,
the same way a real `c.xxx.N` file inheriting an unspecified value
from `c.xxx.(N-1)` would - this port reproduces that chain explicitly,
building up one Python settings `dict` step by step
(`dict(previous, **overrides)`, the same pattern every other port in
this directory already uses for its own successive runs, just
threaded through more of them here since almost nothing in this
particular demo restates settings that already carried over).

The model is the classic Lorenz equations (the same one
lorenz_equations_hopf_continuation.py's own `lrz` already ports):

    x' = sigma*(y - x)
    y' = r*x - y - x*z
    z' = x*y - b*z

with PAR(1..3) = (r, b, sigma). `p2c.f90`'s own `FUNC` never fills in
`DFDU`/`DFDP` at all (its own local Jacobian, computed in `RHS`, is
only ever used internally, to build the variational/adjoint equations
below - never copied out) - `settings["jac"]` stays at Auto-07p's own
default (0, full finite differences) throughout this whole port,
unlike every other demo in this directory, which always supplied at
least a partial analytic Jacobian.

Steps 1-3 reproduce the same trivial-equilibrium -> nontrivial-
equilibrium -> periodic-orbit branch-switch sequence
lorenz_equations_hopf_continuation.py already performs (a pitchfork
branch point at r=1, and the classic Hopf bifurcation at
r = sigma*(sigma+b+3)/(sigma-b-1)), just via explicit restarts rather
than bifpy's own automatic `mxbf`-based branch-tracing (`MXBF=0` here,
matching the real demo's own choice) - Step 3 grows the resulting
periodic orbit to r=21.

Step 4 restarts that periodic orbit as a doubled (NDIM=6) general BVP
(`source_ips=auto.IPS_PERIODIC_ORBIT`, the same technique
restricted_three_body_libration_points_and_orbit_families.py's own
`compute_floquet_eigenfunction` already establishes) carrying the
cycle's own *adjoint* variational equation alongside it - unlike that
r3b stage, the eigenvalue enters as a coefficient inside the ODE
itself (`w' = -T*A^T*w - mu*w`, `mu = log(FM)`) rather than as an
explicit multiplier in the boundary condition, so plain periodicity of
`w` suffices as its own boundary condition. Starting from the trivial
solution `w=0` (always a solution, for any `mu`), this searches for
genuine eigenvalues of the adjoint monodromy operator as `BRANCH_POINT`
values of `mu` - the same "trivial branch, look for branch points at
the true eigenvalues" idiom linear_ode_eigenvalue_continuation.py's
own `lin` already establishes, here for a Floquet multiplier instead
of a linear ODE's own eigenvalue. Two are found: `mu=0` (`log(1)`, the
trivial multiplier every periodic orbit's own monodromy matrix has,
tangent to the orbit itself - not interesting, just a natural place to
stop the search) and `mu=-0.231854` (the genuinely interesting leading
eigenvalue). Step 5 branch-switches from the *first* of these (not the
one the search stopped at) onto the corresponding nontrivial
eigenfunction, growing its own norm to 1.

Step 6 extends the system again (NDIM=9), adding a connecting orbit
that starts as a tiny step from the origin along its own analytically
computed unstable eigenvector (`STPNT`'s own closed-form formula for
the Lorenz equilibrium's own exit eigenvector/eigenvalue - the same
general technique already established in, e.g., von_karman_swirling_
flow_continuation.py's own `kar`, though this demo's own origin
equilibrium and its own eigenvector stay genuine continuation unknowns
throughout, rather than fixed constants) - `pvls` below reproduces
`p2c.f90`'s own trick of using this closed-form linearized estimate to
seed two "homotopy parameters" (`h1`, `h2` - each a measure of how far
the connecting orbit's own endpoint still is from truly landing on the
target cycle) *before* the doubled system that could otherwise compute
them genuinely even exists yet. Once NDIM=9 (Steps 6 onward), the real,
fully nonlinear `h1`/`h2` (computed directly in `bcnd` from the
connecting orbit's own actual endpoint) take over, and this `pvls`
estimate stops mattering (it only ever runs for NDIM=6). Step 6 grows
the connection until `h1` reaches zero for the third time; Step 7
continues in the opposite direction until `h2` reaches zero, at
which point `r` jumps to approximately 24.058 - a value already known
from the literature (see pcl's own manual chapter) to be close to
where a genuine point-to-cycle connection exists in the Lorenz system.
Step 8 grows the connecting orbit's own length (`PAR(13)`) further,
holding `h1`/`h2` fixed at whatever (already tiny) values they already
have simply by leaving their own reserved parameters out of `icu` from
here on (the same "IFIXED via omission" idiom
koper_van_der_pol_saddle_node_homoclinic_continuation.py's own Runs 12
and 13 already use, achieved here without HomCont's `IFIXED`
AUTO-constant at all, since this is a general BVP, not HomCont).

Steps 9-10 restart from the first of Step 8's own three labeled
points (connection length 3, not the final length-5 one) and continue
the whole connection in two system parameters at once - first `r`
alone (Step 8), then `r` and `sigma` together (Steps 9-10) - forward
and backward, tracing out a genuine two-parameter locus of this
point-to-cycle connection.

Every value below matches the real installed Auto-07p (the auto-07p
Debian package) running p2c.auto unmodified to 6-7 significant digits
throughout all ten steps, at every labeled point along the way -
including the final two-parameter continuation's own 450-step forward
and backward runs, both matching to 7 significant digits at every
labeled point despite `jac=0` (full finite differences) throughout.
No unintended `ABNORMAL_TERMINATION` anywhere in this port, on the
first real attempt.

Ends by plotting one bifpy.views.Viewer scene, matching p2c.auto's own
single save() call ('cont', the two-parameter locus) and this
directory's own plaut04.rc directly (confirmed against a live real
plaut04 window): "Graph Type = 0" - a solution diagram - "3D = Yes",
"Graph Style = 1" - tubes, drawn as lines here instead, the same
substitution every other bifpy.views demo in this directory already
makes - "X/Y/Z Axis Solution = 1,4,7 / 2,5,8 / 3,6,9" - three separate
(x, y, z) curves overlaid at once, per solution: state indices 0-2
(the periodic orbit itself), 3-5 (its own adjoint eigenfunction), and
6-8 (the connecting orbit) - the same three-group idiom saddle_node_
hopf_reinjection_continuation.py's own cb already establishes for a
genuinely analogous structure (a cycle plus an eigenfunction plus a
connecting orbit, all sharing one state vector). "Labels = -3" (every
labeled solution) - confirmed live, the real default view overlays
every one of the 450-step forward/backward run's own many labeled
connections at once (a family of nested spiral loops), not just one -
the same many-orbit idiom lorenz_stable_manifold_continuation.py's own
docstring already establishes, generalized here to three groups per
orbit instead of one: each labeled point (both directions together)
gets its own single gradient color, shared across its own three
groups, so the three curves belonging to one specific connection stay
visually associated while still being distinguishable from every other
one. "Coloring Method = -5" (POINT, a smooth gradient along each
individual curve's own mesh) has no direct bifpy.views equivalent yet
- approximated by the per-solution LABEL-style gradient instead, the
same approximation already used throughout this directory wherever
PLAUT04's own smooth coloring modes have no bifpy.views counterpart.

Run this example with:

    source .venv/bin/activate
    python examples/auto/lorenz_point_to_cycle_connection_continuation.py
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
# maps every results.PointType to None) - with three overlaid curves
# already crowding this one 3D scene, marker glyphs are only clutter
# that obscures the curves themselves, not useful information.
NO_MARKERS = {point_type: None for point_type in results.PointType}


def lorenz_rhs(state3, parameters):
    """The plain Lorenz equations' own right-hand side, evaluated at
    any 3-vector (a point on the cycle, the connecting orbit, or the
    origin equilibrium) - matching p2c.f90's own RHS exactly.
    """
    x, y, z = state3[0], state3[1], state3[2]
    r, b, sigma = parameters[0], parameters[1], parameters[2]
    return [sigma * (y - x), r * x - y - x * z, x * y - b * z]


def lorenz_jacobian(state3, parameters):
    """The plain Lorenz equations' own Jacobian - matching p2c.f90's
    own RHS's DFDU output exactly.
    """
    x, y, z = state3[0], state3[1], state3[2]
    r, b, sigma = parameters[0], parameters[1], parameters[2]
    return [
        [-sigma, sigma, 0.0],
        [r - z, -1.0, -x],
        [y, x, -b],
    ]


def p2c_equations(state, parameters):
    """The Lorenz equations, doubled to also carry the cycle's own
    adjoint eigenfunction (NDIM=6) and, further, a connecting orbit
    reaching from the origin toward that cycle (NDIM=9) - matching
    p2c.f90's own FUNC exactly. state holds (x, y, z) alone (NDIM=3),
    or (x, y, z, w1, w2, w3) (NDIM=6, w the adjoint eigenfunction), or
    those six plus (cx, cy, cz) (NDIM=9, the connecting orbit).
    """
    equations = lorenz_rhs(state[0:3], parameters)
    if len(state) == 3:
        return equations

    period = parameters[10]
    equations = [period * value for value in equations]

    a = lorenz_jacobian(state[0:3], parameters)
    log_fm = parameters[11]
    w = state[3:6]
    equations += [
        -period * sum(a[j][i] * w[j] for j in range(3)) - log_fm * w[i]
        for i in range(3)
    ]
    if len(state) == 6:
        return equations

    connection_time = parameters[12]
    equations += [connection_time * value for value in lorenz_rhs(state[6:9], parameters)]
    return equations


def starting_point(state, parameters, normalized_time):
    """Sets the cold-start values (r=0, b=8/3, sigma=10, the origin,
    and the origin's own exit eigenvector/eigenvalue for r=21 - see
    this module's own docstring) when len(state)==3 (the true cold
    start), or the connecting orbit's own tiny initial step along that
    eigenvector when len(state)==9 - matching p2c.f90's own STPNT
    exactly. Sets nothing at all when len(state)==6: p2c.f90's own
    STPNT has no such branch either (its own unconditional
    reassignments only run for a genuine NDIM==3 cold start - restarts
    with NDIM==6 already have every value they need from the restart
    record itself, matching bifpy's own zero-fill default for
    genuinely new state components exactly).
    """
    if len(state) == 9:
        epsilon = parameters[22]
        state[6] = parameters[13] + epsilon * parameters[16]
        state[7] = parameters[14] + epsilon * parameters[17]
        state[8] = parameters[15] + epsilon * parameters[18]
        return
    if len(state) == 6:
        return

    r, b, sigma = 0.0, 8.0 / 3.0, 10.0
    state[0] = state[1] = state[2] = 0.0
    parameters[0] = r
    parameters[1] = b
    parameters[2] = sigma
    parameters[11] = -1.0   # PAR(12): eigenvalue approximation (log of Floquet multiplier)
    parameters[12] = 0.0    # PAR(13): initial connection time
    parameters[13] = 0.0    # PAR(14): equilibrium x
    parameters[14] = 0.0    # PAR(15): equilibrium y
    parameters[15] = 0.0    # PAR(16): equilibrium z

    r_for_eigenvector = 21.0
    v1 = 1.0 - sigma + math.sqrt((1.0 - sigma) ** 2 + 4.0 * r_for_eigenvector * sigma)
    v2 = 2.0 * r_for_eigenvector
    v3 = 0.0
    norm = math.sqrt(v1 ** 2 + v2 ** 2 + v3 ** 2)
    parameters[16] = v1 / norm  # PAR(17)
    parameters[17] = v2 / norm  # PAR(18)
    parameters[18] = v3 / norm  # PAR(19)
    parameters[19] = (-1.0 - sigma + math.sqrt((1.0 - sigma) ** 2 + 4.0 * r_for_eigenvector * sigma)) / 2.0  # PAR(20)
    parameters[22] = -1e-4      # PAR(23): epsilon for the starting connecting-orbit step


def bcnd(state_at_left, state_at_right, parameters):
    """Boundary conditions - matching p2c.f90's own BCND exactly.
    Periodicity of the cycle and its own adjoint eigenfunction, plus
    the eigenfunction's own normalization (NBC=7); then, once the
    connecting orbit exists (NBC=19), its own starting point on the
    eigenvector, the origin's own equilibrium condition and exit-
    eigenvector/eigenvalue equation, that eigenvector's own
    normalization, and the two homotopy-parameter defining equations
    (h1, h2) at the connecting orbit's own actual endpoint.
    """
    conditions = [state_at_left[i] - state_at_right[i] for i in range(3)]
    conditions += [state_at_right[3 + i] - state_at_left[3 + i] for i in range(3)]
    conditions.append(sum(state_at_left[3 + i] ** 2 for i in range(3)) - parameters[9])
    if len(state_at_left) == 6:
        return conditions

    epsilon = parameters[22]
    conditions += [
        state_at_left[6 + i] - parameters[13 + i] - epsilon * parameters[16 + i]
        for i in range(3)
    ]

    equilibrium = [parameters[13], parameters[14], parameters[15]]
    conditions += lorenz_rhs(equilibrium, parameters)

    exit_eigenvector = parameters[16:19]
    exit_eigenvalue = parameters[19]
    a = lorenz_jacobian(equilibrium, parameters)
    conditions += [
        sum(a[i][j] * exit_eigenvector[j] for j in range(3)) - exit_eigenvalue * exit_eigenvector[i]
        for i in range(3)
    ]
    conditions.append(sum(v ** 2 for v in exit_eigenvector) - 1.0)

    displacement = [state_at_right[6 + i] - state_at_left[i] for i in range(3)]
    velocity_at_left = lorenz_rhs(state_at_left[0:3], parameters)
    conditions.append(sum(displacement[i] * velocity_at_left[i] for i in range(3)) - parameters[20])
    conditions.append(sum(displacement[i] * state_at_left[3 + i] for i in range(3)) - parameters[21])
    return conditions


def icnd(state, state_at_previous_step, tangent, tangent_at_previous_step, parameters):
    """The cycle's own phase condition - matching p2c.f90's own ICND
    exactly (its own only integral condition).
    """
    return [sum(state[i] * tangent_at_previous_step[i] for i in range(3))]


def pvls(state, parameters, extras):
    """Seeds the two homotopy parameters (PAR(21), PAR(22)) with a
    closed-form linearized estimate of the connecting orbit's own
    endpoint, while NDIM is still 6 (no genuine connecting orbit
    exists yet to compute them from directly) - matching p2c.f90's own
    PVLS exactly (its own "IF(NDIM==6)" guard - this does nothing at
    all once NDIM reaches 9, where bcnd's own genuine h1/h2 equations
    take over).
    """
    point = state[0] if state.ndim == 2 else state
    if len(point) != 6:
        return
    base_point = point[0:3]
    length = parameters[22] * math.exp(parameters[19] * parameters[12])
    equilibrium = parameters[13:16]
    exit_eigenvector = parameters[16:19]
    displacement = [equilibrium[i] + length * exit_eigenvector[i] - base_point[i] for i in range(3)]
    velocity = lorenz_rhs(base_point, parameters)
    parameters[20] = sum(displacement[i] * velocity[i] for i in range(3))
    eigenfunction_at_zero = point[3:6]
    parameters[21] = sum(displacement[i] * eigenfunction_at_zero[i] for i in range(3))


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
    r_columns = [("r", 0)]

    print("Step 1: continuing the trivial equilibrium to the pitchfork branch point...")
    settings = dict(ndim=3, ilp=0, mxbf=0, ds=0.3, dsmax=25, npar=23)
    result_1 = auto.run(p2c_equations, starting_point, settings, icu=[1], stop=["BP1"])
    print_points(result_1.branches[0].points, r_columns)
    branch_point = next(p for p in result_1.branches[0].points if p.point_type == auto.PointType.BRANCH_POINT)

    print("\nStep 2: branch-switching onto the nontrivial equilibrium, to the Hopf bifurcation...")
    result_2 = auto.restart(p2c_equations, settings, restart_point=branch_point, isw=-1, icu=[1], stop=["HB1"])
    print_points(result_2.branches[0].points, r_columns)
    hopf_point = next(p for p in result_2.branches[0].points if p.point_type == auto.PointType.HOPF_BIFURCATION)

    print("\nStep 3: branch-switching onto the periodic orbit, growing r to 21...")
    settings = dict(settings, ips=2, ntst=50)
    result_3 = auto.restart(
        p2c_equations, settings, restart_point=hopf_point, isw=auto.ISW_HOPF_TO_PERIODIC_ORBIT,
        icu=[1, 11], uzstop={1: 21.0},
    )
    print_points(result_3.branches[0].points, r_columns + [("period", 10)])
    seed_4 = _last_usable_point(result_3.branches[0].points)

    print("\nStep 4: continuing the trivial (w=0) adjoint eigenfunction to find its own eigenvalues...")
    settings = dict(settings, ndim=6, ips=4, nbc=7, nint=1, ds=1e-3, dsmin=1e-5, dsmax=1e-2)
    icu_4 = [12, 11, 10]
    result_4 = auto.restart(
        p2c_equations, settings, restart_point=seed_4, isw=1, source_ips=auto.IPS_PERIODIC_ORBIT,
        icu=icu_4, stpnt=starting_point, bcnd=bcnd, icnd=icnd, pvls=pvls,
        stop=["BP2"],
    )
    print_points(result_4.branches[0].points, [("log(FM)", 11), ("period", 10), ("norm", 9)])
    eigenvalue_points = [p for p in result_4.branches[0].points if p.point_type == auto.PointType.BRANCH_POINT]
    leading_eigenvalue_point = eigenvalue_points[0]
    print(f"  -> leading eigenvalue found at log(FM)={leading_eigenvalue_point.all_parameters[11]:.6f}")

    print("\nStep 5: branch-switching onto the nontrivial eigenfunction, growing its own norm to 1...")
    result_5 = auto.restart(
        p2c_equations, settings, restart_point=leading_eigenvalue_point, isw=-1,
        icu=icu_4, stpnt=starting_point, bcnd=bcnd, icnd=icnd, pvls=pvls,
        uzstop={10: 1.0},
    )
    print_points(result_5.branches[0].points, [("log(FM)", 11), ("norm", 9)])
    seed_6 = _last_usable_point(result_5.branches[0].points)

    print("\nStep 6: extending to a connecting orbit, homotopy in (Tc, h1)...")
    settings = dict(settings, ndim=9, nbc=19, isp=0, ds=0.1, dsmin=1e-10, dsmax=500.0)
    icu_6 = [13, 11, 12, 21, 14, 15, 16, 17, 18, 19, 20, 22]
    result_6 = auto.restart(
        p2c_equations, settings, restart_point=seed_6, isw=1,
        icu=icu_6, stpnt=starting_point, bcnd=bcnd, icnd=icnd, pvls=pvls,
        thl={13: 0.0, 11: 0.0}, uzr={21: 0.0}, stop=["UZ3"],
    )
    print_points(result_6.branches[0].points, [("Tc", 12), ("r", 0), ("h1=PAR(21)", 20)])
    seed_7 = _last_usable_point(result_6.branches[0].points)

    print("\nStep 7: homotopy in (r, h2)...")
    settings = dict(settings, nint=0, ds=-1.0, dsmin=1e-5)
    icu_7 = [11, 1, 12, 14, 15, 16, 17, 18, 19, 20, 22]
    result_7 = auto.restart(
        p2c_equations, settings, restart_point=seed_7, isw=1,
        icu=icu_7, stpnt=starting_point, bcnd=bcnd, icnd=icnd, pvls=pvls,
        uzr={22: 0.0}, stop=["UZ1"],
    )
    print_points(result_7.branches[0].points, r_columns + [("period", 10), ("h2=PAR(22)", 21)])
    seed_8 = _last_usable_point(result_7.branches[0].points)
    print(f"  -> connection found at r={seed_8.all_parameters[0]:.6f} - close to the literature's own known point-to-cycle value (~24.058)")

    print("\nStep 8: growing the connecting orbit's own length (Tc) to 5, holding h1/h2 fixed...")
    settings = dict(settings, ds=1.0)
    icu_8 = [13, 1, 11, 12, 14, 15, 16, 17, 18, 19, 20]
    result_8 = auto.restart(
        p2c_equations, settings, restart_point=seed_8, isw=1,
        icu=icu_8, stpnt=starting_point, bcnd=bcnd, icnd=icnd, pvls=pvls,
        uzr={13: [3.0, 4.0]}, uzstop={13: 5.0},
    )
    print_points(result_8.branches[0].points, [("Tc", 12)] + r_columns)
    uz_points_8 = [p for p in result_8.branches[0].points if p.point_type == auto.PointType.USER_SPECIFIED_VALUE]
    seed_9 = uz_points_8[0]

    print("\nStep 9/10: continuing the connection in two system parameters (r, sigma), forward and backward...")
    settings = dict(settings, ntst=50, ds=1e-5, dsmin=1e-7, dsmax=0.5, nmx=450, npr=60)
    icu_9 = [1, 3, 11, 12, 14, 15, 16, 17, 18, 19, 20]
    result_forward = auto.restart(
        p2c_equations, settings, restart_point=seed_9, isw=1,
        icu=icu_9, stpnt=starting_point, bcnd=bcnd, icnd=icnd, pvls=pvls,
    )
    print("  forward:")
    print_points(result_forward.branches[0].points, r_columns + [("sigma", 2)])

    result_backward = auto.restart(
        p2c_equations, dict(settings, ds=-1e-5), restart_point=seed_9, isw=1,
        icu=icu_9, stpnt=starting_point, bcnd=bcnd, icnd=icnd, pvls=pvls,
    )
    print("  backward:")
    print_points(result_backward.branches[0].points, r_columns + [("sigma", 2)])

    labeled_points = list(result_forward.branches[0].labeled_points) + list(result_backward.branches[0].labeled_points)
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
            point, x=3, y=4, z=5, style="line",
            coloring=None, color_list=[color], legend=False,
            point_markers=NO_MARKERS,
        )
        viewer.solution_view(
            point, x=6, y=7, z=8, style="line",
            coloring=None, color_list=[color], legend=False,
            point_markers=NO_MARKERS,
        )
    viewer.plotter.add_text("p2c: Lorenz point-to-cycle connection")
    viewer.show()


if __name__ == "__main__":
    main()
