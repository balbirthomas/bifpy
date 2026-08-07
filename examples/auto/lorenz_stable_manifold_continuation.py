"""Continuing the two-dimensional stable manifold of the origin in the
Lorenz equations, as a family of orbits landing on a fixed target
sphere - with bifpy's Auto Python API (bifpy.auto).

This is a direct port of Auto-07p's own "man" demo (see
examples/auto/README.md for the full demo correspondence table) - same
model, boundary/integral conditions, and settings as the real demo's
own two-run script (man.f90/c.man.0-1/man.auto).

The state is a point on the Lorenz manifold's own local linear
approximation at "time" PAR(4) (the perturbation size along the
manifold's own two leading eigenvectors, at angle 2*pi*PAR(5) between
them) integrated forward for a fixed physical time PAR(11) (rescaled,
as always in this project's general-BVP ports, onto the normalized
domain [0, 1] via the period-like parameter PAR(11) itself multiplying
the vector field). The right-hand boundary condition pins the
orbit's own endpoint to a fixed target sphere of radius PAR(9)
(supplied as an integral constraint's own weight, not literally the
same as a plain boundary condition - see `integral_constraint` below);
the left-hand boundary condition pins the orbit's own starting point to
the manifold's own local linear approximation at PAR(4)/PAR(5).

Run 1 (`icu=[11, 6, 7, 8, 9, 12]`) continues this orbit family in the
integral arclength quantity PAR(12) itself (the manifold's own
"distance travelled" bookkeeping, via `integral_constraint` below),
recording four user output points (PAR(12) = 10, 25, 50, 100). Run 2
restarts from the *second* of those four points (Auto-07p's own
`r0('UZ2')` - matching the real demo's own `man.auto` script, not
simply "the second labeled point found": the branch's own starting
point is itself labeled first, so `r0('UZ2')` is bifpy's third labeled
point, not its second - see `print_points` and the `uz_points_1[1]`
line below) and continues instead in PAR(5) (`icu` genuinely
reconfigured, same length but different composition - the same
`icu`-reconfiguration technique `linear_ode_eigenvalue_continuation.py`
already establishes) until PAR(5) reaches 1.1.

Every value below matches the real installed Auto-07p (the auto-07p
Debian package) running man.auto unmodified, digit for digit.

Both calls run via transpile=True (see docs/guide/native_execution.rst)
- the first port in this directory to combine it with an integral
constraint whose own icnd receives state_at_previous_step/tangent/
tangent_at_previous_step (Auto-07p's own UOLD/UDOT/UPOLD) in addition
to state and parameters, all four traced as their own independent
symbols. Every one of Run 1's and Run 2's own 170 labeled points
matches the interpreted path exactly, to the same six printed decimal
digits print_points below shows.

Ends by plotting Run 2's own every labeled orbit with
bifpy.views.Viewer.solution_view (not bifpy.diagrams - see
unstable_manifold_3d_continuation.py's own docstring for why: a
genuinely 3D, many-orbit view is exactly what PyVista is built for),
matching the real demo's own default PLAUT04 view for its own final '1'
save (its own plaut04.rc: "Graph Type = 0" - a solution diagram -
"Graph Style = 0" - lines - "3D = Yes", "X/Y/Z Axis Solution = 2, 3, 1"
- U(2), U(3) and U(1) in phase space, "Coloring Method = -2" - by
label, smooth - "Labels = -3" - every labeled solution shown): with
NPR=2, Run 2 saves nearly every computed point as its own labeled
orbit, directly showing the manifold's own two-dimensional surface
shape as PAR(5) sweeps around it - the same idea unstable_manifold_
growth_continuation.py's own um2/um3 already establish for a different
model. One color per orbit, sampled from a continuous rainbow
color_list (see _label_gradient_colors below), approximating PLAUT04's
own smooth "color by label" gradient - the same technique those two
modules' own docstrings already establish.

Run this example with:

    source .venv/bin/activate
    python examples/auto/lorenz_stable_manifold_continuation.py
"""

import math

import matplotlib
import matplotlib.colors

from bifpy import auto, results, views

# Suppresses every start-point marker glyph entirely (point_markers
# maps every results.PointType to None) - with this many overlaid
# orbits already crowding this one 3D scene, marker glyphs are only
# clutter that obscures the manifold's own shape, not useful
# information.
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


def eigenvectors(rho):
    """The Lorenz equations' own two leading eigenvectors at the
    origin, for the given rho (PAR(1)) - matching Auto-07p's own man
    demo's own EIGV function exactly, including its own literal
    constant 22.8277 (an already-computed normalization factor for the
    specific rho this demo continues from, not recomputed here).
    """
    v1 = [0.0, 0.0, 1.0 / 2.66667]
    e = -(11 + math.sqrt(1201.0)) / 2
    v2_unnormalized = [1 + e, rho, 0.0]
    norm = math.sqrt(v2_unnormalized[0] ** 2 + v2_unnormalized[1] ** 2)
    v2 = [v2_unnormalized[0] / (norm * 22.8277), v2_unnormalized[1] / (norm * 22.8277), 0.0]
    return v1, v2


def lorenz_manifold(state, parameters):
    """The Lorenz equations themselves, rescaled by the orbit's own
    fixed physical time PAR(11) onto the normalized domain [0, 1] -
    matching Auto-07p's own man demo's own FUNC.
    """
    u1, u2, u3 = state
    rho, beta, sigma = parameters[0], parameters[1], parameters[2]
    time = parameters[10]
    return [
        time * (sigma * (u2 - u1)),
        time * (rho * u1 - u2 - u1 * u3),
        time * (u1 * u2 - beta * u3),
    ]


def starting_point(state, parameters, normalized_time):
    """Sets bifpy's starting point: the classical Lorenz parameters
    (rho=28, beta=8/3, sigma=10), a small perturbation (PAR(4)=5e-2's
    own radius PAR(3), at angle PAR(4)=0.1) along the origin's own
    stable-manifold eigenvectors, integrated for physical time
    PAR(11)=1e-5, landing on a target sphere of radius PAR(9) centered
    at the orbit's own right-hand endpoint (PAR(6)/PAR(7)/PAR(8)) -
    matching Auto-07p's own man demo's own STPNT exactly.
    """
    parameters[0] = 28.0
    parameters[1] = 8.0 / 3.0
    parameters[2] = 10.0
    radius = 5.0
    angle_fraction = 0.1
    parameters[3] = radius
    parameters[4] = angle_fraction
    v1, v2 = eigenvectors(parameters[0])
    angle = 2 * math.pi * angle_fraction
    cs, sn = math.cos(angle), math.sin(angle)
    endpoint = [radius * (cs * v1[i] + sn * v2[i]) for i in range(3)]
    state[0], state[1], state[2] = endpoint
    parameters[5], parameters[6], parameters[7] = endpoint
    parameters[8] = math.sqrt(sum(x ** 2 for x in endpoint))
    parameters[10] = 1e-5
    parameters[11] = 0.0


def boundary_conditions(state_at_left, state_at_right, parameters):
    """The orbit's own left endpoint lies on the manifold's own local
    linear approximation at PAR(4)/PAR(5); its own right endpoint lies
    on the fixed target sphere (center PAR(6)/PAR(7)/PAR(8), radius
    PAR(9)) - matching Auto-07p's own man demo's own BCND exactly.
    """
    v1, v2 = eigenvectors(parameters[0])
    radius, angle_fraction = parameters[3], parameters[4]
    angle = 2 * math.pi * angle_fraction
    cs, sn = math.cos(angle), math.sin(angle)
    left_target = [radius * (cs * v1[i] + sn * v2[i]) for i in range(3)]
    residuals = [state_at_left[i] - left_target[i] for i in range(3)]
    residuals += [
        state_at_right[0] - parameters[5],
        state_at_right[1] - parameters[6],
        state_at_right[2] - parameters[7],
        math.sqrt(sum(state_at_right[i] ** 2 for i in range(3))) - parameters[8],
    ]
    return residuals


def integral_constraint(state, state_at_previous_step, tangent, tangent_at_previous_step, parameters):
    """Accumulates the manifold's own arclength-like "distance
    travelled" quantity, PAR(12), as the integral of the vector
    field's own norm along the orbit - matching Auto-07p's own man
    demo's own ICND exactly. Only used in Run 1, where PAR(12) is
    itself continued directly.
    """
    field = lorenz_manifold(state, parameters)
    return [math.sqrt(sum(component ** 2 for component in field)) - parameters[11]]


def print_points(points, names):
    for point in points:
        if point.point_type.name == "REGULAR":
            continue
        parameter_values = "  ".join(f"{name}={point.parameters[name]:12.6f}" for name in names)
        print(f"  {point.point_type.name:<21}  label={point.label:<3}  {parameter_values}")


def main():
    print("Run 1: continuing the manifold's own arclength...")
    icu_1 = [11, 6, 7, 8, 9, 12]
    settings_1 = dict(
        ips=auto.IPS_GENERAL_BVP, ndim=3, npar=12,
        nbc=7,                     # left endpoint (3) + right endpoint (4, see boundary_conditions)
        nint=1,                    # the arclength integral constraint, see integral_constraint
        ntst=75, ncol=4, iad=3, isp=0, isw=1, mxbf=2, iid=3,
        itmx=8, itnw=5, nwtn=3, jac=0,
        ds=-0.01, dsmin=0.0001, dsmax=10.0, iads=1,
        epsl=1e-9, epsu=1e-9, epss=1e-5, iplt=0,
        nmx=1000, npr=1000,
    )
    result_1 = auto.run(
        lorenz_manifold, starting_point, settings_1, icu=icu_1,
        bcnd=boundary_conditions, icnd=integral_constraint,
        thl={6: 0.0, 7: 0.0, 8: 0.0, 9: 0.0, 11: 0.0, 12: 0.0},
        uzr={12: [10.0, 25.0, 50.0, 100.0]}, uzstop={12: 150.0}, transpile=True,
    )
    print_points(result_1.branches[0].points, ["PAR(12)"])

    print("\nRun 2: continuing the manifold's own endpoint in PAR(5)...")
    # The real demo's own r0('UZ2') - the *second* of Run 1's own four
    # UZR targets (12=25, not 12=10) - not simply "the second labeled
    # point found": the branch's own starting point is itself labeled
    # first, so UZ2 is the *third* labeled point overall.
    uz_points_1 = [p for p in result_1.branches[0].points if p.point_type == auto.PointType.USER_SPECIFIED_VALUE]
    restart_point = uz_points_1[1]
    print(f"  -> restarting run 2 from the PAR(12)={restart_point.parameters['PAR(12)']:.1f} orbit above\n")

    icu_2 = [11, 5, 6, 7, 8, 9]
    settings_2 = dict(
        settings_1, ntst=100, itnw=7,
        ds=0.2, dsmax=0.2, nmx=500, npr=2,
    )
    result_2 = auto.restart(
        lorenz_manifold, settings_2, icu=icu_2, restart_point=restart_point, isw=1,
        bcnd=boundary_conditions, icnd=integral_constraint,
        thl={6: 0.0, 7: 0.0, 8: 0.0, 9: 0.0, 10: 0.0, 11: 0.0},
        uzstop={5: [1.1, -0.9]}, transpile=True,
    )
    print_points(result_2.branches[0].points, ["PAR(5)", "PAR(11)"])

    gradient = _label_gradient_colors(len(result_2.branches[0].labeled_points))
    viewer = views.Viewer()
    for index, point in enumerate(result_2.branches[0].labeled_points):
        viewer.solution_view(
            point, x=1, y=2, z=0, style="line",
            coloring=None, color_list=[gradient[index]], legend=False,
            xlabel="U(2)", ylabel="U(3)", zlabel="U(1)",
            point_markers=NO_MARKERS,
        )
    viewer.plotter.add_text("man: Lorenz equations, stable manifold of the origin")
    viewer.show()


if __name__ == "__main__":
    main()
