"""Continuing the spatially-extended Brusselator's own uniform steady
state to find four Hopf bifurcations, branch-switching onto the
periodic orbits bifurcating from the first of them, then continuing a
secondary periodic-orbit family from a branch point found along that
first family - with bifpy's Auto Python API (bifpy.auto).

Direct port of Auto-07p's own "brc" demo (see examples/auto/README.md
for the full demo correspondence table) - same model, parameters, and
settings as the real demo's own brc.f90/c.brc/c.brc.1-3.

The model is the Brusselator reaction (a classic autocatalytic chemical
oscillator, x_t = a - (b+1)*x + x^2*y, y_t = b*x - x^2*y as a plain,
non-spatial ODE - undergoing a Hopf bifurcation as b increases past
a^2+1), now spatially extended over a 1D domain of length `rl` with
diffusion:

    x_t = a - (b+1)*x + x^2*y + Dx*x_ll
    y_t = b*x - x^2*y + Dy*y_ll

(subscript `t` for the time derivative, `ll` for the second spatial
derivative), with `x`/`y` held fixed at their own uniform value at both
ends of the domain. This is the *same reaction and PDE* Auto-07p's own
"bru" demo already uses (ported as
brusselator_pde_time_evolution_continuation.py) - but "brc" discretizes
it completely differently: not via bifpy's own built-in parabolic-PDE
support (`IPS_PARABOLIC_*`, a finite-difference-in-space/collocation-
in-time scheme), but by hand, as an *ordinary* equilibrium/periodic-
orbit continuation (`IPS=1`/`IPS=2`) over a state vector of `x`/`y`
values at a small number of fixed spatial points, with the spatial
second derivative computed via a single, fixed linear operator built
once from global polynomial (Chebyshev-like) interpolation - a genuine
spectral method, not finite differences. This is the first example in
this directory built this way; every other reaction-diffusion port so
far (`bru`/`pd1`/`pd2`/`wav`) uses bifpy's own dedicated support
instead.

**The spectral differentiation matrix.** The real demo's own `GENCF`
picks `nn` interior points on `[0, 1]` (`nn = NDIM/2`, so 6 here):

    x[0] = 0
    x[i] = (1 + cos((2*i - 1)*pi / (2*nn))) / 2   for i = 1..nn
    x[nn + 1] = 1

(Chebyshev-like nodes, denser near both ends), then constructs the
unique degree-`(nn+1)` polynomial that equals 1 at one of these `nn+2`
points and 0 at all the others (in turn, for each point - the
Lagrange basis), differentiates each one twice, and evaluates the
result at every *interior* point. The outcome is a fixed `(nn, nn+2)`
matrix `d2`: `d2 @ f` (where `f` is `[f(x[0]), ..., f(x[nn+1])]`, the
function's own values at *every* point, including the two fixed
boundary ones) gives that function's own second derivative at each of
the `nn` interior points. This is built once, from `numpy`'s own
Vandermonde/`solve`, rather than reproducing the real demo's own
Gaussian-elimination routine line by line - both solve the same small,
well-conditioned linear system, and the result is checked directly
below (`_verify_second_derivative_matrix`) against the exact second
derivative of every polynomial degree this matrix can represent (0
through 7 - see that function's own docstring for why *every* degree
needed checking, not just a couple of low ones, to catch a genuine
translation bug this port had along the way).

The real demo's own `PVLS` builds this matrix exactly once per run,
guarded by a `SAVE`d `ifrst` flag (a Fortran idiom for "compute this
fixed table once, the first time you're called, then reuse it") -
`bifpy`'s own `pvls` callback is not needed for this at all, since the
matrix depends only on `nn` (fixed for this whole demo), not on
anything that changes during continuation; computing it once at import
time, as an ordinary module-level constant, has the same effect.

Matches the real demo to 6-7 significant figures throughout all three
runs, including the exact locations of all four Hopf bifurcations
found in Run 1, the branch point and both torus bifurcations found in
Run 2, and both torus bifurcations found in Run 3.

Ends by plotting all three runs together with bifpy.diagrams.bifurcation_diagram
(rl, PAR(5), against the L2-norm solution measure), colored by
stability (coloring="stability" - STABLE_COLOR/UNSTABLE_COLOR
approximate PLAUT04's own blue/red, confirmed directly against its own
manual) - brc ships no plaut04.rc of its own, but this is still
PLAUT04's own real default view for this demo, the same 2D
bifurcation-diagram convention every plaut04.rc-equipped demo
visualized so far already uses (confirmed directly, borrowing another
demo's own plaut04.rc to work around a real segfault in plaut04 itself
given this dataset with no resource file at all - a genuine bug in
Auto-07p's own tool, not something every rc-less demo triggers),
matching the real demo's own save(r1+r2+r3, pgm) - one combined view,
not one per run, so no per-run color distinction either, matching
PLAUT04's own default (which only ever distinguishes stability, not
which run a segment came from).

Run this example with:

    source .venv/bin/activate
    python examples/auto/brusselator_chebyshev_collocation_continuation.py
"""

import matplotlib.pyplot as plt
import numpy

from bifpy import auto, diagrams

SPECIES_COUNT = 2
INTERIOR_POINT_COUNT = 6  # nn = NDIM/SPECIES_COUNT for NDIM=12

# PLAUT04's own default stable/unstable colors (confirmed directly
# against Auto-07p's own manual: "blue is stable, and red is unstable")
# - not pixel-identical to its own literal (0,0,1)/(1,0,0), but the
# same blue/red families.
STABLE_COLOR = "#012169"
UNSTABLE_COLOR = "#C8102E"


def chebyshev_second_derivative_matrix(interior_point_count):
    """Builds the real demo's own `GENCF`/`D2` matrix (see the module's
    own docstring for the derivation): a fixed `(nn, nn+2)` array whose
    own `d2 @ f` gives the second derivative, at every interior node,
    of the polynomial that interpolates `f`'s own values at all
    `nn + 2` nodes (the `nn` interior ones plus the two fixed
    endpoints, 0 and 1). Returns `(nodes, d2)`, `nodes` being all
    `nn + 2` of them (endpoints included, matching `d2`'s own second
    axis).
    """
    nn = interior_point_count
    total_point_count = nn + 2
    nodes = numpy.empty(total_point_count)
    nodes[0] = 0.0
    for i in range(1, nn + 1):
        nodes[i] = (1 + numpy.cos((2 * (i + 1) - 3) * numpy.pi / (2 * nn))) / 2
    nodes[-1] = 1.0

    vandermonde = numpy.vander(nodes, total_point_count, increasing=True)
    lagrange_basis_coefficients = numpy.linalg.inv(vandermonde)

    d2 = numpy.zeros((nn, total_point_count))
    for point_index in range(nn):
        evaluation_point = nodes[point_index + 1]
        for basis_index in range(total_point_count):
            for degree in range(2, total_point_count):
                d2[point_index, basis_index] += (
                    lagrange_basis_coefficients[degree, basis_index]
                    * degree * (degree - 1)
                    * evaluation_point ** (degree - 2)
                )
    return nodes, d2


def _verify_second_derivative_matrix(nodes, d2):
    """Checks every polynomial degree this matrix can represent
    exactly (0 through `len(nodes) - 1`, an 8-point Lagrange
    interpolant's own degree-7 ceiling) - not just a couple of low
    degrees. This is not a redundant, belt-and-suspenders check: an
    earlier version of `chebyshev_second_derivative_matrix` above had
    an off-by-one error (the real demo's own `DO K=2,M-1` is Fortran's
    *inclusive* range syntax, translated here one term short, as
    `range(2, total_point_count - 1)` instead of `range(2,
    total_point_count)`) that degrees 2 and 3 alone did not catch -
    both happened to still come out exactly right, since the missing,
    highest-degree term's own contribution to those two low-degree
    checks was coincidentally negligible at these particular nodes.
    Only checking the matrix's own full representable degree range,
    up to the highest one, caught it.
    """
    for power in range(len(nodes)):
        values_at_all_nodes = nodes ** power
        computed = d2 @ values_at_all_nodes
        expected = numpy.array(
            [power * (power - 1) * x ** (power - 2) if power >= 2 else 0.0 for x in nodes[1:-1]]
        )
        assert numpy.allclose(computed, expected, atol=1e-8), (power, computed, expected)


NODES, SECOND_DERIVATIVE_MATRIX = chebyshev_second_derivative_matrix(INTERIOR_POINT_COUNT)
_verify_second_derivative_matrix(NODES, SECOND_DERIVATIVE_MATRIX)


def brusselator_reaction(x, y, a, b):
    return x ** 2 * y - (b + 1) * x + a, -x ** 2 * y + b * x


def spatially_extended_brusselator(state, parameters):
    """Matches `brc.f90`'s own `FUNC` (by way of `FF`/`SETDC`/`SETBC`):
    `state` holds `x` at all `INTERIOR_POINT_COUNT` interior points
    first, then `y` at all of them (Fortran's own column-major
    `U(nn, 2)` storage - the first index, spatial point, varies
    fastest). The domain's own two ends are pinned to the reaction's
    own uniform steady state (`a`, `b/a`) throughout, not part of the
    free state at all.
    """
    nn = INTERIOR_POINT_COUNT
    x = state[:nn]
    y = state[nn:]
    a, b, diffusion_x, diffusion_y, domain_length = parameters[:5]
    diffusion_coefficient_x = diffusion_x / domain_length ** 2
    diffusion_coefficient_y = diffusion_y / domain_length ** 2
    boundary_x = a
    boundary_y = b / a

    all_x = [boundary_x] + list(x) + [boundary_x]
    all_y = [boundary_y] + list(y) + [boundary_y]
    second_derivative_x = SECOND_DERIVATIVE_MATRIX @ numpy.array(all_x)
    second_derivative_y = SECOND_DERIVATIVE_MATRIX @ numpy.array(all_y)

    field_x = []
    field_y = []
    for i in range(nn):
        reaction_x, reaction_y = brusselator_reaction(x[i], y[i], a, b)
        field_x.append(reaction_x + diffusion_coefficient_x * second_derivative_x[i])
        field_y.append(reaction_y + diffusion_coefficient_y * second_derivative_y[i])
    return field_x + field_y


def uniform_starting_point(state, parameters, normalized_time):
    """Matches `brc.f90`'s own `STPNT`: fixes every one of the model's
    own five parameters, and starts from the reaction's own exact
    uniform steady state at every interior point (`x = a`, `y = b/a`,
    the same values the domain's own two fixed ends already hold).
    """
    a, b, diffusion_x, diffusion_y, domain_length = 2.0, 5.45, 0.008, 0.004, 0.4
    parameters[0] = a
    parameters[1] = b
    parameters[2] = diffusion_x
    parameters[3] = diffusion_y
    parameters[4] = domain_length
    nn = INTERIOR_POINT_COUNT
    state[:nn] = a
    state[nn:] = b / a


def _base_settings():
    return dict(
        ndim=2 * INTERIOR_POINT_COUNT, npar=5,
        ntst=10, ncol=4, iad=3,
        ilp=0, isp=2, mxbf=10,
        iads=1,
        itmx=8, itnw=5, nwtn=3, jac=0,
        ds=0.01, dsmin=0.001, dsmax=0.1,
        epsl=1e-6, epsu=1e-6, epss=1e-4,
        iid=2, iplt=0,
    )


def continue_uniform_steady_state():
    """`brc : first run : stationary solutions` - the real demo's own
    `r1 = run(e=pgm,c=pgm)`: continues the reaction's own exact uniform
    steady state (`x = a`, `y = b/a` everywhere - the diffusion term
    vanishes identically for any spatially uniform state, so this
    branch does not depend on `Dx`/`Dy`/`rl` at all) in the domain
    length `rl` (`PAR(5)`), crossing four Hopf bifurcations before a
    `UZR` stop at `rl = 2`.
    """
    settings = dict(_base_settings(), ips=auto.IPS_EQUILIBRIUM, nmx=100, npr=200)
    return auto.run(
        spatially_extended_brusselator, uniform_starting_point, settings,
        icu=[5], uzstop={5: 2.0},
    )


def continue_first_hopf_family(hopf_point):
    """`brc : second run : periodic solutions` - the real demo's own
    `r2 = run(r1("HB1"),IPS=2,ICP=[5,11])`: an ordinary Hopf-to-
    periodic-orbit branch switch from the *first* Hopf bifurcation
    found above, continuing the same domain length `rl` together with
    the orbit's own period (`PAR(11)`, Auto-07p's own reserved period
    slot).
    """
    settings = dict(_base_settings(), ips=auto.IPS_PERIODIC_ORBIT, nmx=100, npr=200)
    return auto.restart(
        spatially_extended_brusselator, settings,
        icu=[5, auto.PERIOD_INDEX],
        restart_point=hopf_point, isw=auto.ISW_HOPF_TO_PERIODIC_ORBIT, uzstop={5: 2.0},
    )


def continue_secondary_periodic_family(branch_point):
    """`brc : third run : secondary periodic solutions` - the real
    demo's own `r3 = run(r2("BP1"),ISW=-1)`: an ordinary branch-point-
    to-periodic-orbit-locus switch (the same technique
    enzyme_two_cell_branch_switching.py already establishes for an
    equilibrium, here for a periodic orbit instead) from the first
    branch point found along the first Hopf family, tracing a second,
    secondary family of periodic orbits.
    """
    settings = dict(_base_settings(), ips=auto.IPS_PERIODIC_ORBIT, nmx=100, npr=200)
    return auto.restart(
        spatially_extended_brusselator, settings,
        icu=[5, auto.PERIOD_INDEX],
        restart_point=branch_point, isw=-1, uzstop={5: 2.0},
    )


def print_labeled_points(points, extra_fields=()):
    for point in points:
        if point.point_type.name == "REGULAR":
            continue
        extras = "  ".join(f"{name}={value:.6f}" for name, value in extra_fields(point))
        print(f"  {point.point_type.name:<21}  label={point.label:<3}  "
              f"rl={point.all_parameters[4]:10.6f}  {extras}")


def main():
    print("Continuing the Brusselator's own uniform steady state in the domain length...")
    stationary_result = continue_uniform_steady_state()
    print_labeled_points(
        stationary_result.branches[0].points,
        lambda point: [("L2-norm", point.solution_measure)],
    )

    hopf_points = [
        point for point in stationary_result.branches[0].points
        if point.point_type == auto.PointType.HOPF_BIFURCATION
    ]
    first_hopf_point = hopf_points[0]
    print(f"\nBranch-switching onto the periodic orbits bifurcating from the first Hopf point "
          f"(rl={first_hopf_point.all_parameters[4]:.6f})...")
    first_family_result = continue_first_hopf_family(first_hopf_point)
    print_labeled_points(
        first_family_result.branches[0].points,
        lambda point: [("period", point.all_parameters[10])],
    )

    branch_points = [
        point for point in first_family_result.branches[0].points
        if point.point_type == auto.PointType.BRANCH_POINT
    ]
    first_branch_point = branch_points[0]
    print(f"\nContinuing the secondary periodic-orbit family from the first branch point "
          f"(rl={first_branch_point.all_parameters[4]:.6f})...")
    secondary_family_result = continue_secondary_periodic_family(first_branch_point)
    print_labeled_points(
        secondary_family_result.branches[0].points,
        lambda point: [("period", point.all_parameters[10])],
    )

    # brc ships no plaut04.rc of its own; its own real Auto-07p plaut04
    # actually segfaults outright given this dataset with no resource
    # file at all (confirmed directly - a real bug in plaut04 itself
    # for this specific dataset shape, not something every rc-less demo
    # triggers) - borrowing any other demo's own plaut04.rc avoids it,
    # and shows PLAUT04's own real default otherwise: a 2D bifurcation
    # diagram (rl, PAR(5), against the L2-norm solution measure),
    # exactly the same convention every plaut04.rc-equipped demo
    # visualized so far already uses. All three runs share PAR(5) as
    # their own first continued parameter (icu[0] = 5 throughout),
    # matching the real demo's own save(r1+r2+r3, pgm) - a single
    # combined view, not one per run.
    fig, ax = plt.subplots(figsize=(9, 7))
    diagrams.bifurcation_diagram(
        stationary_result, x=0, y="solution_measure", ax=ax,
        coloring="stability", color_list=[STABLE_COLOR, UNSTABLE_COLOR],
    )
    diagrams.bifurcation_diagram(
        first_family_result, x=0, y="solution_measure", ax=ax,
        coloring="stability", color_list=[STABLE_COLOR, UNSTABLE_COLOR], legend=False,
    )
    diagrams.bifurcation_diagram(
        secondary_family_result, x=0, y="solution_measure", ax=ax,
        coloring="stability", color_list=[STABLE_COLOR, UNSTABLE_COLOR], legend=False,
    )
    ax.set_xlabel("rl (domain length)")
    ax.set_ylabel("L2-norm (solution measure)")
    ax.set_title("brc: Brusselator, Chebyshev collocation")
    plt.show()


if __name__ == "__main__":
    main()
