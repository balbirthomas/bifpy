"""Continuing the spatially-extended Brusselator's own uniform steady
state to find four Hopf bifurcations, branch-switching onto the
periodic orbits bifurcating from the first of them, then continuing a
secondary periodic-orbit family from a branch point found along that
first family - with bifpy's Auto Python API (bifpy.auto).

Direct port of Auto-07p's own "brf" demo (see examples/auto/README.md
for the full demo correspondence table) - same model, parameters, and
settings as the real demo's own brf.f90/c.brf/c.brf.1-3.

The model, boundary conditions, and overall three-run structure are
*exactly* the same as `brusselator_chebyshev_collocation_continuation.py`'s
own "brc" demo (see that module's own docstring for the reaction/PDE
itself) - "brf" differs only in how the spatial second derivative is
discretized: not a global spectral (Chebyshev-like) collocation, but a
compact fourth-order finite-difference (Numerov-style) scheme on
`nn = NDIM/2` equally-spaced interior points.

**The compact difference operators.** On a uniform grid with spacing
`h = 1/nx` (`nx = nn + 1`), the ordinary (second-order accurate)
three-point second-derivative stencil is:

    d2[i, i-1] = nx^2,  d2[i, i] = -2*nx^2,  d2[i, i+1] = nx^2

The classical Numerov trick raises this to fourth-order accuracy by
relating it not to `u''` directly, but to a *smoothed* average of
`u''` over three neighbouring points:

    d0[i, i-1] = 1/12,  d0[i, i] = 10/12,  d0[i, i+1] = 1/12
    d0 @ u'' ≈ d2 @ u  (to fourth order)

so `u'' ≈ (d0^-1 @ d2) @ u` - the real demo's own `DD`. Because this
same smoothing relates the *reaction* term to its own contribution at
neighbouring points too (the compact scheme's own real benefit: it
raises the whole reaction-diffusion right-hand side to fourth order,
not just the diffusion term in isolation), the boundary correction
(`V` below) smooths in the reaction term evaluated at the domain's own
two fixed ends alongside the ordinary Dirichlet contribution - this is
why, unlike `brc`'s own clean, freestanding differentiation matrix,
`DD`/`DI` cannot be checked against exact polynomial second derivatives
in isolation (a lesson from that port's own docstring, worth restating
here since it would be easy to reach for the same test and be
confused by the result): the compact scheme's own fourth-order
accuracy is a property of the *combined* reaction-diffusion formula
below, not of any standalone differentiation matrix. Verified instead
by computing the model's own linearized eigenvalues directly (the
same technique `brc`'s own port used to catch a genuine bug, applied
here from the start rather than as a last resort) - each of the real
demo's own four reported Hopf locations lands almost exactly on an
eigenvalue crossing the imaginary axis - and then against the real
installed Auto-07p package's own output: matches to 6+ significant
figures throughout all three runs, including every Hopf/branch/torus
point found.

Ends by plotting all three runs together with bifpy.diagrams.bifurcation_diagram
(rl, PAR(5), against the L2-norm solution measure), colored by
stability (coloring="stability" - STABLE_COLOR/UNSTABLE_COLOR
approximate PLAUT04's own blue/red, confirmed directly against its own
manual) - brf ships no plaut04.rc of its own (like brc above), but
this is still PLAUT04's own real default view for this demo, the same
2D bifurcation-diagram convention every plaut04.rc-equipped demo
visualized so far already uses. All three runs share PAR(5) as their
own first continued parameter, matching the real demo's own
save(r1+r2+r3, pgm) - one combined view, not one per run, so no
per-run color distinction either, matching PLAUT04's own default.

Run this example with:

    source .venv/bin/activate
    python examples/auto/brusselator_fourth_order_finite_difference_continuation.py
"""

import matplotlib.pyplot as plt
import numpy

from bifpy import auto, diagrams

SPECIES_COUNT = 2
INTERIOR_POINT_COUNT = 5  # nn = NDIM/SPECIES_COUNT for NDIM=10

# PLAUT04's own default stable/unstable colors (confirmed directly
# against Auto-07p's own manual: "blue is stable, and red is unstable")
# - not pixel-identical to its own literal (0,0,1)/(1,0,0), but the
# same blue/red families.
STABLE_COLOR = "#012169"
UNSTABLE_COLOR = "#C8102E"
INTERVAL_COUNT = INTERIOR_POINT_COUNT + 1  # nx


def compact_fourth_order_operators(interior_point_count):
    """Builds the real demo's own `GENCF`/`DI`/`DD` matrices (see the
    module's own docstring for the derivation): `DI` is the inverse of
    the compact scheme's own smoothing matrix `D0`, and `DD = DI @ D2`
    is the interior second-derivative operator itself. Both are fixed,
    `(nn, nn)` matrices, depending only on `nn` (`INTERIOR_POINT_COUNT`,
    fixed for this whole demo) - computed once here as an ordinary
    module-level constant, the same way `brc`'s own differentiation
    matrix is (see that module's own docstring for why the real
    demo's own `PVLS`/`ifrst` guard is not needed at all in bifpy).
    """
    nn = interior_point_count
    nx = nn + 1
    d0 = numpy.zeros((nn, nn))
    d2 = numpy.zeros((nn, nn))
    for i in range(nn):
        d0[i, i] = 10.0 / 12.0
        d2[i, i] = -2 * nx ** 2
    for i in range(nn - 1):
        d0[i + 1, i] = 1.0 / 12.0
        d0[i, i + 1] = 1.0 / 12.0
        d2[i + 1, i] = nx ** 2
        d2[i, i + 1] = nx ** 2
    di = numpy.linalg.inv(d0)
    dd = di @ d2
    return di, dd


DI, DD = compact_fourth_order_operators(INTERIOR_POINT_COUNT)


def brusselator_reaction(x, y, a, b):
    return x ** 2 * y - (b + 1) * x + a, -x ** 2 * y + b * x


def spatially_extended_brusselator(state, parameters):
    """Matches `brf.f90`'s own `FUNC` (by way of `FF`/`SETDC`/`SETBC`):
    `state` holds `x` at all `INTERIOR_POINT_COUNT` interior points
    first, then `y` at all of them (Fortran's own column-major
    `U(nn, 2)` storage - the first index, spatial point, varies
    fastest, the same convention `brc`'s own port already
    establishes). The domain's own two ends are pinned to the
    reaction's own uniform steady state (`a`, `b/a`) throughout, folded
    into the compact scheme's own boundary correction `V` (see the
    module's own docstring) rather than appearing as free state.
    """
    nn = INTERIOR_POINT_COUNT
    nx = INTERVAL_COUNT
    x = state[:nn]
    y = state[nn:]
    a, b, diffusion_x, diffusion_y, domain_length = parameters[:5]
    dc_x = diffusion_x / domain_length ** 2
    dc_y = diffusion_y / domain_length ** 2
    # Both ends are pinned to the same uniform value in this demo (SETBC sets
    # U0 = U1 = (a, b/a)), so u0_x == u1_x and u0_y == u1_y below - kept as
    # separate names anyway, matching brf.f90's own U0/U1/F0/F1 exactly.
    u0_x = u1_x = a
    u0_y = u1_y = b / a
    f0_x, f0_y = brusselator_reaction(u0_x, u0_y, a, b)
    f1_x, f1_y = brusselator_reaction(u1_x, u1_y, a, b)

    boundary_correction_x = [
        DI[i, 0] * (dc_x * nx ** 2 * u0_x + f0_x / 12)
        + DI[i, nn - 1] * (dc_x * nx ** 2 * u1_x + f1_x / 12)
        for i in range(nn)
    ]
    boundary_correction_y = [
        DI[i, 0] * (dc_y * nx ** 2 * u0_y + f0_y / 12)
        + DI[i, nn - 1] * (dc_y * nx ** 2 * u1_y + f1_y / 12)
        for i in range(nn)
    ]

    diffusion_term_x = DD @ numpy.array(x)
    diffusion_term_y = DD @ numpy.array(y)

    field_x = []
    field_y = []
    for i in range(nn):
        reaction_x, reaction_y = brusselator_reaction(x[i], y[i], a, b)
        field_x.append(boundary_correction_x[i] + reaction_x + dc_x * diffusion_term_x[i])
        field_y.append(boundary_correction_y[i] + reaction_y + dc_y * diffusion_term_y[i])
    return field_x + field_y


def uniform_starting_point(state, parameters, normalized_time):
    """Matches `brf.f90`'s own `STPNT` (identical to `brc.f90`'s own -
    see that module's own `uniform_starting_point` docstring)."""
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
        ndim=SPECIES_COUNT * INTERIOR_POINT_COUNT, npar=5,
        ntst=10, ncol=4, iad=3,
        ilp=0, isp=2, mxbf=10,
        iads=1,
        itmx=8, itnw=5, nwtn=3, jac=0,
        ds=0.01, dsmin=0.002, dsmax=0.1,
        epsu=1e-7, epss=1e-4,
        iid=2, iplt=0,
    )


def continue_uniform_steady_state():
    """`brf : first run : stationary solutions` - the real demo's own
    `r1 = run(e=pgm,c=pgm)`: continues the reaction's own exact uniform
    steady state in the domain length `rl` (`PAR(5)`), crossing four
    Hopf bifurcations before a `UZR` stop at `rl = 2.05`.
    """
    settings = dict(_base_settings(), ips=auto.IPS_EQUILIBRIUM, epsl=1e-7, nmx=100, npr=200)
    return auto.run(
        spatially_extended_brusselator, uniform_starting_point, settings,
        icu=[5], uzstop={5: 2.05},
    )


def continue_first_hopf_family(hopf_point):
    """`brf : second run : periodic solutions` - the real demo's own
    `r2 = run(r1("HB1"),IPS=2,ICP=[5,11],NMX=120,EPSL=1e-08)`: an
    ordinary Hopf-to-periodic-orbit branch switch from the first Hopf
    bifurcation found above. Needs `thl={auto.PERIOD_INDEX: 0.0}`
    threaded through (the real demo's own `c.brf`/`c.brf.2`/`c.brf.3`
    all set this) - the same subtlety `predator_prey_chain_hopf_continuation.py`'s
    own docstring already documents: omitting it still matches the
    first computed point but silently diverges a few steps later.
    """
    settings = dict(_base_settings(), ips=auto.IPS_PERIODIC_ORBIT, epsl=1e-8, nmx=120, npr=200)
    return auto.restart(
        spatially_extended_brusselator, settings,
        icu=[5, auto.PERIOD_INDEX],
        restart_point=hopf_point, isw=auto.ISW_HOPF_TO_PERIODIC_ORBIT, uzstop={5: 2.05},
        thl={auto.PERIOD_INDEX: 0.0},
    )


def continue_secondary_periodic_family(branch_point):
    """`brf : third run : secondary periodic solutions` - the real
    demo's own `r3 = run(r2("BP1"),ISW=-1,NMX=100,EPSL=1e-07)`: an
    ordinary branch-point-to-periodic-orbit-locus switch from the
    first branch point found along the first Hopf family.
    """
    settings = dict(_base_settings(), ips=auto.IPS_PERIODIC_ORBIT, epsl=1e-7, nmx=100, npr=200)
    return auto.restart(
        spatially_extended_brusselator, settings,
        icu=[5, auto.PERIOD_INDEX],
        restart_point=branch_point, isw=-1, uzstop={5: 2.05},
        thl={auto.PERIOD_INDEX: 0.0},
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
    ax.set_title("brf: Brusselator, fourth-order finite difference")
    plt.show()


if __name__ == "__main__":
    main()
