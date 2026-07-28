"""Finding the libration points of the circular restricted three-body
problem (CR3BP), then branch-switching onto its own Lagrange, Vertical
and Halo periodic-orbit families - the first three stages of
Auto-07p's own "r3b" demo, with bifpy's Auto Python API (bifpy.auto).

THIS FILE IS A WORK IN PROGRESS, PORTING ONE STAGE AT A TIME. r3b is by
far the largest demo Auto-07p ships (see examples/auto/README.md for
the full picture): a top-level script (r3b.auto) that finds libration
points, then continues two families of periodic orbits from them
(Lagrange, "L1", and Vertical, "V1"), then branch-switches from L1 onto
a third (Halo, "H1") - followed by ten further, independent scripts
that continue specific orbits from those three families even further,
plus stable/unstable invariant-manifold computations of them via a
second model file (man.f90). Given this scale, the user has asked for
r3b to be ported in explicit, separately-reviewed stages rather than
all at once. This file will grow, stage by stage, to eventually cover
the whole thing - see the module's own "Staged plan" section below for
what is done and what remains.

**Stage 1**: `compute_libration_points`, the real demo's own Run 1
(`r1 = run('r3b', UZR={'mu': mu})`). The model is the CR3BP's own
equations of motion in the rotating frame, x''=2y'+x-(1-mu)(x+mu)/dE^3
-mu(x-1+mu)/dM^3 (and the analogous y''/z'' equations - dE/dM the
distances to the two primaries), continued as an equilibrium (a
"libration point") in the mass ratio mu (PAR(2)). Auto-07p's own
`MXBF` mechanism (the same negative-sign "trace each bifurcating
branch, one direction only" convention `enzyme_two_cell_branch_switching.py`
and `chuas_circuit_hopf_continuation.py` already establish, here
`MXBF=-3`) automatically follows three further branch points crossed
while continuing mu from 0 towards 1.1, discovering the CR3BP's own
different libration-point families (symmetric copies of L1-L5) along
the way - the real demo's own single `UZR={'mu': mu}` continuation
therefore produces four separate branches, not one, matching Auto-07p's
own real terminal output exactly.

A PVLS callback (`equilibrium_and_orbit_diagnostics`, matching this
model's own real PVLS in r3b.f90/man.f90 - shared, unusually, between
every stage of this whole demo, since it also drives the periodic-
orbit-family stages) tracks, at every computed point, which of the
equilibrium's own eigenvalue pairs are purely imaginary (each one a
candidate Hopf frequency, since a libration point's own bifurcating
periodic-orbit families - Lagrange and Vertical - come from two
different such pairs existing *simultaneously* at the same
equilibrium) via `extras.getp("EIG", ...)` - Auto-07p's own real
eigenvalue-diagnostic access, not a Python reimplementation. It stores
up to three candidate periods in PAR(5)/PAR(6)/PAR(7) (`ev1`/`ev2`/
`ev3`) purely for tracking/display - included in `icu` the same
"PVLS-derived diagnostic value, not a real degree of freedom" way
`self_coupled_fitzhugh_nagumo_slow_manifold_continuation.py`'s own
`va1`/`ha1` already establish (confirmed directly: the real installed
Auto-07p's own printed "Active continuation parameters" line lists
only `mu`, not `ev1`/`ev2`/`ev3`, for this run).

**Stage 2**: `continue_lagrange_family`/`continue_vertical_family`, the
real demo's own `L1=run(r1('UZ7'),c='r3b.L1')` and
`run(r1('UZ7'),e='r3b',c='r3b.V1')`. Both restart from the same
libration point (`r1('UZ7')`, a genuine codimension-2 double-Hopf
degeneracy - see `bifpy.auto.restart`'s own `ty` argument, added
specifically to unblock this stage), branch-switching onto the two
different periodic-orbit families its own two simultaneous eigenvalue
pairs give rise to (`ty='HB5'` for Lagrange, `ty='HB6'` for Vertical -
`ev1`'s and `ev2`'s own periods respectively). `lambda` (PAR(1), fixed
at 0 throughout stage 1) becomes a genuine free parameter here, an
artificial damping term whose own growth is what actually drives `E`
(the system's own energy) away from its stage-1 value.

Reusing `equilibrium_and_orbit_diagnostics` for these periodic-orbit
restarts surfaced a genuine, worth-knowing subtlety in bifpy's own
`pvls` mechanism (not a defect - already correctly documented, just
easy to miss when writing a callback meant to serve more than one
problem type): for `IPS_PERIODIC_ORBIT` (and every other mesh-based
problem type - see `bifpy.auto._worker._MESH_BASED_IPS`'s own
docstring), `state` is the orbit's *entire* mesh
(`(mesh_point_count, ndim)`), not a single point's own `ndim` values,
the shape `IPS_EQUILIBRIUM` (stage 1's own problem type) passes
instead - a callback meant to serve both (matching the real demo's own
single, shared Fortran `PVLS` routine, called once per mesh point
internally by Auto-07p itself) needs to pick a specific row
(`state[0]`, normalized time 0) rather than reading `state[0:6]` as if
they were six separate scalar components.

**Stage 3**: `continue_halo_family`, the real demo's own
`run(L1('BP1'),c='r3b.H1')` - an *ordinary* branch-point-to-periodic-
orbit-locus switch (`isw=-1` at a genuine `BRANCH_POINT`, the first one
found along the Lagrange family above) rather than another Hopf-type
restart, the same well-established technique
`enzyme_hopf_fold_locus_isola_continuation.py`/
`plant_growth_branch_point_locus_continuation.py` already use for other
problem types - no `ty=` needed here at all (unlike stage 2, since
there is no coincident-eigenvalue ambiguity to resolve at an ordinary
branch point).

Every value below matches the real installed Auto-07p (the auto-07p
Debian package) running r3b.auto's own first three stages unmodified,
to full precision (period and `E` matching to 10 significant figures
throughout; `x`/`y`/`z`/`fm` to 8-9; `lambda`, always near-zero here,
to 5-6 - the same near-machine-precision sensitivity already
documented for other ports in this directory).

**Staged plan for the rest of r3b** (read directly from the reference
clone's own demos/r3b/README and every one of its own eleven `.auto`
scripts before starting each stage, not assumed from this note alone -
this is this session's own best understanding, subject to revision):

1. DONE (this file, stage 1): libration points (Run 1 above).
2. DONE (this file, stage 2): the Lagrange family L1
   (`continue_lagrange_family`) and Vertical family V1
   (`continue_vertical_family`) - both restart from the *same*
   labelled equilibrium point (`r1('UZ7')`, the libration point at
   mu=0.063), each a genuine Hopf-to-periodic-orbit branch switch
   (`bifpy.auto.ISW_HOPF_TO_PERIODIC_ORBIT`), but this specific
   equilibrium is a genuine *simultaneous double-Hopf* point (two
   purely-imaginary eigenvalue pairs at once, periods ~2.469 and
   ~2.530 - exactly `ev1`/`ev2` above) - real Auto-07p needs to be told
   which of the two to branch-switch onto, via each run's own
   constants file setting `TY` (`c.r3b.L1` uses `TY='HB5'`, `c.r3b.V1`
   uses `TY='HB6'`, both restarting from the identical point). A first
   investigation this session could not reproduce this through
   bifpy.auto's existing restart() mechanism at all (every attempt
   diverged within one or two points) - traced afterwards to two
   missing pieces working together, not one: `TY` is a real, if
   obscure, documented Auto-07p AUTO-constant (the manual's own
   `doc/auto.tex`, section `TY`, literally cites `r3b` as its own
   worked example) that both declares a restart point's own type (from
   a two-letter prefix, "HB", overriding whatever it was natively
   labeled - here, a plain UZ point) *and* copies a chosen `PAR(*)`
   value into the period slot (the trailing digit) - `bifpy.auto.restart`
   now has a `ty=` argument for exactly this (see its own docstring).
   Implementing the actual runs then surfaced a second, separate issue
   (see the module's own docstring above): `equilibrium_and_orbit_diagnostics`,
   shared from stage 1, needed a small fix to correctly read `state`
   as a whole mesh rather than a single point for this problem type.
   Once both pieces were in place, both families matched the real
   installed Auto-07p to full precision throughout (not just their own
   first point).
3. DONE (this file, stage 3): the Halo family H1
   (`continue_halo_family`, `run(L1('BP1'), c='r3b.H1')`) - an ordinary
   branch-point-to-periodic-orbit-locus switch from L1's own first
   branch point, the same well-established technique
   `enzyme_hopf_fold_locus_isola_continuation.py`/
   `plant_growth_branch_point_locus_continuation.py` already use for
   other problem types. Needed no `ty=` (only a Hopf-type restart needs
   it) and no new bifpy code change - matches the real demo to full
   precision throughout, on the first attempt.
4. NOT YET INVESTIGATED: `H1a`+`H1aX` (halo-family unstable-manifold
   computation via a second model, `man.f90`, plus additional
   heteroclinic-connection-detection runs), `H1b`+`H1bX` (likewise, a
   different halo orbit, one extra run), `H1c` (likewise, no extra
   run), `L1a`+`L1aX` (the Lagrange family's own manifold), `V1a` and
   `V1b`+`V1bX` (the Vertical family's own manifold, two different
   orbits) - each of these follows the same overall pattern (per the
   reference clone's own README): extract a specific labelled orbit
   and its own critical Floquet eigenfunction (`ext.py`/`flq`/`data.py`
   in the reference clone), then a multi-run `man.f90` continuation
   that grows the corresponding invariant manifold in time. All six
   are individually roughly `fnc`-or-smaller sized (a handful of runs
   each) and were not investigated in any depth this session - a
   reasonable guess for splitting them into further stages once (2)
   is resolved, to be confirmed by actually reading each script first.

Run this example with:

    source .venv/bin/activate
    python examples/auto/restricted_three_body_libration_points_and_orbit_families.py
"""

import math

from bifpy import auto, results

PARNAMES = {1: "lambda", 2: "mu", 3: "E", 4: "fm", 5: "ev1", 6: "ev2", 7: "ev3", 16: "y"}
UNAMES = {1: "x", 2: "y", 3: "z", 4: "xp", 5: "yp", 6: "zp"}


def restricted_three_body_equations(state, parameters):
    """The CR3BP's own equations of motion in the rotating frame (a
    small body's own position/velocity relative to two much larger
    primaries of mass ratio mu, PAR(2)), with an artificial linear
    damping term lambda*velocity (PAR(1)) added throughout - fixed at
    0 for this stage's own equilibrium continuation, but freed later
    (as a homotopy parameter) once orbit families are continued
    directly - matching Auto-07p's own r3b demo's own FUNC exactly.
    """
    x, y, z, xp, yp, zp = state
    lam, mu = parameters[0], parameters[1]
    distance_to_primary = math.sqrt((x + mu) ** 2 + y ** 2 + z ** 2)
    distance_to_secondary = math.sqrt((x - 1 + mu) ** 2 + y ** 2 + z ** 2)
    primary_mass_fraction = 1 - mu
    inverse_cubed_primary = 1 / distance_to_primary ** 3
    inverse_cubed_secondary = 1 / distance_to_secondary ** 3
    return [
        xp,
        yp,
        zp,
        2 * yp + x
        - primary_mass_fraction * inverse_cubed_primary * (x + mu)
        - mu * inverse_cubed_secondary * (x - 1 + mu)
        + lam * xp,
        -2 * xp + y
        - primary_mass_fraction * inverse_cubed_primary * y
        - mu * inverse_cubed_secondary * y
        + lam * yp,
        -primary_mass_fraction * inverse_cubed_primary * z
        - mu * inverse_cubed_secondary * z
        + lam * zp,
    ]


def libration_point_starting_point(state, parameters, normalized_time):
    """Sets bifpy's starting point: no damping (lambda=0), mu=0 (the
    degenerate limit where the secondary has no mass at all, so the
    rotating frame's own origin-centred unit circle of equilibria is
    exact), at a specific point on that circle - matching Auto-07p's
    own r3b demo's own STPNT exactly (every literal here already has
    an explicit D0 suffix in the real Fortran source, so none need
    the float32-rounding trick this project's own examples sometimes
    use elsewhere - see examples/auto/README.md's own note on that).
    """
    parameters[0] = 0.0
    parameters[1] = 0.0
    state[0] = 0.14107
    state[1] = 0.99
    state[2] = 0.0
    state[3] = 0.0
    state[4] = 0.0
    state[5] = 0.0


def equilibrium_and_orbit_diagnostics(state, parameters, extras):
    """Tracks the system's own energy (PAR(3)), the largest-magnitude
    real Floquet multiplier/eigenvalue (PAR(4), `fm`) and up to three
    candidate Hopf/Floquet periods (PAR(5)-PAR(7), `ev1`-`ev3`) at
    every computed point, via `extras.getp("EIG", ...)` - Auto-07p's
    own real eigenvalue-diagnostic access (shared by every stage of
    this whole demo: an equilibrium's own eigenvalues for this stage,
    Floquet multipliers of a periodic orbit for later stages, exactly
    as GETP('EIG', ...) itself already handles per problem type) -
    matching Auto-07p's own r3b/man demos' own shared PVLS exactly,
    including its own Routh-ratio-based filtering of which purely-
    imaginary pairs are worth recording as candidate periods.
    """
    mu = parameters[1]
    # For a mesh-based problem type (bifpy.auto._worker's own
    # _MESH_BASED_IPS - IPS_PERIODIC_ORBIT is one, once the Lagrange/
    # Vertical families below are restarted onto it), `state` is the
    # *entire* mesh (shape (mesh_point_count, ndim)), not a single
    # point - matching Auto-07p's own AUTOBV, which calls the model's
    # own real PVLS once per mesh point internally, each call
    # overwriting the same PAR slots; by periodicity (U(t=0)=U(t=1)),
    # the point at normalized time 0 gives the same final PAR values
    # real Auto-07p's own last such call would. Using the raw mesh
    # point here (`state[0]`) rather than `extras.getp` for these six
    # components matches the real demo's own PVLS exactly (it reads
    # `U(1:6)` directly, not through GETP either).
    point = state[0] if state.ndim == 2 else state
    x, y, z, xp, yp, zp = point[0], point[1], point[2], point[3], point[4], point[5]
    distance_to_primary = math.sqrt((x + mu) ** 2 + y ** 2 + z ** 2)
    if distance_to_primary == 0:
        return
    distance_to_secondary = math.sqrt((x - 1 + mu) ** 2 + y ** 2 + z ** 2)
    potential_energy = (x ** 2 + y ** 2) / 2 + (1 - mu) / distance_to_primary + mu / distance_to_secondary
    energy = (xp ** 2 + yp ** 2 + zp ** 2) / 2 - potential_energy - mu * (1 - mu) / 2
    parameters[2] = energy
    parameters[15] = y

    # dimension is the state's own dimension (NDIM, always 6 here) for
    # the Floquet-multiplier/candidate-period loops below - matching
    # real Auto-07p's own PVLS ("DO i=1,NDIM"), not the mesh's own
    # point count (`state.shape[-1]` is 6 regardless of whether
    # `state` is a single point or a whole mesh, unlike `len(state)`,
    # which would instead be the mesh's own point count for the latter).
    dimension = state.shape[-1]
    max_real_multiplier = 0.0
    complex_count = 0
    for i in range(1, dimension + 1):
        imaginary_part = extras.getp("EIG", 2 * i)
        if imaginary_part == 0:
            real_part = extras.getp("EIG", 2 * i - 1)
            if abs(real_part) > abs(max_real_multiplier):
                max_real_multiplier = real_part
        else:
            complex_count += 1
    if complex_count == 0:
        max_real_multiplier = 0.0
    elif complex_count == 4:
        max_real_multiplier = 1.0
    parameters[3] = max_real_multiplier

    machine_epsilon = 2.220446049250313e-16
    routh_ratio = 0.5 * (1 - math.sqrt(69) / 9)
    periods = [0.0, 0.0, 0.0]
    found = 0
    for i in range(1, dimension + 1):
        imaginary_part = extras.getp("EIG", 2 * i)
        if imaginary_part > 1e-5:
            real_part = extras.getp("EIG", 2 * i - 1)
            if abs(real_part) < machine_epsilon or mu < routh_ratio or abs(y) < 0.1:
                if found < 3:
                    periods[found] = 2 * math.pi / imaginary_part
                    found += 1
    parameters[4], parameters[5], parameters[6] = periods


def print_labeled_points(points):
    for point in points:
        if point.point_type.name == "REGULAR":
            continue
        mu, e, ev1, ev2, ev3 = (
            point.all_parameters[1], point.all_parameters[2],
            point.all_parameters[4], point.all_parameters[5], point.all_parameters[6],
        )
        print(f"  {point.point_type.name:<15}  label={point.label:<3}  mu={mu:12.8f}  "
              f"x={point.state[0]:10.6f}  y={point.state[1]:10.6f}  z={point.state[2]:10.6f}  "
              f"ev1={ev1:9.6f}  ev2={ev2:9.6f}  ev3={ev3:9.6f}")


def compute_libration_points():
    """Continues the CR3BP's own equilibria (libration points) in mu
    from the mu=0 degenerate limit, letting `mxbf` auto-trace three
    further branches crossed along the way (see the module's own
    docstring) - matching Auto-07p's own r3b demo's own Run 1 exactly.
    Returns the full bifpy.results.ContinuationResult (every branch),
    not just one point, since later stages each restart from a
    different labelled point within it.
    """
    settings = dict(
        ips=auto.IPS_EQUILIBRIUM, ndim=6, npar=16,
        ntst=25, ncol=4, iad=3,     # mesh discretization settings (inert for an equilibrium, kept for settings-fidelity)
        ilp=0,                      # no fold detection - matching the real demo's own settings
        isp=3,                      # detect branch/Hopf points, but suppress some eigenvalue warnings
        mxbf=-3,                    # auto-trace three further branches, one direction only - see the module's own docstring
        iads=1,                     # let Auto-07p adapt its step size automatically
        itmx=8, itnw=5, nwtn=3,     # Auto-07p's own Newton-iteration tuning constants
        jac=0,                      # let Auto-07p compute the equations' Jacobian itself
        epsl=1e-6, epsu=1e-6, epss=1e-4,  # convergence tolerances
        ds=0.0001, dsmin=0.0001, dsmax=0.1,  # allowed range for the (adapted) step size
        iid=2,                      # write regular diagnostic output to fort.9
        iplt=0,                     # report the L2-norm as the solution measure (Auto-07p's own default)
        nmx=2000, npr=2000,         # stop after at most 2000 computed points; print every 2000th (i.e. never, beyond special points)
    )
    result = auto.run(
        restricted_three_body_equations, libration_point_starting_point, settings,
        icu=["mu", "ev1", "ev2", "ev3"], pvls=equilibrium_and_orbit_diagnostics,
        thl={auto.PERIOD_INDEX: 0.0},
        uzr={"mu": 0.063}, uzstop={"y": 0.991, "mu": [-0.1, 1.1]},
        parnames=PARNAMES, unames=UNAMES,
    )
    return result


def _orbit_family_base_settings():
    """Settings shared by both the Lagrange and Vertical families
    below - matching c.r3b.L1/c.r3b.V1 exactly, which differ from each
    other only in `itnw` and their own `uzstop` bound (see each
    function's own call site).
    """
    return dict(
        ips=auto.IPS_PERIODIC_ORBIT, ndim=6, npar=16,
        ntst=50, ncol=4, iad=3,     # mesh discretization settings
        ilp=0,                      # no fold detection - matching the real demo's own settings
        isp=3,                      # detect branch/Hopf points, but suppress some eigenvalue warnings - same as compute_libration_points's own settings
        mxbf=-5,                    # auto-trace five further branches, one direction only, if this locus itself crosses any
        iads=1,                     # let Auto-07p adapt its step size automatically
        itmx=10, nwtn=3,            # Auto-07p's own Newton-iteration tuning constants
        jac=0,                      # let Auto-07p compute the equations' Jacobian itself
        epsl=1e-8, epsu=1e-8, epss=1e-5,  # convergence tolerances
        ds=0.05, dsmin=1e-5, dsmax=0.1,   # allowed range for the (adapted) step size
        iid=2,                      # write regular diagnostic output to fort.9
        iplt=15,                    # report a derived quantity as the solution measure - not used by this port's own printed output
        nmx=200, npr=1,             # stop after at most 200 computed points; print every single one (matching the real demo's own NPR=1)
    )


def continue_lagrange_family(libration_point):
    """Branch-switches from the libration point's own double-Hopf
    degeneracy onto the Lagrange family L1 (`c.r3b.L1`'s own
    `TY='HB5'` - see `bifpy.auto.restart`'s own `ty` argument
    docstring for what this does and why it's needed here: this
    equilibrium has *two* simultaneously purely-imaginary eigenvalue
    pairs at once, periods `ev1`/`ev2` above, and `ty='HB5'` picks
    `ev1`'s own pair specifically) - matching the real demo's own
    `L1=run(r1('UZ7'),c='r3b.L1')` exactly. `lambda` (PAR(1), fixed at
    0 throughout the libration-point stage) becomes a genuine free
    parameter here, alongside the orbit's own period and two further
    diagnostics (`E`, the system's own energy; `fm`, the largest-
    magnitude real eigenvalue - both already tracked by
    `equilibrium_and_orbit_diagnostics`, the same `pvls` callback every
    stage of this demo shares).
    """
    settings = dict(_orbit_family_base_settings(), itnw=5)
    return auto.restart(
        restricted_three_body_equations, settings,
        icu=["lambda", auto.PERIOD_INDEX, "E", "fm"],
        restart_point=libration_point, isw=-1, ty="HB5",
        pvls=equilibrium_and_orbit_diagnostics,
        thl={auto.PERIOD_INDEX: 0.0}, uzstop={"E": -1.14},
        parnames=PARNAMES, unames=UNAMES,
    )


def continue_vertical_family(libration_point):
    """Branch-switches from the same libration point onto the
    Vertical family V1 instead (`c.r3b.V1`'s own `TY='HB6'` - `ev2`'s
    own eigenvalue pair this time) - matching the real demo's own
    `run(r1('UZ7'),e='r3b',c='r3b.V1')` exactly (a fresh restart from
    the same libration point, not a continuation of `continue_lagrange_family`'s
    own result - the real demo's own script restarts from `r1('UZ7')`
    again here, not from `L1`).
    """
    settings = dict(_orbit_family_base_settings(), itnw=7)
    return auto.restart(
        restricted_three_body_equations, settings,
        icu=["lambda", auto.PERIOD_INDEX, "E", "fm"],
        restart_point=libration_point, isw=-1, ty="HB6",
        pvls=equilibrium_and_orbit_diagnostics,
        thl={auto.PERIOD_INDEX: 0.0}, uzstop={"E": 0.23},
        parnames=PARNAMES, unames=UNAMES,
    )


def continue_halo_family(lagrange_result):
    """Branch-switches from the Lagrange family's own *first* branch
    point onto the Halo family H1 - matching the real demo's own
    `run(L1('BP1'),c='r3b.H1')` exactly. Unlike `continue_lagrange_family`/
    `continue_vertical_family` above, this is an *ordinary* branch-
    point-to-periodic-orbit-locus switch (`isw=-1` at a genuine
    `BRANCH_POINT`, not a Hopf point) - the same well-established
    technique `enzyme_hopf_fold_locus_isola_continuation.py`/
    `plant_growth_branch_point_locus_continuation.py` already use for
    other problem types, needing no `ty=` at all (that argument only
    matters for a restart landing on a Hopf-type point - see its own
    docstring).
    """
    first_branch_point = next(
        point for point in lagrange_result.branches[0].points
        if point.point_type.name == "BRANCH_POINT"
    )
    settings = dict(_orbit_family_base_settings(), itnw=5, nmx=137, npr=2)
    return auto.restart(
        restricted_three_body_equations, settings,
        icu=["lambda", auto.PERIOD_INDEX, "E", "fm"],
        restart_point=first_branch_point, isw=-1,
        pvls=equilibrium_and_orbit_diagnostics,
        thl={auto.PERIOD_INDEX: 0.0},
        parnames=PARNAMES, unames=UNAMES,
    )


def print_periodic_orbit_points(points):
    for point in points:
        if point.point_type.name == "REGULAR":
            continue
        lam, period, e, fm = (
            point.all_parameters[0], point.all_parameters[10],
            point.all_parameters[2], point.all_parameters[3],
        )
        print(f"  {point.point_type.name:<15}  label={point.label:<3}  lambda={lam:12.8f}  "
              f"period={period:9.6f}  E={e:10.6f}  fm={fm:10.6f}  "
              f"max(x,y,z)=({point.state[0]:.6f}, {point.state[1]:.6f}, {point.state[2]:.6f})")


def main():
    print("Computing the CR3BP's own libration points (mu sweeping from 0)...")
    result = compute_libration_points()
    for branch in result.branches:
        print(f"\nBranch {branch.branch_number}:")
        print_labeled_points(branch.points)

    all_points = [point for branch in result.branches for point in branch.points]
    seventh_uzr_point = [
        point for point in all_points if point.point_type == results.PointType.USER_SPECIFIED_VALUE
    ][6]
    print(f"\nThe 7th UZR-type point above (label {seventh_uzr_point.label}, "
          f"mu={seventh_uzr_point.all_parameters[1]:.6f}) is the real demo's own r1('UZ7') - "
          "the shared starting point for the Lagrange and Vertical orbit families below.")

    print("\nBranch-switching onto the Lagrange family L1 (ty='HB5')...")
    lagrange_result = continue_lagrange_family(seventh_uzr_point)
    print_periodic_orbit_points(lagrange_result.branches[0].points)

    print("\nBranch-switching onto the Vertical family V1 (ty='HB6')...")
    vertical_result = continue_vertical_family(seventh_uzr_point)
    print_periodic_orbit_points(vertical_result.branches[0].points)

    print("\nBranch-switching onto the Halo family H1 (from L1's own first branch point)...")
    halo_result = continue_halo_family(lagrange_result)
    print_periodic_orbit_points(halo_result.branches[0].points)


if __name__ == "__main__":
    main()
