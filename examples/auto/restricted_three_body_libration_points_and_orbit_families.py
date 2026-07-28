"""Finding the libration points of the circular restricted three-body
problem (CR3BP), the first stage of Auto-07p's own "r3b" demo - with
bifpy's Auto Python API (bifpy.auto).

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

**This stage**: `compute_libration_points`, the real demo's own Run 1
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

Every value below matches the real installed Auto-07p (the auto-07p
Debian package) running r3b.auto's own first stage unmodified, digit
for digit.

**Staged plan for the rest of r3b** (read directly from the reference
clone's own demos/r3b/README and every one of its own eleven `.auto`
scripts before starting each stage, not assumed from this note alone -
this is this session's own best understanding, subject to revision):

1. DONE (this file, this stage): libration points (Run 1 above).
2. BLOCKED, investigated at length this session, not solved:
   the Lagrange family L1 and Vertical family V1 - both restart from
   the *same* labelled equilibrium point (`r1('UZ7')`, the libration
   point at mu=0.063), each a genuine Hopf-to-periodic-orbit branch
   switch (`bifpy.auto.ISW_HOPF_TO_PERIODIC_ORBIT`), but this specific
   equilibrium is a genuine *simultaneous double-Hopf* point (two
   purely-imaginary eigenvalue pairs at once, periods ~2.469 and
   ~2.530 - exactly `ev1`/`ev2` above) - real Auto-07p needs to be told
   which of the two to branch-switch onto, via each run's own
   constants file setting `LAB`/`TY` (`c.r3b.L1` uses `TY='HB5'`,
   `c.r3b.V1` uses `TY='HB6', both restarting from the identical
   point). Multiple attempts to reproduce this through bifpy.auto's
   existing, documented restart() mechanism - overriding the restart
   point's own PAR(11) (its stored "Hopf period estimate", see
   bifpy.results.SolutionPoint.all_parameters's own docstring) with
   either PAR(5) or PAR(6)'s own value before restarting, with and
   without every other icu/settings combination this module's own
   author could think of - all diverge within one or two points
   (Auto-07p's own real ABNORMAL_TERMINATION), even though the
   restart point's own state/tangent/parameter data was verified to
   match the real installed Auto-07p's own computed values exactly at
   the source point. A kept fort.9 from one such attempt shows a
   revealing symptom: the very first computed point's own Floquet
   multipliers span from 3.17e-4 to 3.15e3 (multipliers this far from
   1 are not expected for a small-amplitude orbit freshly born from a
   Hopf point) and its own computed tangent direction has a *zero*
   period-component - consistent with a genuinely ill-conditioned
   bordered-system linearization at this exact double-degenerate
   point, not a simple wrong-value mistake. Reading Auto-07p's own
   vendored `auto/src/periodic.f90` (`INITPS`/`STPNPS`) and
   `auto/src/toolboxbv.f90` (`STPNBV1`) directly did not turn up
   anywhere a restart point's own "HBn" sub-index would be read to
   disambiguate between two simultaneous eigenmodes for this specific
   (IPS_EQUILIBRIUM -> IPS_PERIODIC_ORBIT, ISW=1) transition, nor any
   place bifpy's own restart() implementation inspects the restart
   point's own recorded point_type at all (confirmed empirically too:
   a real Auto-07p run *does* start from a flat, zero-amplitude
   profile here, same as bifpy's own naive restart record, ruling out
   "the real CLUI synthesizes a nontrivial starting mesh itself" as
   the explanation) - the actual mechanism real Auto-07p's own
   compiled binary uses to resolve this double-Hopf degeneracy
   remains unidentified. This is squarely a "stop and report, don't
   guess further" situation, not a mechanical porting gap - needs
   either substantially more Fortran-source investigation (most
   likely in `auto/src/equilibrium.f90`'s own Hopf-adjacent code,
   not yet read this session) or a design discussion about whether
   bifpy.auto needs a new mechanism entirely (a way to seed a restart
   with a specific eigenvector, not just a scalar period estimate)
   before this can proceed.
3. BLOCKED BY (2): the Halo family H1 (`run(L1('BP1'), c='r3b.H1')`) -
   an ordinary branch-point-to-periodic-orbit-locus switch from L1's
   own first branch point, the same well-established technique
   `enzyme_hopf_fold_locus_isola_continuation.py`/
   `plant_growth_branch_point_locus_continuation.py` already use for
   other problem types - not independently investigated yet, since it
   needs L1 to exist first.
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
    x, y, z, xp, yp, zp = state[0], state[1], state[2], state[3], state[4], state[5]
    distance_to_primary = math.sqrt((x + mu) ** 2 + y ** 2 + z ** 2)
    if distance_to_primary == 0:
        return
    distance_to_secondary = math.sqrt((x - 1 + mu) ** 2 + y ** 2 + z ** 2)
    potential_energy = (x ** 2 + y ** 2) / 2 + (1 - mu) / distance_to_primary + mu / distance_to_secondary
    energy = (xp ** 2 + yp ** 2 + zp ** 2) / 2 - potential_energy - mu * (1 - mu) / 2
    parameters[2] = energy
    parameters[15] = y

    dimension = len(state)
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
          "the shared starting point for the (not yet ported - see the module's own "
          "docstring) Lagrange and Vertical orbit families.")


if __name__ == "__main__":
    main()
