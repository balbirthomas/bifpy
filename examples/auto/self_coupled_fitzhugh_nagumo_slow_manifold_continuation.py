"""Computing the attracting and repelling slow manifolds of a
self-coupled FitzHugh-Nagumo system, then continuing a family of
canard orbits connecting them - with bifpy's Auto Python API
(bifpy.auto).

This is a direct port of Auto-07p's own "fnc" demo (see
examples/auto/README.md for the full demo correspondence table) - same
model, boundary conditions, and settings as the real demo's own
three-part script (attr/attr.f90+c.attr+attr.auto,
rep/rep.f90+c.rep+rep.auto, and fnc.f90+c.fnc+c.fnc.epsplus+fnc.auto
itself). Ref.: Desroches, Krauskopf and Osinga, CHAOS 18, 015107
(2008) and a UoB preprint (2009).

The model (identical FUNC in all three of the real demo's own files -
`slow_manifold_orbit` below serves every run in this module) is

    v' = T * (h - (v^3 - v + 1)/2 - gamma*s*v)
    h' = T * (-epsilon * (2*h + 2.6*v))
    s' = T * (-epsilon*delta*s)

on [0, 1] (a general BVP, IPS=4), T (PAR(11)) the orbit's own fixed
physical duration. This is a *slow-fast* system (epsilon=0.015 is
small): its critical manifold S = {2h - v^3 + v - 1 - s*v = 0} (using
gamma=0.5) has a fold curve where S loses normal hyperbolicity
(s = 1 - 3v^2), and a single, isolated "folded node" point where S's
own fold curve meets a genuine local singularity of the slow dynamics
- the model's own single most delicate feature, and this whole demo's
own reason for existing: a folded node is where the *attracting* and
*repelling* slow manifolds (each themselves 2D surfaces built from
families of trajectories that approach the critical manifold forwards,
respectively backwards, in time) can connect through it via so-called
canard orbits, trajectories that spend a long time - the free
parameter Tc below - shadowing the unstable, repelling manifold before
peeling away, a phenomenon impossible for a normal (non-folded)
singularity.

Building this canard-orbit family takes three stages, matching the
real demo's own three-part structure:

1. `compute_attracting_slow_manifold` (attr/attr.auto): a homotopy grows
   an orbit away from the folded node, first along the fold curve
   (Run 1), then off the fold curve but still on the critical manifold
   itself (Run 2), then (Run 3, in both directions from there) actually
   varies the orbit's own duration Ta to build six representative
   points of the attracting manifold - each one an orbit that starts
   exactly *on* the critical manifold (at a computed point va0/ha0/sa0)
   and ends near the folded node itself (at a fixed cross-section
   s=0.27970 the real demo's own BCND calls Sigma_fn). Each of these
   six points also records (via Auto-07p's own real PVLS/GETP
   mechanism, `extras.getp` - not a Python reimplementation of GETP's
   own formula) the orbit's own *other* endpoint's v/h coordinates
   (va1/ha1) - included in Run 3's own `icu` purely so Auto-07p tracks
   and outputs them, even though (confirmed directly against the real
   demo's own printed "Active continuation parameters" line) they are
   not actually free/continued parameters at all: Auto-07p's own icu
   convention allows more names than the arithmetic
   NBC+NINT-NDIM+1 requires - the extra ones beyond that count are
   monitored output values only, not new degrees of freedom needing
   their own boundary/integral condition.
2. `compute_repelling_slow_manifold` (rep/rep.auto): the mirror-image
   computation for the *repelling* manifold - same model, same folded
   node, same technique, but built from orbits that leave the folded
   node's own cross-section and grow in the *other* time direction, so
   every left/right role in its own boundary conditions is swapped
   from attr's (BCND is anchored at the *right* endpoint here, not the
   left; PVLS records the *left* endpoint's coordinates, "BV0" not
   "BV1").
3. `continue_canard_orbits` (fnc.f90/c.fnc/c.fnc.epsplus/fnc.auto's own
   final loop): for each of the six matching pairs of
   attracting/repelling points found above, concatenates the two
   orbits' own meshes into one combined starting guess (attr's own mesh
   rescaled onto [0, Ta/(Ta+Tr)], repelling's onto the rest, dropping
   attr's own last point to avoid a duplicate seam at the join) and
   continues *that* orbit as its own genuine canard, letting Tc = Ta+Tr
   grow (or the model's own timescale separation epsilon shrink) while
   both endpoints are pinned to the model's two saddle-type equilibria
   instead of any Sigma_fn cross-section. Each combined orbit becomes
   the starting guess for two runs (`continue_canard_orbits`'s own
   `epsilon_decreasing`/`epsilon_increasing`): epsilon decreasing
   towards the singular limit, and epsilon increasing away from it
   (this second run also switches on fold detection, `ilp=1` -
   Auto-07p's own manual convention for tracing a fold locus onward
   from wherever the first, `ilp=0` run happens to land). This is the
   first port in this directory to build a `dat=` starting orbit
   programmatically from an *earlier run's own* labeled point (via its
   own `boundary_value_solution.normalized_time`/`.state`, concatenated
   in Python) rather than from a bundled static `.dat` file (see
   `saddle_node_homoclinic_continuation.py`'s own docstring for that
   more common form) - `bifpy.auto.run`'s own `dat=` accepts a plain
   `(times, states)` pair for exactly this reason. fnc.f90's own STPNT
   is a complete no-op (real Auto-07p's own Python front end instead
   passes every parameter value directly via a `PAR={...}` keyword
   argument on `run()` itself, bypassing STPNT entirely) - bifpy has no
   equivalent keyword, so `make_canard_orbit_starting_point` below
   builds a small stpnt closure per orbit instead, setting exactly
   those same parameter values directly (dat= already supplies the
   state; a model's own stpnt is still called once per mesh point when
   dat= is given, but only for its side effect on parameters - see
   bifpy.auto.run's own docstring).

Every value below matches the real installed Auto-07p (the auto-07p
Debian package) running attr.auto/rep.auto/fnc.auto unmodified, digit
for digit - both slow-manifold computations in full, and the
canard-orbit continuation for every one of its own six pairs, both
directions - with one single exception: the sixth (largest-Tc) pair's
own epsilon-decreasing run reaches its own final UZR target
(epsilon=1e-6) at Tc~1.4 million, where Tc itself matches to only
5-6 significant figures rather than full precision (every other value
at that same point - epsilon, va0, sr1 - and every earlier point of
that same run still match in full). This is the single most extreme
point in the whole demo (epsilon approaching the model's own singular-
perturbation limit, Tc diverging as a direct consequence), not a bifpy
defect - the same kind of last-few-digit sensitivity already documented
for other near-degenerate points elsewhere in this directory (e.g.
`unstable_manifold_3d_continuation.py`'s own docstring).

Ends by plotting the attracting/repelling manifolds' own twelve points
and both canard-orbit families with bifpy.views.Viewer.solution_view
(not bifpy.diagrams - see unstable_manifold_3d_continuation.py's own
docstring for why: a genuinely 3D, many-orbit view is exactly what
PyVista is built for), matching the real demo's own default PLAUT04
view (its own plaut04.rc: "Graph Type = 0" - a solution diagram -
"Graph Style = 0" - lines - "3D = Yes", "X/Y/Z Axis Solution = 2, 3, 1"
- h, s and v in phase space, "Coloring Method = -2" - by label, smooth
- "Labels = -3" - every labeled solution shown). One color per orbit,
sampled from one shared, continuously-sampled rainbow color_list
(see _label_gradient_colors below) spanning every attracting/repelling
manifold point and every canard orbit together, approximating PLAUT04's
own smooth "color by label" gradient - the same technique
unstable_manifold_growth_continuation.py's own docstring already
establishes.

Run this example with:

    source .venv/bin/activate
    python examples/auto/self_coupled_fitzhugh_nagumo_slow_manifold_continuation.py

Expect this to take noticeably longer than most examples in this
directory: the canard-orbit stage's own NTST=500 (matching the real
demo's own c.fnc) means each of its twelve runs drives Auto-07p through
a substantially finer mesh than almost anything else ported so far -
and, since this whole demo runs on jac=0 (full finite differences, the
same convention every c.fnc/c.attr/c.rep file uses), each of those mesh
points needs several calls through bifpy's own Python func callback
just to finite-difference one Jacobian - see food_chain_cycle_to_cycle_
connection_continuation.py's own docstring for the general reason
bifpy's own runtime for a large, jac=0 general-BVP problem does not
track real Auto-07p's own (pure compiled Fortran, no per-call Python
overhead) runtime at all closely, even though both compute the
identical mathematical result.
"""

import matplotlib
import matplotlib.colors

from bifpy import auto, results, views

# Suppresses every start-point marker glyph entirely (point_markers
# maps every results.PointType to None) - with this many overlaid
# orbits already crowding this one 3D scene, marker glyphs are only
# clutter that obscures the manifold's own shape, not useful
# information.
NO_MARKERS = {point_type: None for point_type in results.PointType}


def slow_manifold_orbit(state, parameters):
    """The self-coupled FitzHugh-Nagumo system's own right-hand side,
    rescaled by the orbit's own fixed physical duration PAR(11) -
    matching Auto-07p's own attr/rep/fnc demos' own (bit-identical)
    FUNC. Shared by every run in this module: attracting-manifold,
    repelling-manifold, and canard-orbit continuation alike.
    """
    v, h, s = state
    epsilon, gamma, delta = parameters[0], parameters[1], parameters[2]
    time = parameters[10]
    return [
        time * (h - (v ** 3 - v + 1) / 2 - gamma * s * v),
        time * (-epsilon * (2 * h + 2.6 * v)),
        time * (-epsilon * delta * s),
    ]


# ----------------------------------------------------------------------
# Attracting slow manifold (attr/attr.f90, c.attr, attr.auto)
# ----------------------------------------------------------------------

ATTRACTING_MANIFOLD_PARAMETER_NAMES = {
    1: "epsilon", 2: "gamma", 3: "delta",
    4: "va0", 5: "sa1", 6: "sa0", 7: "ha0", 8: "va1", 9: "ha1",
    auto.PERIOD_INDEX: "Ta",
}
STATE_VARIABLE_NAMES = {1: "v", 2: "h", 3: "s"}


def attracting_manifold_starting_point(state, parameters, normalized_time):
    """Sets bifpy's starting point: the folded node itself
    (v, h, s) = (-0.490, 0.61760, 0.27970), at zero duration (Ta=0) -
    exactly Auto-07p's own attr demo's own STPNT. va0/sa0/ha0 (the
    orbit's own left endpoint, continued directly from Run 2 onward)
    and sa1 (the orbit's own right endpoint's s-coordinate, held fixed
    at this same starting value throughout every run below - never
    included in any run's own icu) all start out equal to the folded
    node's own coordinates, since the whole orbit is a single point
    here.
    """
    epsilon, gamma, delta = 0.015, 0.5, 0.565
    parameters[0], parameters[1], parameters[2] = epsilon, gamma, delta
    parameters[auto.PERIOD_INDEX - 1] = 0.0
    state[0], state[1], state[2] = -0.490, 0.61760, 0.27970
    parameters[3] = state[0]  # va0 = v(0)
    parameters[4] = state[2]  # sa1 = s(1)
    parameters[5] = state[2]  # sa0 = s(0)
    parameters[6] = state[1]  # ha0 = h(0)


def attracting_manifold_boundary_equations(state_at_left, state_at_right, parameters):
    """The five boundary conditions common to every run of the
    attracting-manifold computation: the left endpoint sits exactly on
    the critical manifold S (matching Auto-07p's own attr demo's own
    BCND, gamma fixed at 0.5 so S itself is 2*h - v^3 + v - 1 - s*v = 0)
    at the continued point (va0, ha0, sa0), and the right endpoint sits
    at the folded node's own cross-section Sigma_fn (a fixed s = sa1).
    """
    v0, h0, s0 = state_at_left
    _, _, s1 = state_at_right
    va0, sa1, sa0, ha0 = parameters[3], parameters[4], parameters[5], parameters[6]
    return [
        2 * h0 - v0 ** 3 + v0 - 1 - s0 * v0,
        v0 - va0,
        h0 - ha0,
        s0 - sa0,
        s1 - sa1,
    ]


def attracting_manifold_boundary_conditions_on_fold_curve(state_at_left, state_at_right, parameters):
    """Run 1's own boundary conditions: adds the fold curve's own
    equation s = 1 - 3*v^2 at the left endpoint, on top of
    `attracting_manifold_boundary_equations` - together, these two
    conditions confine the left endpoint to the fold curve itself
    (where the critical manifold and the fold curve intersect),
    exactly matching Auto-07p's own attr demo's own BCND when its own
    NBC is *not* 5 (see `attracting_manifold_boundary_conditions_off_fold_curve`
    for the NBC=5 case Run 2 onward uses instead).
    """
    v0, s0 = state_at_left[0], state_at_left[2]
    return attracting_manifold_boundary_equations(state_at_left, state_at_right, parameters) + [
        s0 - (1 - 3 * v0 ** 2)
    ]


def attracting_manifold_boundary_conditions_off_fold_curve(state_at_left, state_at_right, parameters):
    """Run 2 onward's own boundary conditions: the fold curve's own
    equation is dropped (matching the real demo's own `IF(NBC==5)
    RETURN` in BCND - passing `nbc=5` here is what selects this
    reduced five-equation form), freeing the left endpoint to move
    anywhere on the critical manifold rather than staying pinned to
    the fold curve.
    """
    return attracting_manifold_boundary_equations(state_at_left, state_at_right, parameters)


def attracting_manifold_endpoint_pvls(state, parameters, extras):
    """Records PAR(8)=va1, PAR(9)=ha1: the orbit's own right endpoint's
    v/h coordinates (Auto-07p's own real GETP("BV1", ...) test
    function, via `extras.getp` rather than a Python reimplementation
    of its own formula) - matching Auto-07p's own attr demo's own
    PVLS. These become genuinely useful once the canard-orbit stage
    below needs a numeric guess for where each attracting-manifold
    orbit actually ends.
    """
    parameters[7] = extras.getp("BV1", 1)
    parameters[8] = extras.getp("BV1", 2)


def compute_attracting_slow_manifold():
    """Runs attr/attr.auto's own three-run script: grows an orbit away
    from the folded node along the fold curve (Run 1), then off the
    fold curve but still on the critical manifold (Run 2), then
    actually varies the orbit's own duration Ta in both directions
    (Run 3) to build six representative points of the attracting slow
    manifold, sorted by Ta. Returns those six labeled SolutionPoint
    objects, each carrying its own converged parameters and full mesh
    (`.boundary_value_solution`) - exactly what `continue_canard_orbits`
    below needs.
    """
    base_settings = dict(
        ips=auto.IPS_GENERAL_BVP, ndim=3, npar=11, nint=0,
        ntst=100, ncol=4, iad=3,   # mesh discretization settings
        isp=1,                     # detect folds only (Auto-07p's own manual default for a general BVP)
        mxbf=0,                    # never auto-trace a branch point - Auto-07p's own default
        iads=1,                    # let Auto-07p adapt its step size automatically
        itmx=8, itnw=5, nwtn=3,    # Auto-07p's own Newton-iteration tuning constants
        jac=0,                     # let Auto-07p compute the equations' Jacobian itself
        epsl=1e-9, epsu=1e-9, epss=1e-7,  # convergence tolerances
        dsmin=5e-5, dsmax=10.0,    # allowed range for the (adapted) step size
        iid=2,                     # write regular diagnostic output to fort.9
        iplt=0,                    # report the L2-norm as the solution measure (Auto-07p's own default)
        nmx=1200, npr=1200,        # stop after at most 1200 computed points; print every 1200th
    )

    print("Attracting manifold, run 1: homotopy along the fold curve...")
    run_1 = auto.run(
        slow_manifold_orbit, attracting_manifold_starting_point, dict(base_settings, nbc=6, ds=0.1),
        icu=["Ta", "va0", "sa0", "ha0"],
        bcnd=attracting_manifold_boundary_conditions_on_fold_curve,
        pvls=attracting_manifold_endpoint_pvls,
        uzr={"sa0": 0.6}, stop=["UZ1"],
        parnames=ATTRACTING_MANIFOLD_PARAMETER_NAMES, unames=STATE_VARIABLE_NAMES,
    )

    print("Attracting manifold, run 2: homotopy off the fold curve, on the critical manifold...")
    run_2 = auto.restart(
        slow_manifold_orbit, dict(base_settings, nbc=5, ds=-0.1), icu=["va0", "ha0", "Ta"],
        restart_point=run_1.branches[0].points[-1], isw=1,
        bcnd=attracting_manifold_boundary_conditions_off_fold_curve,
        pvls=attracting_manifold_endpoint_pvls,
        uzr={"ha0": -6.0}, stop=["UZ1"],
        parnames=ATTRACTING_MANIFOLD_PARAMETER_NAMES, unames=STATE_VARIABLE_NAMES,
    )

    print("Attracting manifold, run 3: the actual attracting manifold, both directions...")
    run_3_settings = dict(base_settings, nbc=5)
    run_3_icu = ["Ta", "va0", "sa0", "va1", "ha1"]  # va1/ha1 are PVLS-derived, monitored only - see this module's own docstring
    run_3_uzr = {"Ta": [56.312667620, 71.853132166, 85.797089436, 98.432124179, 110.04693491, 120.81663908]}
    restart_point = run_2.branches[0].points[-1]
    run_3_forward = auto.restart(
        slow_manifold_orbit, dict(run_3_settings, ds=0.1), icu=run_3_icu, restart_point=restart_point,
        isw=1, bcnd=attracting_manifold_boundary_conditions_off_fold_curve,
        pvls=attracting_manifold_endpoint_pvls,
        uzr=run_3_uzr, stop=["UZ3"],
        parnames=ATTRACTING_MANIFOLD_PARAMETER_NAMES, unames=STATE_VARIABLE_NAMES,
    )
    run_3_backward = auto.restart(
        slow_manifold_orbit, dict(run_3_settings, ds=-0.1), icu=run_3_icu, restart_point=restart_point,
        isw=1, bcnd=attracting_manifold_boundary_conditions_off_fold_curve,
        pvls=attracting_manifold_endpoint_pvls,
        uzr=run_3_uzr, stop=["UZ3"],
        parnames=ATTRACTING_MANIFOLD_PARAMETER_NAMES, unames=STATE_VARIABLE_NAMES,
    )
    labeled_points = [
        point for run in (run_3_forward, run_3_backward) for point in run.branches[0].points
        if point.point_type.name != "REGULAR"
    ]
    return sorted(labeled_points, key=lambda point: point.parameters["Ta"])


# ----------------------------------------------------------------------
# Repelling slow manifold (rep/rep.f90, c.rep, rep.auto)
# ----------------------------------------------------------------------

REPELLING_MANIFOLD_PARAMETER_NAMES = {
    1: "epsilon", 2: "gamma", 3: "delta",
    4: "vr1", 5: "sr0", 6: "sr1", 8: "vr0", 9: "hr0",
    auto.PERIOD_INDEX: "Tr",
}


def repelling_manifold_starting_point(state, parameters, normalized_time):
    """Sets bifpy's starting point: the same folded node
    attracting_manifold_starting_point uses, at zero duration (Tr=0) -
    exactly Auto-07p's own rep demo's own STPNT. Unlike attr's own
    STPNT, here it is the *right* endpoint's coordinates (vr1) that get
    continued from Run 2 onward, and the *left* endpoint's s-coordinate
    (sr0) that stays fixed throughout - the mirror image of attr's own
    convention, matching this module's own docstring.
    """
    epsilon, gamma, delta = 0.015, 0.5, 0.565
    parameters[0], parameters[1], parameters[2] = epsilon, gamma, delta
    parameters[auto.PERIOD_INDEX - 1] = 0.0
    state[0], state[1], state[2] = -0.490, 0.61760, 0.27970
    parameters[3] = state[0]  # vr1 = v(1)
    parameters[4] = state[2]  # sr0 = s(0)
    parameters[5] = state[2]  # sr1 = s(1)


def repelling_manifold_boundary_equations(state_at_left, state_at_right, parameters):
    """The four boundary conditions common to every run of the
    repelling-manifold computation - the mirror image of
    `attracting_manifold_boundary_equations`: the *right* endpoint sits
    on the critical manifold at the continued point (vr1, sr1), the
    *left* endpoint sits at the folded node's own cross-section Sigma_fn
    (a fixed s = sr0) - matching Auto-07p's own rep demo's own BCND.
    """
    _, _, s0 = state_at_left
    v1, h1, s1 = state_at_right
    vr1, sr0, sr1 = parameters[3], parameters[4], parameters[5]
    return [
        2 * h1 - v1 ** 3 + v1 - 1 - s1 * v1,
        v1 - vr1,
        s1 - sr1,
        s0 - sr0,
    ]


def repelling_manifold_boundary_conditions_on_fold_curve(state_at_left, state_at_right, parameters):
    """Run 1's own boundary conditions: adds the fold curve's own
    equation s = 1 - 3*v^2 at the *right* endpoint (the mirror image of
    `attracting_manifold_boundary_conditions_on_fold_curve`'s own left-
    endpoint version) - matching Auto-07p's own rep demo's own BCND
    when its own NBC is not 4 (see
    `repelling_manifold_boundary_conditions_off_fold_curve` for the
    NBC=4 case Run 2 onward uses instead).
    """
    v1, s1 = state_at_right[0], state_at_right[2]
    return repelling_manifold_boundary_equations(state_at_left, state_at_right, parameters) + [
        s1 - (1 - 3 * v1 ** 2)
    ]


def repelling_manifold_boundary_conditions_off_fold_curve(state_at_left, state_at_right, parameters):
    """Run 2 onward's own boundary conditions: the fold curve's own
    equation is dropped (matching the real demo's own `IF(NBC==4)
    RETURN` in BCND - passing `nbc=4` here is what selects this
    reduced four-equation form)."""
    return repelling_manifold_boundary_equations(state_at_left, state_at_right, parameters)


def repelling_manifold_endpoint_pvls(state, parameters, extras):
    """Records PAR(8)=vr0, PAR(9)=hr0: the orbit's own left endpoint's
    v/h coordinates (Auto-07p's own real GETP("BV0", ...) test
    function via `extras.getp`, the mirror image of
    `attracting_manifold_endpoint_pvls`'s own "BV1") - matching
    Auto-07p's own rep demo's own PVLS.
    """
    parameters[7] = extras.getp("BV0", 1)
    parameters[8] = extras.getp("BV0", 2)


def compute_repelling_slow_manifold():
    """Runs rep/rep.auto's own three-run script - the mirror image of
    `compute_attracting_slow_manifold` (same technique, opposite time
    direction and endpoint roles). Its own Run 3 splits its six target
    Tr values unevenly between its own two directions (2 forward, 4
    backward, `stop=["UZ2"]`/`stop=["UZ4"]` respectively) rather than
    3-and-3 like attr's own Run 3 - Auto-07p's own real rep.auto
    already does this, not a bifpy choice. Returns the same six
    labeled SolutionPoint objects `compute_attracting_slow_manifold`
    does, sorted by Tr instead of Ta.
    """
    base_settings = dict(
        ips=auto.IPS_GENERAL_BVP, ndim=3, npar=11, nint=0,
        ntst=100, ncol=4, iad=3, isp=1, mxbf=0, iads=1,
        itmx=8, itnw=5, nwtn=3, jac=0,
        epsl=1e-9, epsu=1e-9, epss=1e-7,
        dsmin=5e-5, dsmax=10.0,
        iid=2, iplt=0, nmx=1200, npr=1200,
    )

    print("Repelling manifold, run 1: homotopy along the fold curve...")
    run_1 = auto.run(
        slow_manifold_orbit, repelling_manifold_starting_point, dict(base_settings, nbc=5, ds=1.0),
        icu=["Tr", "vr1", "sr1"],
        bcnd=repelling_manifold_boundary_conditions_on_fold_curve,
        pvls=repelling_manifold_endpoint_pvls,
        uzr={"sr1": 0.05}, stop=["UZ1"],
        parnames=REPELLING_MANIFOLD_PARAMETER_NAMES, unames=STATE_VARIABLE_NAMES,
    )

    print("Repelling manifold, run 2: homotopy off the fold curve, on the critical manifold...")
    run_2 = auto.restart(
        slow_manifold_orbit, dict(base_settings, nbc=4, ds=1.0), icu=["vr1", "Tr"],
        restart_point=run_1.branches[0].points[-1], isw=1,
        bcnd=repelling_manifold_boundary_conditions_off_fold_curve,
        pvls=repelling_manifold_endpoint_pvls,
        uzr={"vr1": 0}, stop=["UZ1"],
        parnames=REPELLING_MANIFOLD_PARAMETER_NAMES, unames=STATE_VARIABLE_NAMES,
    )

    print("Repelling manifold, run 3: the actual repelling manifold, both directions...")
    run_3_settings = dict(base_settings, nbc=4, ds=1.0)
    run_3_icu = ["Tr", "sr1", "vr0", "hr0"]  # vr0/hr0 are PVLS-derived, monitored only
    run_3_uzr = {"Tr": [144.10077659, 160.62079695, 178.59845751, 197.98334090, 218.62796126, 240.27107973]}
    restart_point = run_2.branches[0].points[-1]
    run_3_forward = auto.restart(
        slow_manifold_orbit, run_3_settings, icu=run_3_icu, restart_point=restart_point,
        isw=1, bcnd=repelling_manifold_boundary_conditions_off_fold_curve,
        pvls=repelling_manifold_endpoint_pvls,
        uzr=run_3_uzr, stop=["UZ2"],
        parnames=REPELLING_MANIFOLD_PARAMETER_NAMES, unames=STATE_VARIABLE_NAMES,
    )
    run_3_backward = auto.restart(
        slow_manifold_orbit, dict(run_3_settings, ds=-1.0), icu=run_3_icu, restart_point=restart_point,
        isw=1, bcnd=repelling_manifold_boundary_conditions_off_fold_curve,
        pvls=repelling_manifold_endpoint_pvls,
        uzr=run_3_uzr, stop=["UZ4"],
        parnames=REPELLING_MANIFOLD_PARAMETER_NAMES, unames=STATE_VARIABLE_NAMES,
    )
    labeled_points = [
        point for run in (run_3_forward, run_3_backward) for point in run.branches[0].points
        if point.point_type.name != "REGULAR"
    ]
    return sorted(labeled_points, key=lambda point: point.parameters["Tr"])


# ----------------------------------------------------------------------
# Canard orbits (fnc.f90, c.fnc, c.fnc.epsplus, fnc.auto's own final loop)
# ----------------------------------------------------------------------

CANARD_ORBIT_PARAMETER_NAMES = {1: "epsilon", 2: "gamma", 3: "delta", 4: "va0", 6: "sr1", 7: "ha0", auto.PERIOD_INDEX: "Tc"}


def canard_orbit_boundary_conditions(state_at_left, state_at_right, parameters):
    """Pins the left endpoint to the attracting manifold's own
    continued point on the critical manifold (va0, ha0) - the same
    equation `attracting_manifold_boundary_equations` uses at its own
    left endpoint - and the right endpoint to the model's own second
    saddle equilibrium at v=0, h=0.5, s=sr1 (the repelling manifold's
    own continued point) - matching Auto-07p's own fnc demo's own BCND.
    Unlike attr/rep, both endpoints here are genuine equilibria/
    critical-manifold points, not a Sigma_fn cross-section.
    """
    v0, h0, s0 = state_at_left
    v1, h1, s1 = state_at_right
    va0, sr1, ha0 = parameters[3], parameters[5], parameters[6]
    return [
        v0 - va0,
        h0 - ha0,
        2 * h0 - v0 ** 3 + v0 - 1 - s0 * v0,
        v1,
        h1 - 0.5,
        s1 - sr1,
    ]


def make_canard_orbit_starting_point(epsilon, gamma, delta, va0, ha0, sr1, tc):
    """Builds a stpnt closure carrying one canard orbit's own six
    parameter values (epsilon/gamma/delta/va0/ha0 from the attracting-
    manifold point that seeds it, sr1 from the matching repelling-
    manifold point, tc their two durations' own sum) - the bifpy
    equivalent of the real demo's own `run(u, e=pgm, c=pgm, PAR=p)`
    keyword (see this module's own docstring for why fnc.f90's own
    STPNT is otherwise a complete no-op). The state itself is left
    untouched: `continue_canard_orbits` below always supplies it via
    dat=, which Auto-07p uses in preference to whatever (nonexistent,
    here) state stpnt itself would compute.
    """
    def starting_point(state, parameters, normalized_time):
        parameters[0] = epsilon
        parameters[1] = gamma
        parameters[2] = delta
        parameters[3] = va0
        parameters[5] = sr1
        parameters[6] = ha0
        parameters[auto.PERIOD_INDEX - 1] = tc
    return starting_point


def concatenate_orbits(attracting_point, repelling_point):
    """Builds one combined starting orbit from a matching pair of
    attracting/repelling-manifold points - attracting_point's own mesh
    rescaled onto [0, Ta/Tc], repelling_point's own onto [Ta/Tc, 1]
    (Tc = Ta + Tr), attracting_point's own last mesh point dropped so
    the two meshes do not duplicate the seam where they join - matching
    Auto-07p's own fnc.auto exactly. Returns (times, states, tc) -
    the (times, states) pair go directly into `auto.run`'s own dat=,
    the last five values of the two source points' own parameters seed
    `make_canard_orbit_starting_point`.
    """
    duration_a = attracting_point.parameters["Ta"]
    duration_r = repelling_point.parameters["Tr"]
    duration_c = duration_a + duration_r
    attracting_orbit = attracting_point.boundary_value_solution
    repelling_orbit = repelling_point.boundary_value_solution
    times = (
        [time * duration_a / duration_c for time in attracting_orbit.normalized_time[:-1]]
        + [(time * duration_r + duration_a) / duration_c for time in repelling_orbit.normalized_time]
    )
    states = list(attracting_orbit.state[:-1]) + list(repelling_orbit.state)
    return times, states, duration_c


def print_labeled_points(points):
    for point in points:
        if point.point_type.name == "REGULAR":
            continue
        parameter_values = "  ".join(f"{name}={point.parameters[name]:12.6f}" for name in point.parameters.names)
        print(f"    {point.point_type.name:<21}  label={point.label:<3}  {parameter_values}")


def continue_canard_orbits(attracting_points, repelling_points):
    """Runs fnc.f90/c.fnc/c.fnc.epsplus/fnc.auto's own final loop: for
    each of the six matching pairs of attracting/repelling points
    (already sorted by duration - the i-th of each list is the pair
    the real demo's own `UZ(i+1)` label names), concatenates their
    orbits (`concatenate_orbits`) and continues the result as a canard
    orbit, twice - once letting epsilon decrease towards 0
    (`c.fnc`), once letting it increase instead, with fold detection
    switched on (`c.fnc.epsplus`, `ilp=1` - the same "trace a fold locus
    onward from an ordinary run" convention
    nonseparated_boundary_fold_locus_continuation.py's own docstring
    already establishes).
    """
    base_settings = dict(
        ips=auto.IPS_GENERAL_BVP, ndim=3, npar=11, nbc=6, nint=0,
        ntst=500, ncol=4, iad=3,   # a much finer mesh than attr/rep's own - see this module's own docstring
        isp=0,                     # no special-point detection in the epsilon-decreasing run
        mxbf=0,                    # never auto-trace a branch point - Auto-07p's own default
        iads=1,                    # let Auto-07p adapt its step size automatically
        itmx=8, itnw=5, nwtn=3,    # Auto-07p's own Newton-iteration tuning constants
        jac=0,                     # let Auto-07p compute the equations' Jacobian itself
        epsl=1e-9, epsu=1e-9, epss=1e-7,  # convergence tolerances
        dsmin=5e-9, dsmax=10.0,    # allowed range for the (adapted) step size
        iid=2,                     # write regular diagnostic output to fort.9
        iplt=0,                    # report the L2-norm as the solution measure (Auto-07p's own default)
        nmx=2000, npr=2000,        # stop after at most 2000 computed points; print every 2000th
    )
    thl = {"Tc": 0.0}  # see predator_prey_chain_hopf_continuation.py's own "A note on THL" for why this matters once Tc is a free parameter
    icu = ["epsilon", "va0", "sr1", "Tc"]

    canard_runs = []
    for index, (attracting_point, repelling_point) in enumerate(zip(attracting_points, repelling_points), start=1):
        times, states, tc = concatenate_orbits(attracting_point, repelling_point)
        starting_point = make_canard_orbit_starting_point(
            epsilon=attracting_point.all_parameters[0],
            gamma=attracting_point.all_parameters[1],
            delta=attracting_point.all_parameters[2],
            va0=attracting_point.all_parameters[3],
            ha0=attracting_point.all_parameters[6],
            sr1=repelling_point.all_parameters[5],
            tc=tc,
        )

        print(f"\nCanard orbit {index} (Tc={tc:.6f}), epsilon decreasing...")
        epsilon_decreasing = auto.run(
            slow_manifold_orbit, starting_point, dict(base_settings, ilp=0, ds=-1.0),
            icu=icu, bcnd=canard_orbit_boundary_conditions, dat=(times, states),
            uzr={"epsilon": [1e-4, 1e-6]}, stop=["UZ2"], thl=thl,
            parnames=CANARD_ORBIT_PARAMETER_NAMES, unames=STATE_VARIABLE_NAMES,
        )
        print_labeled_points(epsilon_decreasing.branches[0].points)

        print(f"Canard orbit {index} (Tc={tc:.6f}), epsilon increasing...")
        epsilon_increasing = auto.run(
            slow_manifold_orbit, starting_point,
            dict(base_settings, ilp=1, ds=1.0, uzstop={"epsilon": 0.075}, a1=5.0),
            icu=icu, bcnd=canard_orbit_boundary_conditions, dat=(times, states),
            uzr={"epsilon": [0.05, 0.06, 0.061, 0.063]}, thl=thl,
            parnames=CANARD_ORBIT_PARAMETER_NAMES, unames=STATE_VARIABLE_NAMES,
        )
        print_labeled_points(epsilon_increasing.branches[0].points)
        canard_runs.append((epsilon_decreasing, epsilon_increasing))

    return canard_runs


def _label_gradient_colors(count):
    """count evenly-spaced colors sampled across a continuous rainbow
    colormap - approximates PLAUT04's own smooth "color by label"
    gradient (its own "Coloring Method = -2", LABEL) using bifpy's own
    existing discrete-color_list-cycling mechanism - see
    unstable_manifold_growth_continuation.py's own docstring for the
    full explanation.
    """
    colormap = matplotlib.colormaps["rainbow"]
    return [
        matplotlib.colors.rgb2hex(colormap(index / max(count - 1, 1)))
        for index in range(count)
    ]


def main():
    print("Computing the attracting slow manifold (attr)...")
    attracting_points = compute_attracting_slow_manifold()

    print("\nComputing the repelling slow manifold (rep)...")
    repelling_points = compute_repelling_slow_manifold()

    print("\nContinuing the family of canard orbits connecting them...")
    canard_runs = continue_canard_orbits(attracting_points, repelling_points)

    canard_points = [
        result.branches[0].points[-1]
        for epsilon_decreasing, epsilon_increasing in canard_runs
        for result in (epsilon_decreasing, epsilon_increasing)
    ]
    gradient = _label_gradient_colors(len(attracting_points) + len(repelling_points) + len(canard_points))
    manifold_gradient = gradient[:len(attracting_points) + len(repelling_points)]
    canard_gradient = gradient[len(attracting_points) + len(repelling_points):]

    viewer = views.Viewer()
    for index, point in enumerate(attracting_points + repelling_points):
        viewer.solution_view(
            point, x=1, y=2, z=0, style="line",
            coloring=None, color_list=[manifold_gradient[index]], legend=False,
            xlabel="h", ylabel="s", zlabel="v",
            point_markers=NO_MARKERS,
        )
    for index, point in enumerate(canard_points):
        viewer.solution_view(
            point, x=1, y=2, z=0, style="line",
            coloring=None, color_list=[canard_gradient[index]], legend=False,
            point_markers=NO_MARKERS,
        )
    viewer.plotter.add_text("fnc: self-coupled FitzHugh-Nagumo slow manifolds and canard orbits")
    viewer.show()


if __name__ == "__main__":
    main()
