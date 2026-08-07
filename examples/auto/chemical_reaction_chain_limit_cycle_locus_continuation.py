"""Continuing the fold and branch-point loci of the periodic orbits
that bifurcate from the A -> B -> C chemical reaction's own Hopf
points - with bifpy's Auto Python API (bifpy.auto).

This is a direct port of Auto-07p's own "abcb" demo (see
examples/auto/README.md for the full demo correspondence table) - same
model, parameters, settings, and JAC=1 analytic Jacobian as the real
demo's own five-run script (abcb.f90/c.abcb/abcb.auto).

The model - the exact same continuously-stirred-tank-reactor A -> B ->
C reaction chemical_reaction_chain_hopf_continuation.py (abc) already
ports, in the same dimensionless concentration/temperature variables
(u1, u2, u3) - is:

    u1' = -u1 + d*(1-u1)*e^u3
    u2' = -u2 + d*e^u3*(1 - u1 - s*u2)
    u3' = -u3 - beta*u3 + d*b*e^u3*(1 - u1 + alpha*s*u2)

abc and abcb are companion demos of this same reactor: abc branch-
switches from every one of the model's own four Hopf points in turn;
abcb instead follows just the first Hopf point's own bifurcating
periodic-orbit family all the way to its own fold (a limit point of
cycles, LP1) and branch point (a genuine period-doubling-free branch
point of cycles, BP1), then continues each of those as its own locus
in two (fold) and three (branch point) free parameters respectively -
the periodic-orbit counterpart of branch_point_locus_continuation.py's
own equilibrium-branch-point locus, combined with
bautin_fold_of_orbits_continuation.py's own fold-of-orbits locus, both
demonstrated together on one real model.

Run 1 continues the equilibrium in d from the unreacted state,
crossing four Hopf bifurcations before Auto-07p's own UZSTOP bound
(d=1) is reached. Run 2 branch-switches from the first of those (HB1)
onto its own bifurcating periodic-orbit family, finding three folds
(LP1-LP3) and a branch point (BP1) of cycles along the way. Run 3
restarts from the first fold (isw=ISW_SPECIAL_POINT_LOCUS, a short "generating
starting data" restart first, matching bautin_fold_of_orbits_continuation.py's
own two-stage restart idiom - see its own docstring for why), widening
icu to a genuine second free parameter (alpha, PAR(2)) and continuing
the fold's own locus in both directions. Run 4 restarts from a fold
found along that locus's own "backward" direction (LP1 again, a
different point of the same name), switching back to ordinary
(isw=1) periodic-orbit continuation in d alone, in both directions -
its own "forward" direction crosses a branch point of cycles (BP1).
Run 5 restarts from that branch point (isw=ISW_BRANCH_POINT_LOCUS_GENERIC,
the same two-stage idiom again), widening icu to a genuine *third*
free parameter (beta, PAR(3)) and continuing the branch point's own
locus in both directions.

Every value below matches the real installed Auto-07p (the auto-07p
Debian package) running abcb.auto unmodified, digit for digit -
except the two points immediately following Run 4's own branch-point
crossing (BP1), which differ from the real demo's own values starting
around the fourth significant digit. A full-precision comparison (not
just the six-decimal display print_points above uses) shows the real
divergence starts earlier and smaller than that: real Auto-07p and
bifpy already agree to within about 1e-10 relative through most of Run
2, until Run 2's own third fold of cycles (LP3, at d=0.3462) - a point
of the continuation problem's own extended system sitting close to
both Run 1's own third Hopf point and Run 2's own subsequent branch
point of cycles. That crossing amplifies the already-present ~5e-10
discrepancy roughly 770-fold, to ~4e-7; the divergence stays at that
elevated level through the rest of Run 2, Run 3 and Run 4. Run 4's own
branch-point crossing then amplifies that already-elevated baseline a
second time, by roughly 1900-6350x, producing the divergence visible
immediately below - two compounding near-singular crossings, not one.

This is not a settings mismatch, a Jacobian error, or a restart-file
precision artifact: every AUTO-constant Run 4 uses (ICP, ISW, NMX,
NPR, ITMX, and the DS sign at every restart feeding it) matches
abcb.auto's own inheritance chain exactly; reaction_chain/make_jac
above reproduce abcb.f90's own real FUNC/DFDU/DFDP term for term, and
that Fortran evaluates identically to Python's own evaluation of the
same terms at representative values; Auto-07p's own restart-file
format (WRTBV8's own FORMAT(4X,7ES19.10E3), eleven significant digits,
matched exactly by bifpy.auto._parsing._restart_float, including its
rounding) round-trips every value the same way in both
implementations; the compiled Auto-07p core itself produces
byte-identical output whether built at -O0 or -O2, with or without
OpenMP, and under either of two different GCC versions (including the
one the real installed package itself was built with); and Run 2's
own sequence of Newton-iteration counts and adaptively-chosen step
sizes (IADS=1) matches real Auto-07p's own fort.9 output exactly, so
the two runs walk the identical discrete path throughout - the
divergence is confined to the converged value at each fold/branch-
point crossing, not to any difference in how either run gets there.
What remains unexplained is the ultimate origin of that small (~5e-10
relative) discrepancy itself, present from partway through Run 2
onward, before either crossing amplifies it - most likely ordinary
accumulated floating-point rounding over the several dozen corrector
steps involved, though no single bit-level cause was identified.
Continuing straight through a point where the continuation problem's
own Jacobian is singular is inherently sensitive to whatever
last-digit input noise is already present - not a defect.

Run 3's own forward direction matches NMX=50 (not 45 - abcb.auto's own
"sw3=load(sw3,ICP=[2,1,11],NMX=50,RL1=10.0)" reassigns it before the
forward run alone; the backward run's own separate "NMX=45" stays 45).
With that corrected, this port's own forward run - like the real
demo's own - approaches a genuine fold (a local extremum in alpha) at
almost exactly its own final point; the real demo's own corrector
reaches NMX before confirming it (ending in an ordinary EP, its own
alpha still very slightly decreasing point to point at PT=49-50), while
this port's own run, converging to the same location from a
last-digit-different direction, does confirm it one step earlier (a
FOLD immediately preceding its own EP) - the same near-degenerate,
last-digit-sensitive territory already documented above, one step
later in the same run rather than a new problem.

Every call below runs through bifpy.auto's transpile=True native-
execution fast path (see docs/guide/native_execution.rst). This is the
first port in this directory to combine transpile=True with a
special-point-locus restart (ISW=2/ISW=3, Runs 3 and 5's own "generating
starting data" plus forward/backward pattern), and doing so surfaced a
genuine transpile=True bug, not a demo-specific issue: FUNC's own
generated parameter-derivative columns were indexed through a runtime
ICP(k) lookup rather than the literal PAR(*) index itself - invisible
for ordinary continuation (Auto-07p always calls FUNC with ICP equal to
icu itself, in the same order, there), but Run 3's own fold-of-cycles
locus continuation genuinely needs the literal-indexed column, since
Auto-07p's own extended-system wrapper folds a raw DFDP entry directly
into the extended residual, not just its Jacobian - Newton's own
iteration degraded from quadratic convergence to none at all, silently
freezing at the same point rather than raising any error. Fixed in
bifpy.auto._transpile itself (see its own module history for the full
explanation), confirmed against real Auto-07p's own hand-written
analytic-Jacobian demo source. With that fixed, every value throughout
all ten calls again matches the values already established above,
including the same near-degenerate last-digit fold/end-point
sensitivity right at Run 3's forward direction's own final point,
just now between bifpy's own two paths rather than between bifpy and
real Auto-07p - the whole five-run demo completes in around six
seconds, roughly a sevenfold speedup over the interpreted path.

Ends by plotting a 2x2 grid with bifpy.diagrams.bifurcation_diagram, one
panel per this demo's own four genuinely distinct stages - abcb ships
no plaut04.rc of its own, and its own real Auto-07p workflow saves
every one of Run 3's/Run 5's own switch/forward/backward stages to its
own separate file too (five more sv(...) calls beyond Runs 1/2/4's own
three), so there is no single official view to match, the same
situation branch_point_locus_continuation.py's own docstring already
covers: d against the solution measure, colored by stability, for Runs
1+2 (top left) and Run 4's own two directions (bottom left) - both
IPS_EQUILIBRIUM/IPS_PERIODIC_ORBIT problem types, both stability-aware;
d against alpha, one fixed color (not stability - a locus is not
usefully "stable"/"unstable" the way an ordinary branch is, the same
reasoning torus_bifurcation_electronic_oscillator.py's own docstring
already gives), for Run 3's own fold-of-cycles locus (top right) and
Run 5's own branch-point-of-cycles locus (bottom right, projecting away
its own third free parameter beta) - the same (d, alpha) plane for both
loci, so their own different shapes are directly comparable.

Run this example with:

    source .venv/bin/activate
    python examples/auto/chemical_reaction_chain_limit_cycle_locus_continuation.py
"""

import math

import matplotlib.pyplot as plt
import numpy

from bifpy import auto, diagrams

# PLAUT04's own default stable/unstable colors (see chemical_reaction_chain_hopf_continuation.py's own docstring)
STABLE_COLOR = "#012169"
UNSTABLE_COLOR = "#C8102E"

ISW_ORDINARY_CONTINUATION = 1  # see periodically_forced_fitzhugh_nagumo_continuation.py's own docstring for the full ISW convention
ISW_BRANCH_POINT_LOCUS_GENERIC = 3  # Auto-07p's own ISW=3 - see branch_point_locus_continuation.py's own docstring for the full ISW=2/ISW=3 convention (ISW=2 here is auto.ISW_SPECIAL_POINT_LOCUS, reused directly)

THL = {auto.PERIOD_INDEX: 0.0}  # see predator_prey_chain_hopf_continuation.py's own "A note on THL" for why this matters once the period is a free parameter


def reaction_chain(state, parameters):
    """The right-hand side of the A -> B -> C reaction's three
    equations, evaluated at the given state (containing u1, u2, u3)
    and parameters (containing d, alpha, beta, b, s, in that order -
    matching Auto-07p's own abcb demo, the same equations and
    parameter order chemical_reaction_chain_hopf_continuation.py's own
    reaction_chain already uses for the same reactor).
    """
    u1, u2, u3 = state[0], state[1], state[2]
    d, alpha, beta, b, s = parameters[0], parameters[1], parameters[2], parameters[3], parameters[4]
    e = math.exp(u3)
    unreacted = 1 - u1
    return [
        -u1 + d * unreacted * e,
        -u2 + d * e * (unreacted - s * u2),
        -u3 - beta * u3 + d * b * e * (unreacted + alpha * s * u2),
    ]


def make_jac(icu):
    """Builds the reaction_chain/jac pair's own analytic-derivative
    half for the given icu, matching abcb.f90's own DFDU/DFDP exactly.
    icu entries other than 1-3 (d, alpha, beta - the only parameters
    ever free in this demo's own five runs) get an all-zero column,
    the same convention every other example's own make_jac already
    uses for an icu entry the real demo's own DFDP has no column for.
    """
    def jac(state, parameters):
        u1, u2, u3 = state[0], state[1], state[2]
        d, alpha, beta, b, s = parameters[0], parameters[1], parameters[2], parameters[3], parameters[4]
        e = math.exp(u3)
        unreacted = 1 - u1
        d_equations_d_state = [
            [-1.0 - d * e, 0.0, d * unreacted * e],
            [-d * e, -1.0 - d * e * s, d * e * (unreacted - s * u2)],
            [-d * b * e, d * b * e * alpha * s, -1.0 - beta + d * b * e * (unreacted + alpha * s * u2)],
        ]
        column_by_index = {
            1: (unreacted * e, e * (unreacted - s * u2), b * e * (unreacted + alpha * s * u2)),
            2: (0.0, 0.0, d * b * e * s * u2),
            3: (0.0, 0.0, -u3),
        }
        zero = (0.0, 0.0, 0.0)
        d_equations_d_icu = [
            [column_by_index.get(index, zero)[row] for index in icu]
            for row in range(3)
        ]
        return d_equations_d_state, d_equations_d_icu
    return jac


def starting_point(state, parameters, normalized_time):
    """Sets bifpy's starting point: the unreacted state (u1=u2=u3=0)
    at d=0, alpha=1, beta=1.55, b=8, s=0.04 - exactly Auto-07p's own
    abcb demo's own STPNT. beta and s are stored as their own nearest
    single-precision value widened back to double, matching abcb.f90's
    own real STPNT exactly: its literals "1.55" and "0.04" have no D0
    suffix, so gfortran evaluates them as default REAL (32-bit) before
    ever assigning into the DOUBLE PRECISION PAR array - unlike 0.0,
    1.0 and 8.0 (each exactly representable in single precision, so
    this rounding is a no-op for them), 1.55 and 0.04 are not, and the
    resulting few-significant-digit difference from their own "true"
    double-precision values is what a real Auto-07p run actually
    starts from.
    """
    parameters[0] = 0.0
    parameters[1] = 1.0
    parameters[2] = float(numpy.float32(1.55))
    parameters[3] = 8.0
    parameters[4] = float(numpy.float32(0.04))
    state[0] = 0.0
    state[1] = 0.0
    state[2] = 0.0


def print_points(points, columns):
    for point in points:
        if point.point_type.name == "REGULAR":
            continue
        parameter_values = "  ".join(f"{name}={point.parameters[index]:10.6f}" for name, index in columns)
        print(f"  {point.point_type.name:<20}  label={point.label:<3}  {parameter_values}")


def main():
    base = dict(
        ndim=3, npar=5,            # three state variables (u1, u2, u3); five model parameters (d, alpha, beta, b, s)
        nbc=0, nint=0,             # AUTOPS's own automatic periodicity/phase conditions handle periodic orbits below - see branch_point_locus_continuation.py's own sibling docstring on lcbp for why NBC/NINT stay 0 even then
        ntst=50, ncol=4, iad=3,    # mesh: 50 intervals, 4 collocation points each, re-adapted every 3 steps - unchanged for every run below, equilibrium or periodic orbit
        isp=2,                     # detect folds, branch points and Hopf bifurcations (equilibria); folds and branch points of cycles (periodic orbits) - run 5 onward overrides this to 1
        mxbf=0,                    # no automatic branch-switching - matches the real demo's own MXBF=0 exactly (every switch below is explicit)
        iads=1,                    # let Auto-07p adapt its step size automatically
        itmx=8, itnw=7, nwtn=5,    # Auto-07p's own Newton-iteration tuning constants - run 4's own forward stage onward overrides ITMX to 10
        jac=1,                     # use the analytic Jacobian above - required for this model (c.abcb's own JAC=1)
        dsmin=1e-10,               # lower bound on the (adapted) step size
        dsmax=0.1,                 # upper bound on the (adapted) step size - run 5 onward overrides this to 0.01
        rl0=-1e300, rl1=1e300,     # no bound on d - run 3 onward overrides RL1 to 10.0 once alpha becomes the primary continuation parameter
        a0=-1e300, a1=1e300,       # no bound on the solution measure
        epsl=1e-8, epsu=1e-8, epss=1e-6,  # convergence tolerances
        iid=2,                     # write regular diagnostic output to fort.9
        iplt=0,                    # report the L2-norm as the solution measure - run 2 overrides this to 1
    )

    print("Run 1: continuing the equilibrium in d...")
    settings_1 = dict(base, ips=auto.IPS_EQUILIBRIUM, ilp=1, ds=0.01, nmx=100, npr=20)
    result_1 = auto.run(
        reaction_chain, starting_point, settings_1, icu=[1], jac=make_jac([1]),
        uzstop={1: 1.0}, transpile=True,
    )
    d_columns = [("d", 0)]
    print_points(result_1.branches[0].points, d_columns)
    hb1 = next(p for p in result_1.branches[0].points if p.point_type == auto.PointType.HOPF_BIFURCATION)
    print(f"  -> first Hopf bifurcation at d = {hb1.parameters[0]:.6f}\n")

    print("Run 2: branch-switching onto the periodic orbits bifurcating from HB1...")
    icu_2 = [1, auto.PERIOD_INDEX]
    settings_2 = dict(settings_1, ips=auto.IPS_PERIODIC_ORBIT, iplt=1)
    result_2 = auto.restart(
        reaction_chain, settings_2, icu=icu_2, jac=make_jac(icu_2), thl=THL,
        restart_point=hb1, isw=auto.ISW_HOPF_TO_PERIODIC_ORBIT, source_ips=auto.IPS_EQUILIBRIUM,
        uzstop={1: 1.0}, transpile=True,
    )
    d_period_columns = [("d", 0), ("period", 1)]
    print_points(result_2.branches[0].points, d_period_columns)
    lp1_run2 = next(p for p in result_2.branches[0].points if p.point_type == auto.PointType.FOLD)
    print(f"  -> first fold of cycles at d = {lp1_run2.parameters[0]:.6f}\n")

    print("Run 3: switching to the fold-of-cycles locus (ISW=2)...")
    icu_3sw = [1, 2, auto.PERIOD_INDEX]
    settings_3sw = dict(settings_2, iplt=0, npr=10)
    starting_data_3 = auto.restart(
        reaction_chain, settings_3sw, icu=icu_3sw, jac=make_jac(icu_3sw), thl=THL,
        restart_point=lp1_run2, isw=auto.ISW_SPECIAL_POINT_LOCUS,
        uzstop={1: 1.0}, transpile=True,
    )
    d_alpha_period_columns = [("d", 0), ("alpha", 1), ("period", 2)]
    print("  generating starting data:")
    print_points(starting_data_3.branches[0].points, d_alpha_period_columns)
    seed_3 = starting_data_3.branches[0].points[-1]

    # Auto-07p's own real abcb.auto reorders icu here (icp[1:3]=[2,1]:
    # alpha, not d, becomes the primary continuation parameter) and
    # raises RL1 to 10.0 (an upper bound on alpha, not on d) before
    # continuing the same already-switched extended-system point in
    # both directions - matches limit_cycle_branch_point_locus_continuation.py's
    # own identical two-stage restart idiom.
    icu_3 = [2, 1, auto.PERIOD_INDEX]
    settings_3 = dict(settings_3sw, rl1=10.0)
    alpha_d_period_columns = [("alpha", 0), ("d", 1), ("period", 2)]

    forward_3 = auto.restart(
        reaction_chain, dict(settings_3, nmx=50), icu=icu_3, jac=make_jac(icu_3), thl=THL,
        restart_point=seed_3, isw=auto.ISW_SPECIAL_POINT_LOCUS,
        uzstop={1: 1.0}, transpile=True,
    )
    print("  forward:")
    print_points(forward_3.branches[0].points, alpha_d_period_columns)

    settings_3bw = dict(settings_3, nmx=45, ds=-settings_3sw["ds"])
    backward_3 = auto.restart(
        reaction_chain, settings_3bw, icu=icu_3, jac=make_jac(icu_3), thl=THL,
        restart_point=seed_3, isw=auto.ISW_SPECIAL_POINT_LOCUS,
        uzstop={1: 1.0}, transpile=True,
    )
    print("  backward:")
    print_points(backward_3.branches[0].points, alpha_d_period_columns)
    lp1_run3bw = next(p for p in backward_3.branches[0].points if p.point_type == auto.PointType.FOLD)
    print(f"  -> a fold along the backward locus at d = {lp1_run3bw.parameters[1]:.6f}, alpha = {lp1_run3bw.parameters[0]:.6f}\n")

    print("Run 4: switching back to ordinary cycle continuation in d...")
    # sb4 restarts from sb3 (the backward locus run above), not from
    # sw3/settings_3's own pre-negation state - it inherits *that*
    # run's own settings (including its own negated ds), the same
    # "restart point's own producing settings become the next
    # restart's own base" chaining every other multi-run example in
    # this directory already follows.
    icu_4 = [1, auto.PERIOD_INDEX]
    settings_4bw = dict(settings_3bw, npr=2, nmx=10)
    backward_4 = auto.restart(
        reaction_chain, settings_4bw, icu=icu_4, jac=make_jac(icu_4), thl=THL,
        restart_point=lp1_run3bw, isw=ISW_ORDINARY_CONTINUATION,
        uzstop={1: 1.0}, transpile=True,
    )
    print("  backward:")
    print_points(backward_4.branches[0].points, d_period_columns)
    ep1_run4bw = backward_4.branches[0].points[-1]

    settings_4fw = dict(settings_4bw, itmx=10, ds=-settings_4bw["ds"])
    forward_4 = auto.restart(
        reaction_chain, settings_4fw, icu=icu_4, jac=make_jac(icu_4), thl=THL,
        restart_point=ep1_run4bw, isw=ISW_ORDINARY_CONTINUATION,
        uzstop={1: 1.0}, transpile=True,
    )
    print("  forward:")
    print_points(forward_4.branches[0].points, d_period_columns)
    bp1_run4 = next(p for p in forward_4.branches[0].points if p.point_type == auto.PointType.BRANCH_POINT)
    print(f"  -> branch point of cycles at d = {bp1_run4.parameters[0]:.6f}\n")

    print("Run 5: switching to the branch-point-of-cycles locus (ISW=3)...")
    icu_5 = [1, 2, 3, auto.PERIOD_INDEX]
    settings_5sw = dict(settings_4fw, isp=1, ds=0.001, dsmax=0.01, nmx=50, npr=10)
    starting_data_5 = auto.restart(
        reaction_chain, settings_5sw, icu=icu_5, jac=make_jac(icu_5), thl=THL,
        restart_point=bp1_run4, isw=ISW_BRANCH_POINT_LOCUS_GENERIC,
        uzstop={1: 1.0}, transpile=True,
    )
    d_alpha_beta_period_columns = [("d", 0), ("alpha", 1), ("beta", 2), ("period", 3)]
    print("  generating starting data:")
    print_points(starting_data_5.branches[0].points, d_alpha_beta_period_columns)
    seed_5 = starting_data_5.branches[0].points[-1]

    forward_5 = auto.restart(
        reaction_chain, settings_5sw, icu=icu_5, jac=make_jac(icu_5), thl=THL,
        restart_point=seed_5, isw=ISW_BRANCH_POINT_LOCUS_GENERIC,
        uzstop={1: 1.0}, transpile=True,
    )
    print("  forward:")
    print_points(forward_5.branches[0].points, d_alpha_beta_period_columns)

    backward_5 = auto.restart(
        reaction_chain, dict(settings_5sw, ds=-settings_5sw["ds"]), icu=icu_5, jac=make_jac(icu_5), thl=THL,
        restart_point=seed_5, isw=ISW_BRANCH_POINT_LOCUS_GENERIC,
        uzstop={1: 1.0}, transpile=True,
    )
    print("  backward:")
    print_points(backward_5.branches[0].points, d_alpha_beta_period_columns)

    fig, ((eq_axes, lp_axes), (cycle_axes, bp_axes)) = plt.subplots(2, 2, figsize=(14, 12))

    diagrams.bifurcation_diagram(
        list(result_1.branches) + list(result_2.branches), x=0, y="solution_measure", ax=eq_axes,
        coloring="stability", color_list=[STABLE_COLOR, UNSTABLE_COLOR],
    )
    eq_axes.set_xlabel("d")
    eq_axes.set_title("Runs 1+2: equilibrium and its own periodic-orbit family")

    lp_branches = list(forward_3.branches) + list(backward_3.branches)
    diagrams.bifurcation_diagram(
        lp_branches, x=1, y=0, ax=lp_axes, coloring=None, color_list=["#0072B2"],
    )
    lp_axes.set_xlabel("d")
    lp_axes.set_ylabel("alpha")
    lp_axes.set_title("Run 3: fold-of-cycles locus")

    diagrams.bifurcation_diagram(
        list(backward_4.branches) + list(forward_4.branches), x=0, y="solution_measure", ax=cycle_axes,
        coloring="stability", color_list=[STABLE_COLOR, UNSTABLE_COLOR],
    )
    cycle_axes.set_xlabel("d")
    cycle_axes.set_title("Run 4: cycle continuation in d")

    bp_branches = list(forward_5.branches) + list(backward_5.branches)
    diagrams.bifurcation_diagram(
        bp_branches, x=0, y=1, ax=bp_axes, coloring=None, color_list=["#D55E00"],
    )
    bp_axes.set_xlabel("d")
    bp_axes.set_ylabel("alpha")
    bp_axes.set_title("Run 5: branch-point-of-cycles locus")

    fig.suptitle("abcb: A -> B -> C reaction, limit-cycle loci")
    plt.show()


if __name__ == "__main__":
    main()
