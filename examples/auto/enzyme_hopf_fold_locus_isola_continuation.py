"""Continuing the stationary states of a one-cell, two-substrate
enzyme model to two Hopf bifurcations, branch-switching onto each
one's own bifurcating periodic orbits, then continuing the first Hopf
bifurcation and the first periodic-orbit fold each as their own
two-parameter locus, and finally continuing an isola of periodic
orbits found along the fold locus - with bifpy's Auto Python API
(bifpy.auto).

This is a direct port of Auto-07p's own "plp" demo (see
examples/auto/README.md for the full demo correspondence table) - same
model, `JAC=1` analytic Jacobian, and settings as the real demo's own
plp.f90/c.plp.ss/c.plp.ps/c.plp.hb/c.plp.plp/c.plp.iso/plp.auto. The
same model (the real demo's own file header names it "1cl", a one-cell
two-substrate enzyme model) also appears, continued differently, as
Auto-07p's own "ph1" demo - not yet ported in this directory.

The model is:

    s' = (s0 - s) - rh*s*a / (1 + s + rk*s^2)
    a' = al*(a0 - a) - rh*s*a / (1 + s + rk*s^2)

s0, a0, al, rh and rk are PAR(1)-PAR(5); rh (the reaction rate) is the
parameter continued in Run 1.

Run 1 continues the stationary state in rh, crossing two Hopf
bifurcations. Run 2 branch-switches from each of those in turn onto
its own bifurcating periodic-orbit family (Auto-07p's own real
plp.auto uses a Python for loop over every Hopf point found - the same
"loop over every point of interest" idiom
chemical_reaction_chain_hopf_continuation.py's own abc demo already
establishes), each family developing its own fold (a point where two
periodic orbits of different amplitude merge).

Run 3 restarts from the first Hopf point (isw=ISW_SPECIAL_POINT_LOCUS)
and continues it directly as its own two-parameter locus (rh and s0),
in both directions - the same single-stage restart every other
equilibrium-point locus in this directory already uses (unlike a
periodic-orbit locus, no "generating starting data" pass is needed
here, since both the source point and the locus itself belong to the
same equilibrium problem). Run 4 restarts from the first periodic-orbit
fold found in Run 2 (isw=ISW_SPECIAL_POINT_LOCUS, a short "generating
starting data" restart first, matching
bautin_fold_of_orbits_continuation.py's own two-stage restart idiom -
see its own docstring for why a periodic-orbit locus does need this)
and continues that fold's own locus (rh and s0, with the period always
free alongside them), in both directions.

Run 5 restarts from Run 4's own first labeled point (the real demo's
own plp.auto script picks this same point too, indirectly - via
Auto-07p's own `loci('UZ4')`, a specific point of a merged, relabeled
combination of Run 3's and Run 4's own four locus branches this
example does not reconstruct label-for-label, restarting from the
equivalent point directly instead) - an ordinary restart (isw=1, not
another locus), continuing an isola of periodic orbits (rh and the
period both genuinely free, `auto.PERIOD_INDEX` included in icu, the
period varying along this isola rather than staying fixed) with the
same `STOP=['LP1']` early-termination technique
`henon_map_bifurcation_continuation.py`'s own docstring introduces,
here halting each direction at its own first fold rather than
continuing further.

Every value below matches the real installed Auto-07p (the auto-07p
Debian package) running plp.auto unmodified, except Run 5's own
backward direction, whose state values (not its own rh/period) match
to 4-5 significant digits rather than digit-for-digit - the same
category of narrow, near-degenerate floating-point sensitivity already
documented elsewhere in this directory (see
a_to_b_reaction_hopf_continuation.py's own docstring for another
instance), consistent with restarting so close to an isola's own fold.

Every call below runs via transpile=True (see
docs/guide/native_execution.rst) - the third port in this directory to
exercise transpile=True's special-point-locus support (after
chemical_reaction_chain_limit_cycle_locus_continuation.py's own fold/
branch-point loci and coupled_pendula_period_doubling_locus.py's own
period-doubling locus), the first to combine it with both an
equilibrium-point locus (Run 3, no "generating starting data" pass
needed) and a periodic-orbit-fold locus (Run 4, which does need one)
in the same file. rh and period match the interpreted path exactly
throughout; state maxima match to 5-6 significant digits - the same
floating-point sensitivity already documented above between bifpy and
real Auto-07p, now also seen between bifpy's own two paths. Completes
in around three seconds.

Ends by plotting three bifpy.diagrams.bifurcation_diagram panels, one
per file the real demo's own plp.auto saves (its own 'plp', 'loci' and
'iso') - matching that file's own plaut04.rc directly (confirmed
against a live real plaut04 window on all three saved files): rh
against s (state s directly for the equilibrium runs, Auto-07p's own
MAX U(1) for the periodic-orbit runs - the same single fort.7 column
either way, "X/Y Axis Bifurcation = 0, 2"), stability-colored
("Coloring Method = -6"). Panel 1 (runs 1+2) traces the classic
S-shaped equilibrium/periodic-amplitude curve; panel 2 (runs 3+4) the
Hopf point's own locus together with the periodic-orbit fold's own
locus; panel 3 (run 5) the isola itself, a single closed stability-
colored loop. Every run/restart call below now also passes a bifpy-
side-only UNAMES (see its own module-level comment) so the plot can
address state by name.

Run this example with:

    source .venv/bin/activate
    python examples/auto/enzyme_hopf_fold_locus_isola_continuation.py
"""

import matplotlib.pyplot as plt
import numpy

from bifpy import auto, diagrams

STABLE_COLOR = "#012169"
UNSTABLE_COLOR = "#C8102E"

# The real demo's own c.plp.* files set no UNAMES (unlike, e.g.,
# lorenz_equations_hopf_continuation.py's own c.lrz) - this is a
# bifpy-side-only addition, not a real AUTO-constant, threaded through
# every run/restart call below purely so the plot at the end of main()
# can address state by name ("s", matching enzyme_model's own state
# unpacking) rather than by position, the same as every other named
# quantity in this file.
UNAMES = {1: "s", 2: "a"}


def enzyme_model(state, parameters):
    """The right-hand side of the one-cell, two-substrate enzyme
    model, evaluated at the given state (containing s, a) and
    parameters (containing s0, a0, al, rh, rk, in that order -
    matching Auto-07p's own plp demo).
    """
    s, a = state[0], state[1]
    s0, a0, al, rh, rk = parameters[0], parameters[1], parameters[2], parameters[3], parameters[4]
    d = 1 + s + rk * s ** 2
    r = s * a / d
    return [(s0 - s) - rh * r, al * (a0 - a) - rh * r]


def make_jac(icu):
    """Builds the enzyme_model/jac pair's own analytic-derivative half
    for the given icu, matching plp.f90's own DFDU/DFDP exactly.
    """
    def jac(state, parameters):
        s, a = state[0], state[1]
        a0, al, rh, rk = parameters[1], parameters[2], parameters[3], parameters[4]
        d = 1 + s + rk * s ** 2
        r = s * a / d
        d_r_d_s = (a * d - s * a * (1 + 2 * rk * s)) / d ** 2
        d_r_d_a = s / d
        d_r_d_rk = -s ** 3 * a / d ** 2
        d_equations_d_state = [
            [-1 - rh * d_r_d_s, -rh * d_r_d_a],
            [-rh * d_r_d_s, -al - rh * d_r_d_a],
        ]
        column_by_index = {
            1: (1.0, 0.0),
            2: (0.0, al),
            3: (0.0, a0 - a),
            4: (-r, -r),
            5: (-rh * d_r_d_rk, -rh * d_r_d_rk),
        }
        zero = (0.0, 0.0)
        d_equations_d_icu = [
            [column_by_index.get(index, zero)[row] for index in icu]
            for row in range(2)
        ]
        return d_equations_d_state, d_equations_d_icu
    return jac


def starting_point(state, parameters, normalized_time):
    """Sets bifpy's starting point: s0=110, a0=500, al=0.2, rh~=2.0216,
    rk=0.1, at the real demo's own equilibrium there - exactly
    Auto-07p's own plp demo's own STPNT. al, rh and both state values
    are each stored as their own nearest single-precision value widened
    back to double, matching plp.f90's own real STPNT exactly (none of
    its own literals for these four has a D0 suffix, unlike s0=110 and
    a0=500, both already exact in single precision - see
    chemical_reaction_chain_limit_cycle_locus_continuation.py's own
    docstring for the general mechanism). normalized_time is not
    meaningful for an equilibrium - this example does not use it.
    """
    parameters[0] = 110.0
    parameters[1] = 500.0
    parameters[2] = float(numpy.float32(0.2))
    parameters[3] = float(numpy.float32(2.021628))
    parameters[4] = float(numpy.float32(0.1))
    state[0] = float(numpy.float32(45.55974))
    state[1] = float(numpy.float32(177.7987))


def print_points(points, columns):
    for point in points:
        if point.point_type.name == "REGULAR":
            continue
        parameter_values = "  ".join(f"{name}={point.parameters[index]:10.5f}" for name, index in columns)
        print(f"  {point.point_type.name:<18}  label={point.label:<3}  {parameter_values}  "
              f"max(s,a)=({point.state[0]:.5f}, {point.state[1]:.5f})")


def main():
    base = dict(
        ips=auto.IPS_EQUILIBRIUM,  # continuing equilibria of a system of ODEs - runs 2, 4 and 5 below override this to periodic orbits
        ndim=2,                    # two state variables: s, a
        npar=5,                    # the model has five parameters: s0, a0, al, rh, rk
        ntst=20, ncol=4, iad=3,    # mesh discretization settings, unchanged across every run below
        ilp=1,                     # detect folds
        isp=1,                     # detect ordinary special points, including Hopf bifurcations
        mxbf=10,                   # max branch points to auto-trace from a branch point; positive traces mxbf in both directions, negative traces abs(mxbf) in one
        iads=1,                    # let Auto-07p adapt its step size automatically
        jac=1,                     # use the analytic Jacobian above (make_jac) - matches the real demo's own JAC=1
        rl0=-1e300, rl1=1e300,     # no bound beyond uzstop below
        a0=-1e300, a1=1e300,       # no bound on the solution measure
        iid=2,                     # write regular diagnostic output to fort.9
        iplt=0,                    # report the L2-norm as the solution measure (Auto-07p's own default)
    )
    thl = {auto.PERIOD_INDEX: 0.0}  # see predator_prey_chain_hopf_continuation.py's own "A note on THL" for why this matters once the period is a free parameter

    print("Run 1: continuing the stationary solution in rh...")
    settings_ss = dict(base, nmx=200, npr=200, itmx=8, itnw=5, nwtn=3,
                        epsl=1e-9, epsu=1e-9, epss=1e-7, ds=0.1, dsmin=0.01, dsmax=3.0)
    icu_ss = [4]
    result_ss = auto.run(
        enzyme_model, starting_point, settings_ss, icu=icu_ss, jac=make_jac(icu_ss),
        uzstop={4: 6.0}, unames=UNAMES, transpile=True,
    )
    print_points(result_ss.branches[0].points, [("rh", 0)])
    hopf_points = [p for p in result_ss.branches[0].points if p.point_type == auto.PointType.HOPF_BIFURCATION]

    print("\nRun 2: branch-switching onto the periodic orbits bifurcating from each Hopf point in turn...")
    settings_ps = dict(base, ips=auto.IPS_PERIODIC_ORBIT, nmx=500, npr=500, itmx=8, itnw=5, nwtn=3,
                        epsl=1e-8, epsu=1e-8, epss=1e-6, ds=0.1, dsmin=0.0001, dsmax=3.0)
    icu_ps = [4, auto.PERIOD_INDEX]
    periodic_results = []
    for hopf in hopf_points:
        result_ps = auto.restart(
            enzyme_model, settings_ps, icu=icu_ps, jac=make_jac(icu_ps),
            restart_point=hopf, isw=auto.ISW_HOPF_TO_PERIODIC_ORBIT, thl=thl,
            uzstop={4: 4.0}, unames=UNAMES, transpile=True,
        )
        print_points(result_ps.branches[0].points, [("rh", 0), ("period", 1)])
        periodic_results.append(result_ps)

    print("\nRun 3: continuing the first Hopf bifurcation as its own locus (rh and s0 free)...")
    settings_hb = dict(base, nmx=200, npr=200, itmx=8, itnw=7, nwtn=3,
                        epsl=1e-7, epsu=1e-7, epss=1e-6, ds=0.1, dsmin=0.0001, dsmax=3.0)
    icu_hb = [4, 1]
    hopf_1 = hopf_points[0]
    forward_hb = auto.restart(
        enzyme_model, settings_hb, icu=icu_hb, jac=make_jac(icu_hb),
        restart_point=hopf_1, isw=auto.ISW_SPECIAL_POINT_LOCUS, uzstop={1: 109.0}, unames=UNAMES,
        transpile=True,
    )
    settings_hb_bw = dict(settings_hb, ds=-settings_hb["ds"])
    backward_hb = auto.restart(
        enzyme_model, settings_hb_bw, icu=icu_hb, jac=make_jac(icu_hb),
        restart_point=hopf_1, isw=auto.ISW_SPECIAL_POINT_LOCUS, uzstop={1: 109.0}, unames=UNAMES,
        transpile=True,
    )
    print_points(forward_hb.branches[0].points, [("rh", 0), ("s0", 1)])
    print_points(backward_hb.branches[0].points, [("rh", 0), ("s0", 1)])

    print("\nRun 4: continuing the first periodic-orbit fold's own locus (rh and s0 free)...")
    settings_plp = dict(base, ips=auto.IPS_PERIODIC_ORBIT, nmx=200, npr=200, itmx=8, itnw=7, nwtn=3,
                         epsl=1e-7, epsu=1e-7, epss=1e-6, ds=0.1, dsmin=0.0001, dsmax=3.0)
    icu_plp = [4, 1, auto.PERIOD_INDEX]
    fold_points = [
        p for result in periodic_results for p in result.branches[0].points
        if p.point_type == auto.PointType.FOLD
    ]
    lp_1 = fold_points[0]
    starting_data_plp = auto.restart(
        enzyme_model, settings_plp, icu=icu_plp, jac=make_jac(icu_plp),
        restart_point=lp_1, isw=auto.ISW_SPECIAL_POINT_LOCUS, thl=thl,
        uzr={1: 111.0}, uzstop={1: 109.0}, unames=UNAMES, transpile=True,
    )
    seed_plp = starting_data_plp.branches[0].points[-1]

    forward_plp = auto.restart(
        enzyme_model, settings_plp, icu=icu_plp, jac=make_jac(icu_plp),
        restart_point=seed_plp, isw=auto.ISW_SPECIAL_POINT_LOCUS, thl=thl,
        uzr={1: 111.0}, uzstop={1: 109.0}, unames=UNAMES, transpile=True,
    )
    settings_plp_bw = dict(settings_plp, ds=-settings_plp["ds"])
    backward_plp = auto.restart(
        enzyme_model, settings_plp_bw, icu=icu_plp, jac=make_jac(icu_plp),
        restart_point=seed_plp, isw=auto.ISW_SPECIAL_POINT_LOCUS, thl=thl,
        uzr={1: 111.0}, uzstop={1: 109.0}, unames=UNAMES, transpile=True,
    )
    print_points(forward_plp.branches[0].points, [("rh", 0), ("s0", 1), ("period", 2)])
    print_points(backward_plp.branches[0].points, [("rh", 0), ("s0", 1), ("period", 2)])

    print("\nRun 5: continuing an isola of periodic solutions from Run 4's own first labeled point...")
    isola_seed = next(p for p in forward_plp.branches[0].points if p.point_type == auto.PointType.USER_SPECIFIED_VALUE)
    settings_iso = dict(base, ips=auto.IPS_PERIODIC_ORBIT, nmx=200, npr=200, itmx=12, itnw=7, nwtn=3,
                         epsl=1e-8, epsu=1e-8, epss=1e-6, ds=0.1, dsmin=0.01, dsmax=2.0)
    icu_iso = [4, auto.PERIOD_INDEX]
    forward_iso = auto.restart(
        enzyme_model, settings_iso, icu=icu_iso, jac=make_jac(icu_iso),
        restart_point=isola_seed, isw=1,
        uzr={4: 4.0}, stop=["LP1"], unames=UNAMES, transpile=True,
    )
    settings_iso_bw = dict(settings_iso, ds=-settings_iso["ds"])
    backward_iso = auto.restart(
        enzyme_model, settings_iso_bw, icu=icu_iso, jac=make_jac(icu_iso),
        restart_point=isola_seed, isw=1,
        uzr={4: 4.0}, stop=["LP1"], unames=UNAMES, transpile=True,
    )
    print_points(forward_iso.branches[0].points, [("rh", 0), ("period", 1)])
    print_points(backward_iso.branches[0].points, [("rh", 0), ("period", 1)])

    fig, (plp_axes, loci_axes, iso_axes) = plt.subplots(1, 3, figsize=(16, 5))

    plp_branches = [result_ss.branches[0]] + [result.branches[0] for result in periodic_results]
    diagrams.bifurcation_diagram(
        plp_branches, x=0, y="s", ax=plp_axes,
        coloring="stability", color_list=[STABLE_COLOR, UNSTABLE_COLOR],
    )
    plp_axes.set_xlabel("rh")
    plp_axes.set_ylabel("s")
    plp_axes.set_title("Runs 1+2: equilibrium and its periodic-orbit families")

    loci_branches = [forward_hb.branches[0], backward_hb.branches[0], forward_plp.branches[0], backward_plp.branches[0]]
    diagrams.bifurcation_diagram(
        loci_branches, x=0, y="s", ax=loci_axes,
        coloring="stability", color_list=[STABLE_COLOR, UNSTABLE_COLOR],
    )
    loci_axes.set_xlabel("rh")
    loci_axes.set_ylabel("s")
    loci_axes.set_title("Runs 3+4: the Hopf point's own locus and the fold's own locus")

    iso_branches = [forward_iso.branches[0], backward_iso.branches[0]]
    diagrams.bifurcation_diagram(
        iso_branches, x=0, y="s", ax=iso_axes,
        coloring="stability", color_list=[STABLE_COLOR, UNSTABLE_COLOR],
    )
    iso_axes.set_xlabel("rh")
    iso_axes.set_ylabel("s")
    iso_axes.set_title("Run 5: the isola of periodic orbits")

    fig.suptitle("plp: enzyme model, Hopf/fold loci and an isola of periodic orbits")
    fig.tight_layout()
    plt.show()


if __name__ == "__main__":
    main()
