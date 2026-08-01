"""Continuing a homoclinic orbit to a saddle-node equilibrium, then a
whole family of related codimension-one and codimension-two homoclinic
curves branching out from it, with bifpy's Auto Python API (bifpy.auto)
- a direct port of Auto-07p's own "mtn" demo (M. Scheffer's
predator-prey model), following the real demo's own mtn.auto six-run
structure, and the first bifpy example to use run's own dat=
parameter.

Unlike saddle_homoclinic_orbit_continuation.py's own ordinary saddle
homoclinic orbit (settings["iequib"]=0, an explicit closed-form guess
supplied via starting_point), a homoclinic orbit to a *saddle-node*
equilibrium (settings["iequib"]=2 - a non-hyperbolic equilibrium sitting
exactly at its own fold) does not appear to admit a simple closed form
the way the ordinary case does. Auto-07p's own manual documents exactly
this situation (its "Starting Strategies" section, mechanism (ii)):
rather than compute a starting guess with a formula, read one in from a
plain data file - here, mtn.dat, generated ahead of time by numerically
shooting an approximate trajectory, exactly as the real demo itself
does; nothing about this reconstructs or approximates that data by any
other means. starting_point is still called (Auto-07p's own real
behaviour, not bifpy's), but only to supply parameter values - whatever
state it computes is discarded in favor of the file's own data.

The system (see demos/mtn/mtn.f90 in a local clone of the upstream
auto-07p repository for the original):

    DEM = q2^2 + hz^2
    PSIZ = 0.4*q1 / (0.6 + q1)
    PSIF = gf*q2^2 / DEM
    q1' = 0.5*q1*(1 - q1/k) - q2*PSIZ + d*k
    q2' = 0.6*PSIZ*q2 - 0.15*q2 - PSIF

is continued in k (PAR(1)) and gf (PAR(2)), with pairs of test
functions (PSI_15/PSI_16 in Runs 1-2, PSI_9/PSI_10 in Runs 3-5 -
Auto-07p's own AUTO-constant convention reserves PAR(35)/PAR(36) and
PAR(29)/PAR(30), the test function index plus 20, for their reported
values) activated via ipsi to detect where the orbit becomes
*non-central* (returning to the saddle-node along its own stable
eigenvector, a codimension-2 phenomenon), reported here via uzr, the
same way the real demo's own UZR does, without stopping the run.

Run 1 continues this non-central saddle-node homoclinic curve forward
from mtn.dat's own starting guess; Run 2 restarts from Run 1's own
first point (the seed both runs share - see
fitzhugh_nagumo_inclination_flip_continuation.py's own docstring for
what result.branches[0].points[0] means) and retraces it in the
opposite direction. Together they bracket the same non-central point
Run 1 finds on its own (labeled below as central_point) from both
sides.

Run 3 restarts from that same non-central point but switches
settings["iequib"] from 2 to 1 (an *ordinary* saddle homoclinic orbit
to the equilibrium found alongside it, no longer sitting exactly at a
fold) - "switching to the saddle homoclinic orbit", per the real
demo's own mtn.auto comment - and continues it forward, with nstab=1
set explicitly (this codimension-two-adjacent starting point can
confuse Auto-07p's own automatic manifold-dimension detection - the
same reasoning koper_van_der_pol_saddle_node_homoclinic_continuation.py's
own docstring gives for its own explicit nstab settings). Run 4
restarts from Run 3's own end point and continues the same curve back
in the reverse direction, re-finding the original non-central point
from the saddle-homoclinic side this time (a true zero of PSI_10/
PAR(30), unlike Run 3's own end point, where PSI_9/PAR(29) merely
happens to be close). Run 5 restarts from Run 2's own uzr hit (the same
non-central point Run 2 finds along its own branch, approached from the
opposite side from Run 1's) and follows an entirely different, more
dramatic saddle-homoclinic branch from there ("the other saddle
homoclinic orbit branch", per the real demo's own comment).

Run 6 restarts from the same non-central point Runs 1-4 all share, but
switches to a genuinely three-parameter continuation (icu now
including d = PAR(3), alongside k and gf), using Auto-07p's own IFIXED
AUTO-constant (see fitzhugh_nagumo_inclination_flip_continuation.py's
own docstring for what it does in general) to hold PSI_15 fixed at
(very nearly) zero while exploring this third direction - "3-parameter
continuation of non-central saddle-node homoclinic", per the real
demo's own comment - and, with ilp=1 now set (folds are a meaningful
concept in this three-parameter family, unlike the codimension-one
curves above), finds a fold (LP) of this locus along the way.

bifpy is only ever given the model's own equations and mtn.dat's own
numerical starting guess - never told where any of this structure
actually is - so recovering the same values the real installed
Auto-07p reports independently for this identical model at every
labeled point across all six runs is a genuine, non-trivial check that
dat= is working correctly, not just at Run 1's own single labeled
point (K=6.6105, GF=0.069325; see the module docstring of
tests/test_dat_input_saddle_node_homoclinic.py for that original,
narrower cross-check).

mtn.dat lives in examples/auto/data/, read-only (chmod 444) - this
example only ever opens it for reading (run's own dat=
handling copies its bytes into a fresh temporary directory; the
original is never touched).

Matches the real demo's own c.mtn.1-6 JAC=1 (an analytic Jacobian,
make_jac below, transcribed from mtn.f90's own DFDU/DFDP) rather than
falling back to Auto-07p's own finite-differenced default, and every
other AUTO-constant across all six runs, including mxbf=0 (folds and
other special points besides the ones uzr/ilp activate below are not
auto-traced anywhere in this demo).

Auto-07p's own classic interactive front end selects Run 3's, Run 5's
and Run 6's own restart points by type-and-occurrence (r1('UZ1'),
r1('UZ3'), r1('UZ1') again) across its own accumulated, session-wide
solution object, not by the numeric IRS label each c.mtn.N file happens
to carry (a vestige of how that file was originally produced,
irrelevant once an in-memory point is passed to a restart directly, as
here). The real demo's own Run 2 additionally reports a second UZ
point just a few steps after its own restart, at essentially the same
location as the point it restarted from - a restart-echo artifact, not
a genuine second zero of PSI_15/PSI_16 - so r1('UZ3') below resolves to
Run 2's own single genuine uzr hit (the third true zero of PSI_15/16
found across Runs 1-3, not the third-numbered UZ label).

Runs 4 and 6 each continue directly away from a delicate point (Run 4
from Run 3's own end point, itself close to a second, non-central
crossing; Run 6 through a fold of its own three-parameter locus) all
the way to their own fixed NMX cutoff; both diverge modestly from the
real installed Auto-07p's own final one or two points there - the same
tail-end sensitivity near a delicate restart region
koper_van_der_pol_saddle_node_homoclinic_continuation.py's own
docstring already documents for its own Run 10. Every other point
across all six runs here, including every genuinely distinctive one
(both non-central points, Run 3's and Run 5's own end points, Run 6's
own fold and uzr hit), matches to 5-7 significant digits.

Ends by plotting four curves together (Runs 1+2, Runs 3+4, Run 5 and
Run 6) with bifpy.diagrams.bifurcation_diagram, in the (k, gf) plane
every run stays in, including Run 6's own three-parameter one - x/y
select a 0-indexed position within each point's own *continued*
parameters (icu order, results.SolutionPoint.parameters), not a raw
PAR() index, so Run 6's own (k, gf) sit at positions (1, 2) there
rather than the (0, 1) every other run uses, since icu_6 leads with d
(PAR(3)) instead. mtn ships no plaut04.rc of its own, and the real
demo's own mtn.auto script never calls plot() either - the same
situation koper_van_der_pol_saddle_node_homoclinic_continuation.py's
own docstring already covers, whose own "one fixed color per curve, not
coloring="type"" reasoning (via henon_map_bifurcation_continuation.py's
own docstring) applies here too: the curves themselves, not their own
special points, are what this view exists to distinguish.

Run this example with:

    source .venv/bin/activate
    python examples/auto/saddle_node_homoclinic_continuation.py
"""

import pathlib

import matplotlib.pyplot as plt

from bifpy import auto, diagrams, results

MTN_DAT_PATH = pathlib.Path(__file__).parent / "data" / "mtn.dat"

# One fixed, deliberate color per curve (not matplotlib's own default
# cycle) - the Okabe-Ito colorblind-safe palette, matching
# koper_van_der_pol_saddle_node_homoclinic_continuation.py's own
# CURVE_COLORS.
CURVE_COLORS = {
    "non_central_saddle_node": "#0072B2",
    "saddle_homoclinic": "#D55E00",
    "other_saddle_homoclinic": "#009E73",
    "three_parameter_locus": "#CC79A7",
}


def equation(state, parameters):
    """The right-hand side of the model's two equations - see this
    module's own docstring for the system itself and what each
    parameter (k, gf, d, hz) means.
    """
    q1, q2 = state[0], state[1]
    k, gf, d, hz = parameters[0], parameters[1], parameters[2], parameters[3]
    dem = q2 ** 2 + hz ** 2
    psiz = 0.4 * q1 / (0.6 + q1)
    psif = gf * q2 ** 2 / dem
    return [
        0.5 * q1 * (1.0 - q1 / k) - q2 * psiz + d * k,
        0.6 * psiz * q2 - 0.15 * q2 - psif,
    ]


def make_jac(icu):
    """Builds the equation/jac pair's own analytic-derivative half for
    the given icu, matching mtn.f90's own DFDU/DFDP exactly - matches
    the real demo's own JAC=1. mtn.f90's own DFDP only ever supplies
    derivatives for PAR(1)-PAR(4) (k, gf, d, hz); every icu entry used
    across the six runs below that falls outside that range (the
    reserved test-function slots PAR(29)/PAR(30)/PAR(35)/PAR(36)) gets
    an all-zero column here, the same way every other example's own
    make_jac defaults an icu entry the real demo's own DFDP has no
    column for.
    """
    def jac(state, parameters):
        q1, q2 = state[0], state[1]
        k, gf, d, hz = parameters[0], parameters[1], parameters[2], parameters[3]
        dem = q2 ** 2 + hz ** 2
        psiz = 0.4 * q1 / (0.6 + q1)
        psizu1 = 0.4 * ((1.0 / (0.6 + q1)) - (q1 / (0.6 + q1) ** 2))
        psifu2 = 2.0 * gf * ((q2 / dem) - (q2 ** 3 / dem ** 2))
        d_equations_d_state = [
            [0.5 - q1 / k - q2 * psizu1, -psiz],
            [0.6 * psizu1 * q2, 0.6 * psiz - 0.15 - psifu2],
        ]
        column_by_index = {
            1: (0.5 * (q1 / k) ** 2 + d, 0.0),
            2: (0.0, -q2 ** 2 / dem),
            3: (k, 0.0),
            4: (0.0, 2.0 * hz * gf * q2 ** 2 / dem ** 2),
        }
        zero = (0.0, 0.0)
        d_equations_d_icu = [
            [column_by_index.get(index, zero)[row] for index in icu]
            for row in range(2)
        ]
        return d_equations_d_state, d_equations_d_icu
    return jac


def starting_point(state, parameters, normalized_time):
    """Sets the model's own parameter values, matching demos/mtn/mtn.f90's
    own STPNT exactly - note it never sets state either, in the real
    demo: mtn.dat supplies the whole orbit's own shape, via
    run's own dat= parameter (see main() below), not this
    function. Also sets parameters[10] (Auto-07p's reserved slot for
    the truncated orbit's own length in time - see
    bifpy.auto.HOMCONT_ORBIT_LENGTH_INDEX) and parameters[11:13]
    (Auto-07p's reserved slots for the saddle-node equilibrium's own
    initial guess - see bifpy.auto.HOMCONT_EQUILIBRIUM_STATE_INDEX,
    solved for during continuation here, since settings["iequib"]=2).
    """
    parameters[0] = 6.0            # k
    parameters[1] = 0.06729762     # gf
    parameters[2] = 0.01           # d
    parameters[3] = 0.5            # hz
    parameters[auto.HOMCONT_ORBIT_LENGTH_INDEX - 1] = 1046.178
    equilibrium_index = auto.HOMCONT_EQUILIBRIUM_STATE_INDEX - 1
    parameters[equilibrium_index] = 5.738626
    parameters[equilibrium_index + 1] = 0.5108401


def print_points(points, columns):
    for point in points:
        if point.point_type.name == "REGULAR":
            continue
        parameter_values = "  ".join(f"{name}={point.all_parameters[index]:14.8g}" for name, index in columns)
        print(f"  {point.point_type.name:<21}  label={point.label:<3}  {parameter_values}")


def main():
    base = dict(
        ips=auto.IPS_HOMCONT,      # continuing a homoclinic orbit
        ndim=2,                    # two state variables: q1 and q2
        npar=auto.HOMCONT_EQUILIBRIUM_STATE_INDEX + 1,  # must fit the equilibrium's own 2 coordinates
        nbc=0, nint=0,             # Auto-07p works these out itself for a HomCont run
        ncol=4, iad=1,             # 4 collocation points per mesh interval, re-adapted every step
        isp=0,                     # no special-point detection beyond folds/uzr
        mxbf=0,                    # no automatic branch-switching - matches every c.mtn.* file's own MXBF=0
        iads=1,                    # let Auto-07p adapt its step size automatically
        itmx=10, itnw=7, nwtn=3,   # Auto-07p's own Newton-iteration tuning constants
        jac=1,                     # use the analytic Jacobian above (make_jac) - matches the real demo's own JAC=1
        dsmin=0.001,               # matches every c.mtn.* file's own DSMIN
        rl0=-1e300, rl1=1e300,     # no bound on either free parameter
        a0=-1e300, a1=1e300,       # no bound on the solution measure
        epsl=1e-7, epsu=1e-7, epss=1e-5,  # convergence tolerances - matches every c.mtn.* file
        iid=2,                     # regular fort.9 diagnostic detail
        iplt=0,                    # report the L2-norm as the solution measure (Auto-07p's own default)
        nunstab=-1, nstab=-1,      # detect the equilibrium's own manifold dimensions automatically (overridden in Runs 3, 5)
        itwist=0,                  # not a twisted homoclinic orbit
        isw=1,                     # every run/restart below is a plain continuation, never a branch switch
    )
    k_gf_columns = [("k", 0), ("gf", 1)]

    print("Run 1: the non-central saddle-node homoclinic curve, from mtn.dat's own starting guess...")
    settings_1 = dict(base, ntst=100, nmx=30, ds=0.01, dsmax=0.05, ilp=0, iequib=2, istart=1)
    icu_1 = [1, 2, 35, 36]
    result_1 = auto.run(
        equation, starting_point, settings_1, icu=icu_1,
        jac=make_jac(icu_1), uzr={35: 0.0, 36: 0.0}, ipsi=[15, 16],
        dat=MTN_DAT_PATH,
    )
    print_points(result_1.branches[0].points, k_gf_columns + [("PAR(35)", 34), ("PAR(36)", 35)])
    central_point = next(
        p for p in result_1.branches[0].points if p.point_type == results.PointType.USER_SPECIFIED_VALUE
    )
    print(
        f"  -> non-central saddle-node homoclinic point at K={central_point.parameters[0]:.6f}, "
        f"GF={central_point.parameters[1]:.6f} (matches the real installed Auto-07p's own "
        f"K=6.610459, GF=0.069325)"
    )

    print("\nRun 2: retracing the same curve in the opposite direction (r1(1))...")
    seed_2 = result_1.branches[0].points[0]
    settings_2 = dict(base, ntst=100, nmx=40, ds=-0.01, dsmax=0.05, ilp=0, iequib=2)
    result_2 = auto.restart(
        equation, settings_2, restart_point=seed_2, isw=1,
        icu=icu_1, jac=make_jac(icu_1), uzr={35: 0.0, 36: 0.0}, ipsi=[15, 16],
    )
    print_points(result_2.branches[0].points, k_gf_columns + [("PAR(35)", 34), ("PAR(36)", 35)])
    uz_points_2 = [p for p in result_2.branches[0].points if p.point_type == results.PointType.USER_SPECIFIED_VALUE]

    print("\nRun 3: switching to IEQUIB=1, continuing the saddle homoclinic orbit forward...")
    icu_3 = [1, 2, 29, 30]
    settings_3 = dict(base, ntst=50, nmx=40, ds=0.02, dsmax=0.5, ilp=0, iequib=1, nstab=1)
    result_3 = auto.restart(
        equation, settings_3, restart_point=central_point, isw=1,
        icu=icu_3, jac=make_jac(icu_3), uzr={29: 0.0, 30: 0.0}, ipsi=[9, 10],
    )
    print_points(result_3.branches[0].points, k_gf_columns + [("PAR(29)", 28), ("PAR(30)", 29)])

    print("\nRun 4: continuing the same saddle-homoclinic curve back in reverse...")
    seed_4 = result_3.branches[0].points[-1]
    settings_4 = dict(base, ntst=50, nmx=40, ds=-0.02, dsmax=0.5, ilp=0, iequib=1)
    result_4 = auto.restart(
        equation, settings_4, restart_point=seed_4, isw=1,
        icu=icu_3, jac=make_jac(icu_3), uzr={29: 0.0, 30: 0.0}, ipsi=[9, 10],
    )
    print_points(result_4.branches[0].points, k_gf_columns + [("PAR(29)", 28), ("PAR(30)", 29)])

    print("\nRun 5: the other saddle homoclinic orbit branch, from Run 2's own uzr hit...")
    seed_5 = uz_points_2[0]
    settings_5 = dict(base, ntst=50, nmx=40, ds=-0.02, dsmax=0.5, ilp=0, iequib=1, nstab=1)
    result_5 = auto.restart(
        equation, settings_5, restart_point=seed_5, isw=1,
        icu=icu_3, jac=make_jac(icu_3), uzr={29: 0.0, 30: 0.0}, ipsi=[9, 10],
    )
    print_points(result_5.branches[0].points, k_gf_columns + [("PAR(29)", 28), ("PAR(30)", 29)])

    print("\nRun 6: 3-parameter continuation of the non-central saddle-node homoclinic point...")
    icu_6 = [3, 1, 2]
    settings_6 = dict(base, ntst=50, nmx=40, ds=0.01, dsmax=0.1, ilp=1, iequib=2)
    result_6 = auto.restart(
        equation, settings_6, restart_point=central_point, isw=1,
        icu=icu_6, jac=make_jac(icu_6), uzr={3: 0.01}, ifixed=[15],
    )
    print_points(result_6.branches[0].points, [("d", 2)] + k_gf_columns)

    fig, ax = plt.subplots(figsize=(9, 7))
    # x/y select a 0-indexed position within each point's own *continued*
    # parameters (icu order), not a raw PAR() index - icu_1/icu_3 both
    # start with [k, gf, ...] (positions 0, 1), but icu_6 = [3, 1, 2]
    # (d, k, gf), so k/gf sit at positions 1, 2 there instead.
    for name, results_for_curve, x, y in [
        ("non_central_saddle_node", (result_1, result_2), 0, 1),
        ("saddle_homoclinic", (result_3, result_4), 0, 1),
        ("other_saddle_homoclinic", (result_5,), 0, 1),
        ("three_parameter_locus", (result_6,), 1, 2),
    ]:
        branches = [branch for result in results_for_curve for branch in result.branches]
        diagrams.bifurcation_diagram(
            branches, x=x, y=y, ax=ax,
            coloring=None, color_list=[CURVE_COLORS[name]], legend=False,
        )
    ax.set_xlabel("k")
    ax.set_ylabel("gf")
    ax.set_title("mtn: saddle-node homoclinic orbit (M. Scheffer's predator-prey model)")
    handles = [
        plt.Line2D([], [], color=color, label=name.replace("_", " ").title())
        for name, color in CURVE_COLORS.items()
    ]
    ax.legend(handles=handles)
    plt.show()


if __name__ == "__main__":
    main()
