"""Locating and continuing a primary family of homoclinic orbits, a
saddle-node homoclinic bifurcation, and several codimension-two and
codimension-three points along the way (inclination flips, saddle-node
homoclinic transitions, a near-Bogdanov-Takens approach, a figure-of-
eight transformation) in Koper's extended Van der Pol model, with
bifpy's Auto Python API (bifpy.auto).

This is a direct port of Auto-07p's own "kpr" demo (see
examples/auto/README.md for the full demo correspondence table) - same
model, parameters, and settings as the real demo's own kpr.f90/
c.kpr.1-13, following its own kpr.auto thirteen-run structure and the
manual's own dedicated "kpr" chapter (which supplies numeric ground
truth for nearly every run below, separate from - and consistent
with - the real installed Auto-07p this port is actually verified
against) closely.

The model (Koper, 1995) is

    x' = (1/eps_1) * (k*y - x^3 + 3*x - lambda)
    y' = x - 2*y + z
    z' = y - z

with eps_1 = 0.1 fixed (built into the equation as PAR(3) = 1/eps_1,
not itself eps_1) and eps_2 = 1 fixed (not a free parameter at all).
Like fitzhugh_nagumo_shilnikov_branch_switching_continuation.py's own
`fnb`, this uses HomCont's `IEQUIB=1` (the default: the equilibrium is
solved for during continuation, starting from an initial guess) for
every run except Run 8, which uses `IEQUIB=2` (a homoclinic orbit to a
*saddle-node* equilibrium, a genuinely new value for this directory -
see the manual's own "IEQUIB" section).

Runs 1-3 build a starting homoclinic-orbit-plus-adjoint solution
exactly the way fitzhugh_nagumo_shilnikov_branch_switching_continuation.py's
own Runs 1, 2-3 (collapsed here into a single Run 2, since this model's
own bundled starting guess is already close enough that no separate
"grow the truncated length in two stages" split is needed) and Run 5
do: a homotopy start (`ISTART=3`) growing the truncated orbit's own
length while a dummy parameter (`PAR(17)`) is driven to zero, then
further growing that length to `T=60`(`PAR(11)`, `ICP=[11, 1]`, `lambda`
along for the ride), then a single dummy Newton step (`ITWIST`/`ISTART`
both set to 1 - Auto-07p's own manual: "generates a trivial guess for
the adjoint equations... only a single Newton step... is required")
using `PAR(11)` itself as the (mildly-affecting, not perfectly
"trivial") free parameter, rather than an otherwise-unused slot.

Run 4 continues the homoclinic orbit plus its own adjoint in `lambda`
and `k` (`PAR(1)`, `PAR(2)`), monitoring three HomCont test functions
at once (`ipsi=[9, 10, 13]` - two "local bifurcation" conditions and
an inclination flip), finding *two* genuine inclination-flip points
(`uzr={..., 33: 0.0}`, both true zeros of `PAR(33)`) before reaching
its own `NMX=50` end point, where `PAR(29)` (test function 9) happens
to be close to zero too - a non-central saddle-node homoclinic point,
picked up again in Run 7. Run 5 restarts from Run 4's own first point
(the seed both runs share - see
fitzhugh_nagumo_inclination_flip_continuation.py's own docstring for
what `some_result()[0]` means and why `result.branches[0].points[0]`
reproduces it) and retraces the same branch in the opposite direction,
approaching (but not accurately resolving - the manual is explicit
about this) a Bogdanov-Takens point.

Run 6 restarts from Run 2's own *first end point* (`'EP1'` - the same
type-and-occurrence selection `'UZ1'` already uses throughout this
sweep, just for a different Auto-07p point type; `result.branches[0]`'s
own first `PointType.END_POINT`, not its first `USER_SPECIFIED_VALUE`)
and grows the truncated orbit's own length much further, to `T=1000`
(`ITWIST` turned back off - no longer interested in the adjoint/
inclination flips for a while). `PAR(11)` needs its own `thl` weight
(`{11: 0.01}`) threaded through here exactly the way
plant_bursting_nerve_cell_continuation.py's own `ppp` demo already
established is necessary whenever a HomCont "period"-like reserved
parameter is itself in `icu` - omitting it would silently diverge a
few steps in.

Run 7 restarts from Run 6's own first `uzr` hit and recomputes the
family of homoclinic orbits (now with a much longer truncated
interval) in `lambda`/`k` again, this time locating the genuine
saddle-node homoclinic point directly as a `uzr` hit (a true zero of
`PAR(29)`, unlike Run 4's own merely-close-at-its-endpoint value).

Run 8 switches to `IEQUIB=2` and continues the *central* saddle-node
homoclinic curve from that point, activating two more test functions
specific to saddle-node homoclinic orbits (`ipsi=[15, 16]`) - a second
non-central saddle-node point (a zero of `PAR(36)`, test function 16)
is found partway through. Run 9 restarts from there and continues the
resulting "big" homoclinic orbit (`NSTAB=2` set explicitly here, and
in Runs 12-13 below - the manual's own note, and
`bifpy.auto._capi`'s own `NUNSTAB`/`NSTAB` docstring, on why
auto-detection can misfire started from a saddle-node-adjacent point)
through a long run (`NMX=500`) that approaches `lambda=0`, a
figure-of-eight transformation of the homoclinic orbit (a genuine
symmetry of this particular model at that value).

Runs 10 and 11 each continue one of Run 4's own two inclination-flip
points in a third parameter (`epsilon = PAR(3) = 1/eps_1`, freed for
the first time), using Auto-07p's own `IFIXED` AUTO-constant (see
fitzhugh_nagumo_inclination_flip_continuation.py's own docstring for
what it does in general) to hold the inclination-flip test function
fixed at whatever value it already had at the restart point - not
literally re-driven to exact zero, just held constant, which matters
little in practice since a genuine prior `uzr` crossing already leaves
it extremely close to zero. Each finds its own codimension-three point
(a second test function, `PAR(29)`, additionally reaching zero) where
the inclination-flip curve meets the saddle-node-homoclinic curve.

Runs 12 and 13 instead continue *the saddle-node homoclinic points
themselves* (Run 7's and Run 8's own, respectively) in the same third
parameter, using `IFIXED=[9]` (holding test function 9 fixed instead)
- unlike Runs 10-11, neither the fixed test function's own parameter
nor any other reserved slot needs to appear in `icu` here at all: the
three real model parameters (`lambda`, `k`, `epsilon`) already supply
enough free parameters on their own to balance the one extra equation
`IFIXED` adds.

Every value below matches the real installed Auto-07p (the auto-07p
Debian package, a somewhat dated build - see below) running kpr.auto
unmodified to 5-7 significant digits throughout twelve of the thirteen
runs, at every labeled point along the way, including every
codimension-two/-three point discussed above and in the manual's own
"kpr" chapter - the best-behaved of this directory's harder HomCont
ports so far, and none of its own `uzr`/`ifixed` selections needed any
of the fragile-restart-point investigation korteweg_de_vries_three_
homoclinic_orbit_continuation.py's own Run 4 or fitzhugh_nagumo_
inclination_flip_continuation.py's own Runs 9/11 needed. Needed no new
bifpy feature work: `IEQUIB=2` and `NSTAB` set explicitly are both,
like every other HomCont AUTO-constant this sweep has exercised,
already plain settings pass-throughs.

Run 10 (continuing the first inclination flip toward its own
codimension-three point, arguably the single most delicate point in
this whole demo) matches closely at its own first `uzr` hit (6-7
significant digits) but ends in a genuine `ABNORMAL_TERMINATION` one
step before the *installed* real Auto-07p's own final, ordinary point.
This one has an identified, confirmed cause, not just "tail-end
sensitivity": Auto-07p's own `mesh.f90` (the routine that re-adapts
the mesh every step, `IAD=1`, used throughout this whole demo) changed
its own linear-interpolation formula in March 2024 (commit `cb5dd461`,
"mesh: use closest point for linear time interpolation" - a genuine,
deliberate floating-point-accuracy improvement, not a bug fix) in a
way that happens to tip this already-marginal Newton corrector from
"just barely converges" to "just barely doesn't", one step later, at
this exact point - confirmed directly by bisecting the reference git
clone's own commit history (checking out each candidate commit,
rebuilding, and re-running `kpr.auto` against each one) down to this
single commit. Run through the *current* reference git clone (rebuilt
from source at its own `HEAD`, which includes this change - not the
older installed Debian package, which predates it), real Auto-07p's
own Run 10 now stops early too, and its own stopping point
(lambda=0.103479, k=-2.48794, epsilon=0.563779) matches this port's
own `ABNORMAL_TERMINATION` point (lambda=0.104136, k=-2.488878,
epsilon=0.563749) far more closely - 4-6 significant digits - than it
ever matched the older installed package's own different, further-
converged final point (lambda=0.094994). This port's own value was a
correct, faithful reproduction of Auto-07p's continuation all along;
the ground truth it was originally checked against had simply gone
stale by the time of that comparison.

Ends by plotting four curves together (Runs 4+5, 7, 8 and 9 - not
Runs 1-3, 6, 10-13, each either a precursor/setup run or continued in
a third parameter epsilon rather than staying in the shared lambda/k
plane the other four live in) with bifpy.diagrams.bifurcation_diagram,
in the (lambda, k) plane those four curves themselves live in. kpr
ships no plaut04.rc of its own, and the real demo's own kpr.auto
script never calls plot() either - the same situation
fitzhugh_nagumo_inclination_flip_continuation.py's own docstring
already covers. Runs 4 and 5 share one seed point and trace the same
inclination-flip curve in opposite directions (see this module's own
docstring above), so they share one color; Runs 7, 8 and 9 each get
their own (see CURVE_COLORS below) - the same "one fixed color per
curve, not coloring="type"" reasoning
henon_map_bifurcation_continuation.py's own docstring already
explains. Uses coloring=None rather than "type" for the same reason:
the curves themselves, not their own special points, are what this
view exists to distinguish.

Run this example with:

    source .venv/bin/activate
    python examples/auto/koper_van_der_pol_saddle_node_homoclinic_continuation.py
"""

import matplotlib.pyplot as plt

from bifpy import auto, diagrams

# One fixed, deliberate color per curve (not matplotlib's own default
# cycle) - the Okabe-Ito colorblind-safe palette, matching
# henon_map_bifurcation_continuation.py's own LOCUS_COLORS.
CURVE_COLORS = {
    "inclination_flip": "#0072B2",
    "saddle_node_homoclinic": "#D55E00",
    "central_saddle_node": "#009E73",
    "big_homoclinic": "#CC79A7",
}


def koper_van_der_pol(state, parameters):
    """Koper's extended Van der Pol model's own right-hand side -
    matching kpr.f90's own FUNC exactly. state holds (x, y, z);
    parameters holds (lambda, k, epsilon = 1/eps_1), then Auto-07p's
    own HomCont bookkeeping.
    """
    x, y, z = state[0], state[1], state[2]
    lam, k, inv_eps1 = parameters[0], parameters[1], parameters[2]
    return [
        inv_eps1 * (k * y - x ** 3 + 3.0 * x - lam),
        x - 2.0 * y + z,
        y - z,
    ]


def make_jac(icu):
    """Builds koper_van_der_pol's own analytic-derivative pair for the
    given icu, matching kpr.f90's own DFDU/DFDP exactly: DFDP only
    ever has nonzero entries for lambda, k and epsilon (PAR(1-3)) -
    every other icu entry used across the thirteen runs below (2, 3,
    10, 17, 29, 30, 33, 35, 36 - HomCont's own reserved bookkeeping
    slots) gets an all-zero column here too, exactly matching kpr.f90's
    own DFDP, which never computes anything for them either.
    """
    def jac(state, parameters):
        x, y = state[0], state[1]
        lam, k, inv_eps1 = parameters[0], parameters[1], parameters[2]
        d_equations_d_state = [
            [inv_eps1 * (-3.0 * x ** 2 + 3.0), inv_eps1 * k, 0.0],
            [1.0, -2.0, 1.0],
            [0.0, 1.0, -1.0],
        ]
        column_by_index = {
            1: (-inv_eps1, 0.0, 0.0),
            2: (inv_eps1 * y, 0.0, 0.0),
            3: (k * y - x ** 3 + 3.0 * x - lam, 0.0, 0.0),
        }
        zero = (0.0, 0.0, 0.0)
        d_equations_d_icu = [
            [column_by_index.get(index, zero)[row] for index in icu]
            for row in range(3)
        ]
        return d_equations_d_state, d_equations_d_icu

    return jac


def starting_point(state, parameters, normalized_time):
    """Sets lambda=-1.851185124, k=-0.15, epsilon=10.0 (1/eps_1),
    Auto-07p's own reserved truncated-orbit-length parameter
    (PAR(11)) to 0.1, an initial guess of (-0.9591016, -0.9591016,
    -0.9591016) for the equilibrium being solved for (PAR(12)-PAR(14),
    IEQUIB=1's own convention), and the homotopy method's own
    epsilon_0=-1e-5 at PAR(15) - matching kpr.f90's own STPNT exactly.
    """
    parameters[0] = -1.851185124
    parameters[1] = -0.15
    parameters[2] = 10.0
    orbit_length_index = auto.HOMCONT_ORBIT_LENGTH_INDEX - 1
    parameters[orbit_length_index] = 0.1
    equilibrium_index = auto.HOMCONT_EQUILIBRIUM_STATE_INDEX - 1
    parameters[equilibrium_index] = -0.9591016
    parameters[equilibrium_index + 1] = -0.9591016
    parameters[equilibrium_index + 2] = -0.9591016
    parameters[equilibrium_index + 3] = -0.00001


def print_points(points, columns):
    for point in points:
        if point.point_type.name == "REGULAR":
            continue
        parameter_values = "  ".join(f"{name}={point.all_parameters[index]:14.8g}" for name, index in columns)
        print(f"  {point.point_type.name:<21}  label={point.label:<3}  {parameter_values}")


def main():
    base = dict(
        ips=auto.IPS_HOMCONT,      # HomCont: continuing a homoclinic orbit
        ndim=3,                    # three state variables: x, y, z
        npar=15,                   # matches every c.kpr.* file's own NPAR=15
        nbc=0, nint=0,             # HomCont's own machinery supplies the boundary/integral conditions a homoclinic orbit needs
        ilp=0,                     # folds are not exercised by this example
        ncol=4, iad=1,             # 4 collocation points per mesh interval, re-adapted every step
        isp=0,                     # detect no special points beyond folds
        mxbf=0,                    # no automatic branch-switching
        iads=1,                    # let Auto-07p adapt its step size automatically
        itmx=10, itnw=7, nwtn=3,   # Auto-07p's own Newton-iteration tuning constants
        jac=1,                     # use the analytic Jacobian above - matches the real demo's own JAC=1
        rl0=-1e300, rl1=1e300,     # no bound on any free parameter
        a0=-1e300, a1=1e300,       # no bound on the solution measure
        iplt=0,                    # report the L2-norm as the solution measure (Auto-07p's own default)
        nunstab=-1, nstab=-1,      # detect the equilibrium's own stable/unstable manifold dimensions automatically (overridden in Runs 9, 12, 13)
        iequib=1,                  # the equilibrium is solved for during continuation (overridden to 2 in Run 8)
        isw=1,                     # every run/restart below widens icu, never a branch switch
        iid=2,                     # matches most c.kpr.* files' own IID=2 (overridden to 3 in Runs 7, 8, 10)
        epsl=1e-7, epsu=1e-7, epss=1e-5,  # matches every c.kpr.* file's own convergence tolerances
        dsmin=0.001,
    )
    lambda_k_columns = [("lambda", 0), ("k", 1)]

    print("Run 1: homotopy start from the unstable manifold (ISTART=3)...")
    settings_1 = dict(base, ntst=15, nmx=35, npr=100, ds=0.1, dsmax=2.0, itwist=0, istart=3)
    icu_1 = [11, 17]
    result_1 = auto.run(
        koper_van_der_pol, starting_point, settings_1,
        icu=icu_1, jac=make_jac(icu_1), uzr={17: 0.0},
    )
    print_points(result_1.branches[0].points, [("period", auto.HOMCONT_ORBIT_LENGTH_INDEX - 1), ("PAR(17)", 16)])
    uz_points_1 = [p for p in result_1.branches[0].points if p.point_type == auto.PointType.USER_SPECIFIED_VALUE]
    seed_2 = uz_points_1[0]

    print("\nRun 2: growing the truncated orbit's own length to T=60...")
    settings_2 = dict(base, ntst=15, nmx=50, npr=100, ds=0.1, dsmax=2.0, itwist=0, istart=3)
    icu_2 = [11, 1]
    result_2 = auto.restart(
        koper_van_der_pol, settings_2,
        restart_point=seed_2, isw=1,
        icu=icu_2, jac=make_jac(icu_2), uzr={11: 60.0},
    )
    print_points(result_2.branches[0].points, [("period", auto.HOMCONT_ORBIT_LENGTH_INDEX - 1)] + lambda_k_columns)
    uz_points_2 = [p for p in result_2.branches[0].points if p.point_type == auto.PointType.USER_SPECIFIED_VALUE]
    seed_3 = uz_points_2[0]

    print("\nRun 3: turning on ITWIST and taking a single Newton step for the adjoint...")
    settings_3 = dict(base, ntst=15, nmx=2, npr=100, ds=0.1, dsmax=2.0, itwist=1, istart=1)
    icu_3 = [11, 1]
    result_3 = auto.restart(
        koper_van_der_pol, settings_3,
        restart_point=seed_3, isw=1,
        icu=icu_3, jac=make_jac(icu_3), uzr={},
    )
    print_points(result_3.branches[0].points, [("period", auto.HOMCONT_ORBIT_LENGTH_INDEX - 1)] + lambda_k_columns)
    seed_4 = next(
        point for point in reversed(result_3.branches[0].points)
        if point.point_type.name not in ("REGULAR", "ABNORMAL_TERMINATION")
    )

    print("\nRun 4: continuing the homoclinic orbit plus its own adjoint in lambda, k...")
    test_function_columns = lambda_k_columns + [("PAR(10)", 9), ("PAR(29)", 28), ("PAR(30)", 29), ("PAR(33)", 32)]
    settings_4 = dict(base, ntst=25, nmx=50, npr=50, ds=0.1, dsmin=0.01, dsmax=0.2, itwist=1, istart=1)
    icu_4 = [1, 2, 10, 29, 30, 33]
    result_4 = auto.restart(
        koper_van_der_pol, settings_4,
        restart_point=seed_4, isw=1,
        icu=icu_4, jac=make_jac(icu_4), ipsi=[9, 10, 13],
        uzr={29: 0.0, 30: 0.0, 33: 0.0},
    )
    print_points(result_4.branches[0].points, test_function_columns)
    uz_points_4 = [p for p in result_4.branches[0].points if p.point_type == auto.PointType.USER_SPECIFIED_VALUE]
    inclination_flip_1 = uz_points_4[0]
    inclination_flip_2 = uz_points_4[1]

    print("\nRun 5: continuing the same branch in the opposite direction, toward a Bogdanov-Takens point...")
    seed_5 = next(
        point for point in result_4.branches[0].points
        if point.point_type.name not in ("REGULAR", "ABNORMAL_TERMINATION")
    )
    settings_5 = dict(base, ntst=25, nmx=50, npr=50, ds=-0.1, dsmin=0.01, dsmax=0.2, itwist=1, istart=1)
    result_5 = auto.restart(
        koper_van_der_pol, settings_5,
        restart_point=seed_5, isw=1,
        icu=icu_4, jac=make_jac(icu_4), ipsi=[9, 10, 13],
        uzr={29: 0.0, 30: 0.0, 33: 0.0},
    )
    print_points(result_5.branches[0].points, test_function_columns)

    print("\nRun 6: growing the truncated orbit's own length further, to T=1000...")
    seed_6 = next(p for p in result_2.branches[0].points if p.point_type == auto.PointType.END_POINT)
    settings_6 = dict(
        base, ntst=45, nmx=40, npr=100,
        ds=0.5, dsmin=0.01, dsmax=5.0, itwist=0, istart=1,
    )
    icu_6 = [11, 2]
    result_6 = auto.restart(
        koper_van_der_pol, settings_6,
        restart_point=seed_6, isw=1,
        icu=icu_6, jac=make_jac(icu_6), ipsi=[9, 10],
        thl={11: 0.01}, uzr={11: 1000.0}, uzstop={11: 1100.0},
    )
    print_points(result_6.branches[0].points, [("period", auto.HOMCONT_ORBIT_LENGTH_INDEX - 1), ("k", 1)])
    uz_points_6 = [p for p in result_6.branches[0].points if p.point_type == auto.PointType.USER_SPECIFIED_VALUE]
    seed_7 = uz_points_6[0]

    print("\nRun 7: recomputing the family of homoclinic orbits with the longer truncated interval...")
    saddle_node_columns = lambda_k_columns + [("PAR(29)", 28), ("PAR(30)", 29)]
    settings_7 = dict(base, ntst=40, nmx=40, npr=50, ds=0.05, dsmin=0.01, dsmax=0.5, itwist=0, istart=1, iid=3)
    icu_7 = [1, 2, 29, 30]
    result_7 = auto.restart(
        koper_van_der_pol, settings_7,
        restart_point=seed_7, isw=1,
        icu=icu_7, jac=make_jac(icu_7), ipsi=[9, 10],
        uzr={29: 0.0, 30: 0.0},
    )
    print_points(result_7.branches[0].points, saddle_node_columns)
    uz_points_7 = [p for p in result_7.branches[0].points if p.point_type == auto.PointType.USER_SPECIFIED_VALUE]
    saddle_node_point = uz_points_7[0]
    print(f"  -> saddle-node homoclinic point found at lambda={saddle_node_point.all_parameters[0]:.6f}")

    print("\nRun 8: switching to IEQUIB=2, continuing the central saddle-node homoclinic curve...")
    settings_8 = dict(
        base, ntst=40, nmx=80, npr=20,
        ds=0.01, dsmin=0.001, dsmax=0.05, itwist=0, istart=1, iequib=2, iid=3,
    )
    icu_8 = [1, 2, 35, 36]
    result_8 = auto.restart(
        koper_van_der_pol, settings_8,
        restart_point=saddle_node_point, isw=1,
        icu=icu_8, jac=make_jac(icu_8), ipsi=[15, 16],
        uzr={35: 0.0, 36: 0.0},
    )
    print_points(result_8.branches[0].points, lambda_k_columns + [("PAR(35)", 34), ("PAR(36)", 35)])
    uz_points_8 = [p for p in result_8.branches[0].points if p.point_type == auto.PointType.USER_SPECIFIED_VALUE]
    second_saddle_node_point = uz_points_8[0]

    print("\nRun 9: continuing the resulting 'big' homoclinic orbit toward a figure-of-eight...")
    settings_9 = dict(
        base, ntst=40, nmx=500, npr=50,
        ds=0.1, dsmin=0.001, dsmax=0.5, itwist=0, istart=1, nstab=2,
    )
    icu_9 = [1, 2]
    result_9 = auto.restart(
        koper_van_der_pol, settings_9,
        restart_point=second_saddle_node_point, isw=1,
        icu=icu_9, jac=make_jac(icu_9), uzr={},
    )
    print_points(result_9.branches[0].points, lambda_k_columns)

    print("\nRun 10: continuing the first inclination flip in a third parameter (IFIXED=[13])...")
    three_parameter_columns = lambda_k_columns + [("epsilon", 2), ("PAR(29)", 28), ("PAR(30)", 29), ("PAR(33)", 32)]
    settings_10 = dict(
        base, ntst=25, nmx=30, npr=100,
        ds=0.5, dsmax=5.0, itwist=1, istart=1, epsl=4e-07,
    )
    icu_10 = [1, 2, 3, 29, 30, 33]
    result_10 = auto.restart(
        koper_van_der_pol, settings_10,
        restart_point=inclination_flip_1, isw=1,
        icu=icu_10, jac=make_jac(icu_10), ipsi=[9], ifixed=[13],
        uzr={29: 0.0, 30: 0.0, 33: 0.0},
    )
    print_points(result_10.branches[0].points, three_parameter_columns)

    print("\nRun 11: continuing the other inclination flip in a third parameter...")
    settings_11 = dict(
        base, ntst=30, nmx=30, npr=100,
        ds=0.1, dsmax=0.5, itwist=1, istart=1,
    )
    result_11 = auto.restart(
        koper_van_der_pol, settings_11,
        restart_point=inclination_flip_2, isw=1,
        icu=icu_10, jac=make_jac(icu_10), ipsi=[9], ifixed=[13],
        uzr={29: 0.0, 30: 0.0, 33: 0.0},
    )
    print_points(result_11.branches[0].points, three_parameter_columns)

    print("\nRun 12: continuing the first saddle-node homoclinic point in a third parameter (IFIXED=[9])...")
    epsilon_columns = lambda_k_columns + [("epsilon", 2)]
    settings_12 = dict(
        base, ntst=40, nmx=50, npr=10,
        ds=-0.2, dsmax=0.5, itwist=0, istart=1, nstab=2,
    )
    icu_12 = [1, 2, 3]
    result_12 = auto.restart(
        koper_van_der_pol, settings_12,
        restart_point=saddle_node_point, isw=1,
        icu=icu_12, jac=make_jac(icu_12), ipsi=[], ifixed=[9],
        uzr={},
    )
    print_points(result_12.branches[0].points, epsilon_columns)

    print("\nRun 13: continuing the second saddle-node homoclinic point in a third parameter...")
    settings_13 = dict(
        base, ntst=40, nmx=50, npr=10,
        ds=-0.2, dsmax=0.5, itwist=0, istart=1, nstab=2,
    )
    result_13 = auto.restart(
        koper_van_der_pol, settings_13,
        restart_point=second_saddle_node_point, isw=1,
        icu=icu_12, jac=make_jac(icu_12), ipsi=[], ifixed=[9],
        uzr={},
    )
    print_points(result_13.branches[0].points, epsilon_columns)

    fig, ax = plt.subplots(figsize=(9, 7))
    for name, results_for_curve in [
        ("inclination_flip", (result_4, result_5)),
        ("saddle_node_homoclinic", (result_7,)),
        ("central_saddle_node", (result_8,)),
        ("big_homoclinic", (result_9,)),
    ]:
        branches = [branch for result in results_for_curve for branch in result.branches]
        diagrams.bifurcation_diagram(
            branches, x=0, y=1, ax=ax,
            coloring=None, color_list=[CURVE_COLORS[name]], legend=False,
        )
    ax.set_xlabel("lambda")
    ax.set_ylabel("k")
    ax.set_title("kpr: Koper's extended Van der Pol model")
    handles = [
        plt.Line2D([], [], color=color, label=name.replace("_", " ").title())
        for name, color in CURVE_COLORS.items()
    ]
    ax.legend(handles=handles)
    plt.show()


if __name__ == "__main__":
    main()
