"""Locating an inclination flip of a homoclinic orbit in a general
test equation for homoclinic bifurcation analysis, then branch-
switching from it into families of genuine 2-homoclinic and
3-homoclinic (Shil'nikov-type multi-pulse) orbits, with bifpy's Auto
Python API (bifpy.auto).

This is a direct port of Auto-07p's own "sib" demo (see
examples/auto/README.md for the full demo correspondence table) - same
model, parameters, and settings as the real demo's own sib.c/
c.sib.1-14, following the real demo's own file-based script
(sib_old.auto, using c.sib.1 through c.sib.14 - the reference clone's
own sib.auto is a newer, functionally-equivalent inline rewrite of the
exact same fourteen-run sequence) exactly.

The model is a general homoclinic test equation - the same family
homoclinic_normal_form_orbit_flip_continuation.py's own `san` already
ports, but without that demo's own artificial-friction "mu~" term
(this model is already dissipative on its own, so its own homoclinic
orbits do not need one to become codimension-one):

    x' = a*x + b*y - a*x^2 - alpha*z*x*(2 - 3*x)
    y' = b*x + a*y - 1.5*x*(b*x + a*y) + 2*alpha*z*y
    z' = c*z + mu*x + 3*x*z + alpha*(x^2*(1 - x) - y^2)

with PAR(1..5) = (a, b, c, alpha, mu). Unlike `san`'s own model,
`sib.c`'s own `FUNC` supplies a complete analytic Jacobian, including
every parameter derivative (`DFDP`) - the first demo in this general
"homoclinic test equation" family in this directory not needing
`jac=-1`.

Run 1 continues the model's own explicit equilibrium (a=0, b=0.625,
c=-2.5, alpha=mu=0, at (2/3, 0, 0) - a genuine fixed point for these
values, unlike every other HomCont demo in this directory, this one
starts as a *plain equilibrium continuation* (`IPS_EQUILIBRIUM`), not
`IPS_HOMCONT`, and its own `STPNT` never touches any HomCont-reserved
`PAR` slot at all) in `a`, to `a=0.375`. Run 2 continues in `alpha`
instead, finding a Hopf bifurcation. Run 3 branch-switches onto the
bifurcating periodic-orbit family (the same `ISW_HOPF_TO_PERIODIC_ORBIT`
restart lorenz_equations_hopf_continuation.py's own `lrz` already
establishes), growing the period to 35 - long enough that the orbit is
already close to homoclinic.

Run 4 is this demo's own genuinely new mechanism: restarting that
periodic orbit directly as a homoclinic orbit (`IPS_HOMCONT`,
`source_ips=auto.IPS_PERIODIC_ORBIT`, no dimension doubling at all -
unlike `p2c`'s/`r3b`'s own general-BVP adjoint-doubling, HomCont's own
adjoint bookkeeping for `ITWIST` further below is entirely internal to
Auto-07p itself, never touching the model's own state dimension)
using Auto-07p's own `ISTART=4` (see the manual's own "ISTART"
section: "a phase-shift is performed for homoclinic orbits... this is
necessary if a periodic orbit that is close to a homoclinic orbit is
continued into a homoclinic orbit") - Auto-07p handles every necessary
piece of HomCont bookkeeping (the truncated orbit's own length, the
equilibrium's own initial guess) automatically here; this port's own
`starting_point` is never even called for this restart. Run 5 is the
by-now-familiar single dummy Newton step (`ITWIST` 0 -> 1, `icu=[5,
9]`, `PAR(9)` an otherwise-unused slot).

Run 6 continues the homoclinic orbit in `alpha` and `mu`, monitoring
HomCont's own test function 13 (an inclination flip), finding one.
Runs 7-9 branch-switch from it into a genuine 2-homoclinic orbit
family (`ISTART=-2`, the same mechanism
korteweg_de_vries_three_homoclinic_orbit_continuation.py's own `kdv`
already establishes) and then collapse it back into an ordinary orbit
(`ISTART=1`, `ITWIST=0`) at two different `alpha` targets in turn
(0.074 and 0.15) - Run 8's own `icu` drops the reserved gap parameter
`PAR(22)` entirely once it reaches zero, simply holding it fixed there
by omission (the same idiom `lorenz_point_to_cycle_connection_
continuation.py`'s own Step 8 already uses), rather than via HomCont's
own `IFIXED` AUTO-constant.

Runs 10-14 repeat this, but branch-switching into a genuine
3-homoclinic orbit family instead (`ISTART=-3`) - Run 10 restarts from
the very same inclination-flip point Run 7 did (not from anything Runs
7-9 found). Because Shil'nikov's own theorem predicts infinitely many
N-homoclinic orbits accumulating on the original one for any N, Run 12
(closing the *second* Lin gap this time, `PAR(24)`, freeing `T_2 =
PAR(23)` instead of `T_1 = PAR(21)` - exactly the same `T_1`-then-`T_2`
progression `kdv`'s own Runs 5-6 already establish) finds *four*
distinct 3-homoclinic orbits in a row as `alpha` decreases. The real
demo's own script accumulates every labeled point from Runs 6, 8, 9,
11 and 12 into one running list (via its own `ap('6')`/`r6=r6+run(...)`
idiom - Runs 7 and 10 are saved separately and never joined to this
list at all) and restarts Run 13 from that list's own *seventh*
labeled point overall, and Run 14 from its *ninth* - reproduced below
as `all_uz_points[6]`/`all_uz_points[8]` (0-indexed) built from exactly
those same five results, in the same order, since bifpy has no need to
literally concatenate results the way the real demo's own script does
(see fitzhugh_nagumo_inclination_flip_continuation.py's own docstring
for why, and for what the real demo's own `ap=`/`r=r+run(...)` idiom
means in general). Each of these two final runs then continues that
specific 3-homoclinic orbit as an ordinary orbit in `alpha` alone, to
one further target each (0.13 and 0.145).

Every value below matches Auto-07p's own reference git clone (rebuilt
from source at its own current `HEAD`) running sib_old.auto (with its
own interactive `wait()`/`plot()` calls removed - purely visualization
aids, not part of the actual continuation) unmodified to 6-7
significant digits throughout all fourteen runs, at every labeled point
along the way - no `ABNORMAL_TERMINATION` anywhere, unintended or
otherwise; the best-behaved N-homoclinic-branch-switching port in this
directory. Restarting a periodic orbit directly as a HomCont orbit via
`ISTART=4` (this directory's first use of that particular `ISTART`
value) needed nothing beyond `source_ips`, already established by
`p2c`/`r3b`'s own doubled-system restarts - the one real pitfall this
port hit was passing `THL={11: 0.0}` (matching every `c.sib.*` file's
own THL) as a plain `settings` dict entry rather than the separate
`thl=` keyword argument `run()`/`restart()` actually expect: silently
inert (an unrecognized settings key is never validated against), it
left the period's own weight in the pseudo-arclength norm at its
default nonzero value, which let Run 3's own branch-switched periodic
orbit continuation drift onto a genuinely different, non-accelerating
solution curve almost immediately (matching to only 2-3 significant
digits by its third computed point, then compounding further) - not
the "genuine, delicate floating-point sensitivity" this project's own
harder ports elsewhere legitimately show, but a plain, fixable
oversight once identified, exactly the failure mode this project's own
established THL-threading rule already anticipated.

All fourteen calls below run through bifpy.auto's transpile=True
native-execution fast path (see docs/guide/native_execution.rst)
rather than the interpreted default - this is the first port in this
directory to combine transpile=True with `IPS_HOMCONT` and with a
hand-supplied analytic Jacobian (`jac=make_jac(icu)`, unchanged from
the interpreted port; AUTO_JACOBIAN was not substituted in, since
`make_jac` already reproduces `sib.c`'s own complete `DFDU`/`DFDP`
exactly and this conversion's only goal was the execution path, not
the derivative-supply mechanism). Every value above still matches to
the same 6-7 significant digits the interpreted path itself matches
Auto-07p's own reference clone to - the small residual differences
between the two bifpy paths are themselves consistent with that
figure, ordinary floating-point reordering compounding through this
demo's own genuinely sensitive Shil'nikov-orbit continuations, not a
transpile-specific defect. All fourteen runs together complete in
around six seconds, roughly a threefold speedup over the interpreted
path's own eighteen seconds.

sib ships no plaut04.rc of its own - unlike every other "no official
view" demo in this directory, though, its own sib.auto does call
plot() three times, on r3, r7 and r6 (this port's own result_3,
result_7, and result_6+result_8+result_9+result_11+result_12 - the
same five-branch accumulation sib.auto's own repeated "r6=r6+run(...)"
idiom builds, see main() below), each with no explicit axes of its
own, so PLAUT04's own plain built-in default applies rather than any
demo-specific override - the same "ICP(1) against the L2-norm solution
measure" default every rc in this directory that sets it explicitly
agrees on. Ends by plotting three bifpy.diagrams.bifurcation_diagram
panels matching those same three results, in the same default axes:
panel 1 (run 3) is b against the solution measure (stability-colored),
the periodic orbit growing toward period 35; panel 2 (run 7) is
T1=PAR(21) against the solution measure (stability-colored), the
2-homoclinic family; panel 3 is alpha against the solution measure for
all five accumulated runs together, colored by curve (one color each,
not stability - the narratively interesting structure here is which of
the five sub-runs a given point belongs to, not its own stability),
showing where the four distinct 3-homoclinic orbits run 12 finds sit
relative to the gap-closing and collapsing runs around them.

Run this example with:

    source .venv/bin/activate
    python examples/auto/homoclinic_normal_form_shilnikov_orbits_continuation.py
"""

import matplotlib.pyplot as plt

from bifpy import auto, diagrams

STABLE_COLOR = "#012169"
UNSTABLE_COLOR = "#C8102E"

# One fixed, distinct color per accumulated run in the "run 6" panel -
# the Okabe-Ito colorblind-safe palette, matching food_chain_cycle_to_
# cycle_connection_continuation.py's own CURVE_COLORS.
RUN_6_COLORS = ["#0072B2", "#D55E00", "#009E73", "#CC79A7", "#F0E442"]


def homoclinic_test_equation(state, parameters):
    """The general test equation's own right-hand side - matching
    sib.c's own FUNC exactly. state holds (x, y, z); parameters holds
    (a, b, c, alpha, mu), then Auto-07p's own HomCont bookkeeping.
    """
    x, y, z = state[0], state[1], state[2]
    a, b, c, alpha, mu = parameters[0], parameters[1], parameters[2], parameters[3], parameters[4]
    return [
        a * x + b * y - a * x ** 2 - alpha * z * x * (2.0 - 3.0 * x),
        b * x + a * y - 1.5 * x * (b * x + a * y) + 2.0 * alpha * z * y,
        c * z + mu * x + 3.0 * x * z + alpha * (x ** 2 * (1.0 - x) - y ** 2),
    ]


def make_jac(icu):
    """Builds homoclinic_test_equation's own analytic-derivative pair
    for the given icu, matching sib.c's own DFDU/DFDP exactly - unlike
    `san`'s own general test equation, sib.c's own DFDP is fully
    specified for every one of its five real model parameters (a, b,
    c, alpha, mu); every other icu entry used across the fourteen runs
    below (8, 9, 21, 22, 23, 24, 33 - HomCont's own reserved bookkeeping
    slots) still gets an all-zero column, matching sib.c's own DFDP,
    which never computes anything for them either.
    """
    def jac(state, parameters):
        x, y, z = state[0], state[1], state[2]
        a, b, c, alpha, mu = parameters[0], parameters[1], parameters[2], parameters[3], parameters[4]
        d_equations_d_state = [
            [a - 2.0 * a * x - alpha * z * (2.0 - 6.0 * x), b, -alpha * x * (2.0 - 3.0 * x)],
            [b - 3.0 * b * x - 1.5 * a * y, a - 1.5 * a * x + 2.0 * alpha * z, 2.0 * alpha * y],
            [mu + 3.0 * z + alpha * x * (2.0 - 3.0 * x), -2.0 * alpha * y, c + 3.0 * x],
        ]
        column_by_index = {
            1: (x - x ** 2, y - 1.5 * x * y, 0.0),
            2: (y, x - 1.5 * x ** 2, 0.0),
            3: (0.0, 0.0, z),
            4: (-z * x * (2.0 - 3.0 * x), 2.0 * z * y, x ** 2 * (1.0 - x) - y ** 2),
            5: (0.0, 0.0, x),
        }
        zero = (0.0, 0.0, 0.0)
        d_equations_d_icu = [
            [column_by_index.get(index, zero)[row] for index in icu]
            for row in range(3)
        ]
        return d_equations_d_state, d_equations_d_icu

    return jac


def starting_point(state, parameters, normalized_time):
    """Sets a=0, b=0.625, c=-2.5, alpha=0, mu=0, and the equilibrium
    (2/3, 0, 0) - matching sib.c's own STPNT exactly. Only ever used
    for Run 1's own cold start (a plain equilibrium continuation, not
    HomCont) - no later restart in this demo calls it at all.
    """
    parameters[0] = 0.0
    parameters[1] = 0.625
    parameters[2] = -2.5
    parameters[3] = 0.0
    parameters[4] = 0.0
    state[0] = 2.0 / 3.0
    state[1] = 0.0
    state[2] = 0.0


def print_points(points, columns):
    for point in points:
        if point.point_type.name == "REGULAR":
            continue
        parameter_values = "  ".join(f"{name}={point.all_parameters[index]:14.8g}" for name, index in columns)
        print(f"  {point.point_type.name:<21}  label={point.label:<3}  {parameter_values}")


def _last_usable_point(points):
    return next(
        point for point in reversed(points)
        if point.point_type.name not in ("REGULAR", "ABNORMAL_TERMINATION")
    )


def main():
    base = dict(
        npar=5,                    # matches every c.sib.* file's own NPAR=5
        nbc=0, nint=0,
        ntst=35, ncol=4, iad=1,
        ilp=0, isp=1,
        mxbf=0,
        iads=1,
        itmx=10, itnw=7, nwtn=3,
        jac=1,                     # use the analytic Jacobian above - matches the real demo's own JAC=1
        rl0=-1e300, rl1=1e300,
        a0=-1e300, a1=1e300,
        iplt=0,
        nunstab=-1, nstab=-1,
        isw=1,
        iid=3,                     # matches every c.sib.* file's own IID=3
        epsl=1e-7, epsu=1e-7, epss=1e-5,
        dsmin=0.001,
    )
    # THL={11: 0.0} (matching every c.sib.* file's own THL) - a
    # top-level keyword argument to run()/restart(), not a settings
    # dict key, threaded through every call below since PERIOD_INDEX
    # (PAR(11)) is in icu from Run 3 onward.
    thl = {11: 0.0}
    a_b_columns = [("a", 0), ("b", 1)]
    alpha_mu_columns = [("alpha", 3), ("mu", 4)]

    print("Run 1: continuing the equilibrium in a...")
    settings_1 = dict(base, ips=auto.IPS_EQUILIBRIUM, ndim=3, nmx=10, npr=10, ds=0.05, dsmax=0.1)
    result_1 = auto.run(
        homoclinic_test_equation, starting_point, settings_1,
        icu=[1], jac=make_jac([1]), uzstop={1: 0.375}, thl=thl, transpile=True,
    )
    print_points(result_1.branches[0].points, a_b_columns)
    seed_2 = _last_usable_point(result_1.branches[0].points)

    print("\nRun 2: continuing in alpha, to the Hopf bifurcation...")
    settings_2 = dict(settings_1)
    result_2 = auto.restart(
        homoclinic_test_equation, settings_2,
        restart_point=seed_2, isw=1,
        icu=[4], jac=make_jac([4]), uzstop={1: 0.375}, thl=thl, transpile=True,
    )
    print_points(result_2.branches[0].points, [("alpha", 3)] + a_b_columns)
    hopf_point = next(p for p in result_2.branches[0].points if p.point_type == auto.PointType.HOPF_BIFURCATION)

    print("\nRun 3: branch-switching onto the periodic orbit, growing the period to 35...")
    settings_3 = dict(base, ips=auto.IPS_PERIODIC_ORBIT, ndim=3, nmx=200, npr=10, ds=0.01, dsmax=0.01)
    result_3 = auto.restart(
        homoclinic_test_equation, settings_3,
        restart_point=hopf_point, isw=auto.ISW_HOPF_TO_PERIODIC_ORBIT,
        icu=[5, 11], jac=make_jac([5, 11]), uzstop={11: 35.0}, thl=thl, transpile=True,
    )
    print_points(result_3.branches[0].points, [("period", 10)] + a_b_columns)
    seed_4 = _last_usable_point(result_3.branches[0].points)

    print("\nRun 4: restarting the periodic orbit directly as a homoclinic orbit (ISTART=4)...")
    settings_4 = dict(base, ips=auto.IPS_HOMCONT, ndim=3, nmx=200, npr=60, ds=0.01, dsmax=0.01, istart=4, itwist=0)
    result_4 = auto.restart(
        homoclinic_test_equation, settings_4,
        restart_point=seed_4, isw=1, source_ips=auto.IPS_PERIODIC_ORBIT,
        icu=[3, 5], jac=make_jac([3, 5]), uzstop={3: -2.0}, thl=thl, transpile=True,
    )
    print_points(result_4.branches[0].points, [("c", 2)] + a_b_columns)
    seed_5 = _last_usable_point(result_4.branches[0].points)

    print("\nRun 5: turning on ITWIST and taking a dummy Newton step for the adjoint...")
    settings_5 = dict(base, ips=auto.IPS_HOMCONT, ndim=3, nmx=2, npr=60, ds=0.01, dsmax=0.01, istart=1, itwist=1)
    result_5 = auto.restart(
        homoclinic_test_equation, settings_5,
        restart_point=seed_5, isw=1,
        icu=[5, 8], jac=make_jac([5, 8]), uzstop={3: -2.0}, thl=thl, transpile=True,
    )
    print_points(result_5.branches[0].points, [("b", 1), ("PAR(8)", 7)])
    seed_6 = _last_usable_point(result_5.branches[0].points)

    print("\nRun 6: continuing in alpha, b, monitoring for an inclination flip...")
    settings_6 = dict(base, ips=auto.IPS_HOMCONT, ndim=3, nmx=30, npr=60, ds=-0.01, dsmax=1.0, istart=1, itwist=1)
    icu_6 = [4, 5, 33]
    result_6 = auto.restart(
        homoclinic_test_equation, settings_6,
        restart_point=seed_6, isw=1,
        icu=icu_6, jac=make_jac(icu_6), ipsi=[13],
        uzr={33: 0.0}, uzstop={4: 0.0}, thl=thl, transpile=True,
    )
    print_points(result_6.branches[0].points, [("alpha", 3), ("mu", 4), ("PAR(33)", 32)])
    inclination_flip_point = next(p for p in result_6.branches[0].points if p.point_type == auto.PointType.USER_SPECIFIED_VALUE)
    print(f"  -> inclination flip found at alpha={inclination_flip_point.all_parameters[3]:.6f}")

    print("\nRun 7: branch-switching onto a 2-homoclinic orbit (ISTART=-2)...")
    settings_7 = dict(base, ips=auto.IPS_HOMCONT, ndim=3, nmx=300, npr=10, ds=-0.01, dsmax=1.0, istart=-2, itwist=1)
    icu_7 = [21, 22, 5]
    result_7 = auto.restart(
        homoclinic_test_equation, settings_7,
        restart_point=inclination_flip_point, isw=1,
        icu=icu_7, jac=make_jac(icu_7), ipsi=[],
        uzstop={22: 0.2}, thl=thl, transpile=True,
    )
    print_points(result_7.branches[0].points, [("T1=PAR(21)", 20), ("eps1=PAR(22)", 21), ("mu", 4)])
    seed_8 = _last_usable_point(result_7.branches[0].points)

    print("\nRun 8: closing the gap at alpha=0.074...")
    settings_8 = dict(base, ips=auto.IPS_HOMCONT, ndim=3, nmx=300, npr=310, ds=0.01, dsmax=0.01, istart=-2, itwist=1)
    icu_8 = [4, 5, 22]
    result_8 = auto.restart(
        homoclinic_test_equation, settings_8,
        restart_point=seed_8, isw=1,
        icu=icu_8, jac=make_jac(icu_8),
        uzr={22: 0.0, 4: 0.074}, stop=["UZ2"], thl=thl, transpile=True,
    )
    print_points(result_8.branches[0].points, alpha_mu_columns + [("eps1=PAR(22)", 21)])
    seed_9 = _last_usable_point(result_8.branches[0].points)

    print("\nRun 9: collapsing back to an ordinary orbit at alpha=0.15...")
    settings_9 = dict(base, ips=auto.IPS_HOMCONT, ndim=3, nmx=30, npr=310, ds=-0.01, dsmax=0.1, istart=1, itwist=0)
    result_9 = auto.restart(
        homoclinic_test_equation, settings_9,
        restart_point=seed_9, isw=1,
        icu=[4, 5], jac=make_jac([4, 5]),
        uzr={4: 0.15}, thl=thl, transpile=True,
    )
    print_points(result_9.branches[0].points, alpha_mu_columns)

    print("\nRun 10: branch-switching from the same inclination flip onto a 3-homoclinic orbit (ISTART=-3)...")
    settings_10 = dict(base, ips=auto.IPS_HOMCONT, ndim=3, nmx=300, npr=10, ds=-0.01, dsmax=1.0, istart=-3, itwist=1)
    icu_10 = [21, 22, 24, 5]
    result_10 = auto.restart(
        homoclinic_test_equation, settings_10,
        restart_point=inclination_flip_point, isw=1,
        icu=icu_10, jac=make_jac(icu_10), ipsi=[],
        uzstop={22: 0.2}, thl=thl, transpile=True,
    )
    print_points(result_10.branches[0].points, [("T1=PAR(21)", 20), ("eps1=PAR(22)", 21), ("eps2=PAR(24)", 23), ("mu", 4)])
    seed_11 = _last_usable_point(result_10.branches[0].points)

    print("\nRun 11: closing the first gap at alpha=0.082...")
    settings_11 = dict(base, ips=auto.IPS_HOMCONT, ndim=3, nmx=300, npr=310, ds=0.01, dsmax=0.01, istart=-3, itwist=1)
    icu_11 = [4, 5, 22, 24]
    result_11 = auto.restart(
        homoclinic_test_equation, settings_11,
        restart_point=seed_11, isw=1,
        icu=icu_11, jac=make_jac(icu_11),
        uzr={22: 0.0, 4: 0.082}, stop=["UZ2"], thl=thl, transpile=True,
    )
    print_points(result_11.branches[0].points, alpha_mu_columns + [("eps1=PAR(22)", 21), ("eps2=PAR(24)", 23)])
    seed_12 = _last_usable_point(result_11.branches[0].points)

    print("\nRun 12: closing the second gap instead, finding four 3-homoclinic orbits...")
    settings_12 = dict(base, ips=auto.IPS_HOMCONT, ndim=3, ntst=40, nmx=32, npr=310, ds=-1.0, dsmax=1.0, istart=-3, itwist=1)
    icu_12 = [4, 5, 23, 24]
    result_12 = auto.restart(
        homoclinic_test_equation, settings_12,
        restart_point=seed_12, isw=1,
        icu=icu_12, jac=make_jac(icu_12),
        uzr={24: 0.0, 4: 0.18}, thl=thl, transpile=True,
    )
    print_points(result_12.branches[0].points, alpha_mu_columns + [("T2=PAR(23)", 22), ("eps2=PAR(24)", 23)])

    all_uz_points = [
        p for result in (result_6, result_8, result_9, result_11, result_12)
        for p in result.branches[0].points
        if p.point_type == auto.PointType.USER_SPECIFIED_VALUE
    ]
    seed_13 = all_uz_points[6]
    seed_14 = all_uz_points[8]

    print(f"\nRun 13: continuing the 7th accumulated 3-homoclinic orbit (label={seed_13.label}) to alpha=0.13...")
    settings_13 = dict(base, ips=auto.IPS_HOMCONT, ndim=3, nmx=30, npr=310, ds=-0.01, dsmax=0.1, istart=1, itwist=0)
    result_13 = auto.restart(
        homoclinic_test_equation, settings_13,
        restart_point=seed_13, isw=1,
        icu=[4, 5], jac=make_jac([4, 5]),
        uzr={4: 0.13}, thl=thl, transpile=True,
    )
    print_points(result_13.branches[0].points, alpha_mu_columns)

    print(f"\nRun 14: continuing the 9th accumulated 3-homoclinic orbit (label={seed_14.label}) to alpha=0.145...")
    settings_14 = dict(base, ips=auto.IPS_HOMCONT, ndim=3, nmx=30, npr=310, ds=-0.01, dsmax=0.1, istart=1, itwist=0)
    result_14 = auto.restart(
        homoclinic_test_equation, settings_14,
        restart_point=seed_14, isw=1,
        icu=[4, 5], jac=make_jac([4, 5]),
        uzr={4: 0.145}, thl=thl, transpile=True,
    )
    print_points(result_14.branches[0].points, alpha_mu_columns)

    fig, (run_3_axes, run_7_axes, run_6_axes) = plt.subplots(1, 3, figsize=(18, 6))

    diagrams.bifurcation_diagram(
        result_3, x=0, y="solution_measure", ax=run_3_axes,
        coloring="stability", color_list=[STABLE_COLOR, UNSTABLE_COLOR],
    )
    run_3_axes.set_xlabel("b")
    run_3_axes.set_ylabel("L2-norm (solution measure)")
    run_3_axes.set_title("Run 3: periodic orbit growing to period 35")

    diagrams.bifurcation_diagram(
        result_7, x=0, y="solution_measure", ax=run_7_axes,
        coloring="stability", color_list=[STABLE_COLOR, UNSTABLE_COLOR],
    )
    run_7_axes.set_xlabel("T1=PAR(21)")
    run_7_axes.set_ylabel("L2-norm (solution measure)")
    run_7_axes.set_title("Run 7: the 2-homoclinic orbit family")

    run_6_branches = (
        list(result_6.branches) + list(result_8.branches) + list(result_9.branches)
        + list(result_11.branches) + list(result_12.branches)
    )
    diagrams.bifurcation_diagram(
        run_6_branches, x=0, y="solution_measure", ax=run_6_axes,
        coloring="curve", color_list=RUN_6_COLORS,
    )
    run_6_axes.set_xlabel("alpha")
    run_6_axes.set_ylabel("L2-norm (solution measure)")
    run_6_axes.set_title("Run 6 (accumulated): closing gaps, collapsing,\nand the four 3-homoclinic orbits")

    fig.suptitle("sib: homoclinic normal form, Shil'nikov multi-pulse orbits")
    fig.tight_layout()
    plt.show()


if __name__ == "__main__":
    main()
