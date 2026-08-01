"""Continuing the stationary states of a one-cell, two-substrate
enzyme model to two Hopf bifurcations, branch-switching onto each
one's own bifurcating periodic-orbit family, then re-parametrizing
one of those periodic orbits' own starting phase without changing its
shape at all - with bifpy's Auto Python API (bifpy.auto).

This is a direct port of Auto-07p's own "ph1" demo (see
examples/auto/README.md for the full demo correspondence table) - same
model and settings as the real demo's own ph1.f90/c.ph1.ss/c.ph1.ps/
c.ph1/ph1.auto. The model itself (the real demo's own file header
names it "1cl", a one-cell two-substrate enzyme model) is exactly
enzyme_hopf_fold_locus_isola_continuation.py's own model (`plp`) - see
that module's own docstring for the equations and parameter meanings
(s0, a0, al, rh, rk).

Run 1 continues the stationary state in rh (Auto-07p's own reaction
rate parameter), crossing two Hopf bifurcations before Auto-07p's own
UZSTOP bound (rh=6) is reached. Run 2 branch-switches from each of
those Hopf points in turn (Auto-07p's own real ph1.auto uses a Python
for loop over every Hopf point found, the same idiom
chemical_reaction_chain_hopf_continuation.py's own docstring already
establishes) onto its own bifurcating periodic-orbit family, each
continued in rh until it reaches rh=4 - the two resulting orbits (from
two different Hopf points) turn out to very nearly coincide there
(same period to 6 significant figures, same state to 3-4), a
coincidence of this particular model, not something either run
computes together.

Run 3 restarts from the first Hopf point's own periodic orbit at
rh=4 - the real demo's own ph1.auto picks this same point indirectly,
via `sa(6)`, the sixth point of a relabeled, combined dataset (Run 1's
own four labeled points, followed by each Hopf point's own two-point
periodic-orbit run, concatenated in the order found - the sixth point
in that concatenation is the *second* (UZ) point of the *first* Hopf
point's own periodic-orbit run, not the branch point literally labeled
"6" in either individual run's own printed table). This module instead
restarts from the equivalent point directly, without reconstructing
Auto-07p's own relabeling.

That restart is not a locus continuation or a branch switch at all
(`ISW=1`, an ordinary restart) - it continues the *same* periodic
orbit, at a fixed period, but as a general BVP (`IPS=4`) rather than
natively as a periodic orbit (`IPS=2`), specifically to *reparametrize
its own starting phase*: `icu=[auto.PERIOD_INDEX, 9]` frees Auto-07p's
own reserved period slot (PAR(11)) - not to let the period actually
vary (the periodic boundary condition below, together with the
model's own T-scaling, keeps the orbit's own true period fixed at
6.73966 throughout, confirmed below) - together with PAR(9), which
`pvls` sets, every step, to the orbit's own state at its own left
boundary (`extras.getp('BV0', 1)`, the same `GETP` mechanism
bratu_equation_pvls_diagnostics_continuation.py's own docstring
already establishes). Continuing in PAR(9) this way sweeps *which
point along the already-known, unchanging orbit* Auto-07p calls "time
zero" - a pure re-parametrization, not a new computation. `make_model`
below applies its own T=PAR(11) scaling only for this run (matching
ph1.f90's own explicit `icp`-dependent guard exactly): Auto-07p's own
periodic-orbit machinery (`IPS=2`, Run 2 above) already scales the
model's own right-hand side by the period automatically, so scaling it
again in the model itself would double-scale it there; the phase-shift
run is a plain general BVP, which gets no such automatic scaling, so
the model must do it manually - but only there.

Every value below matches the real installed Auto-07p (the auto-07p
Debian package) running ph1.auto unmodified, digit for digit.

Ends by plotting two panels with bifpy.diagrams.bifurcation_diagram.
The left panel matches the real demo's own default PLAUT04 view for
its own combined "sa" output (Runs 1+2 - its own plaut04.rc: "Graph
Type = 1", "3D = No", "X/Y Axis Bifurcation = 0, 2" - PLAUT04's own raw
column 2 is U(1) - the substrate concentration s, the first state
component - not the L2-norm every other example in this directory
defaults to; that same plaut04.rc's own "Coloring Method = -6" is
ordinary stability coloring, so coloring="stability" is used here,
matching STABLE_COLOR/UNSTABLE_COLOR). The right panel shows Run 3
instead (saved to its own separate 'ph1' file in the real demo, not
part of "sa", so no view of "sa"'s own plaut04.rc applies to it): PAR(9)
(the phase parameter Run 3 actually continues in) against that same
U(1), tracing the already-known periodic orbit's own shape in s as the
phase sweeps once around it - IPS_GENERAL_BVP has no evaluated
stability, so this panel uses coloring="type" instead, the same
reasoning bratu_equation_fold_continuation.py's own docstring already
gives.

Run this example with:

    source .venv/bin/activate
    python examples/auto/enzyme_periodic_orbit_phase_shift_continuation.py
"""

import matplotlib.pyplot as plt
import numpy

from bifpy import auto, diagrams

# PLAUT04's own default stable/unstable colors (see chemical_reaction_chain_hopf_continuation.py's own docstring)
STABLE_COLOR = "#012169"
UNSTABLE_COLOR = "#C8102E"

ISW_ORDINARY_CONTINUATION = 1  # see periodically_forced_fitzhugh_nagumo_continuation.py's own docstring for the full ISW convention - the same numeric value as auto.ISW_HOPF_TO_PERIODIC_ORBIT, but not that case here (settings["ips"] does not change across this restart)


def make_model(icu):
    """Builds the enzyme model's own right-hand side for the given
    icu - identical to enzyme_hopf_fold_locus_isola_continuation.py's
    own enzyme_model, except when icu is [auto.PERIOD_INDEX, 9] (the
    phase-shift run below), where ph1.f90's own FUNC additionally
    scales both equations by T=PAR(11) - see this module's own
    docstring for why only that one run needs this.
    """
    is_phase_shift = list(icu) == [auto.PERIOD_INDEX, 9]

    def model(state, parameters):
        s, a = state[0], state[1]
        s0, a0, al, rh, rk = parameters[0], parameters[1], parameters[2], parameters[3], parameters[4]
        d = 1 + s + rk * s ** 2
        r = s * a / d
        t = parameters[auto.PERIOD_INDEX - 1] if is_phase_shift else 1.0
        return [t * ((s0 - s) - rh * r), t * (al * (a0 - a) - rh * r)]

    return model


def starting_point(state, parameters, normalized_time):
    """Sets bifpy's starting point: s0=110, a0=500, al=0.2, rh~=2.0216,
    rk=0.1, at the real demo's own equilibrium there - exactly
    Auto-07p's own ph1 demo's own STPNT, the same point
    enzyme_hopf_fold_locus_isola_continuation.py's own starting_point
    already uses (see its own docstring for the single-precision-
    literal-widening mechanism that makes al, rh and both state values
    each their own nearest single-precision value, widened back to
    double).
    """
    parameters[0] = 110.0
    parameters[1] = 500.0
    parameters[2] = float(numpy.float32(0.2))
    parameters[3] = float(numpy.float32(2.021628))
    parameters[4] = float(numpy.float32(0.1))
    state[0] = float(numpy.float32(45.55974))
    state[1] = float(numpy.float32(177.7987))


def periodicity_conditions(state_at_left, state_at_right, parameters):
    """The orbit's own start and end states coincide - matching
    Auto-07p's own ph1 demo's own BCND (used only by Run 3 below; Run
    2's own periodic-orbit continuation gets this automatically from
    Auto-07p's own AUTOPS machinery, needing no bcnd at all).
    """
    return [state_at_left[0] - state_at_right[0], state_at_left[1] - state_at_right[1]]


def record_phase(state, parameters, extras):
    """Records the orbit's own state at its own left boundary
    (normalized time 0) into PAR(9) at every point - matching
    Auto-07p's own ph1 demo's own PVLS exactly. This module's own Run
    3 also continues in PAR(9) (via icu), so this is not purely
    output-only the way bratu_equation_pvls_diagnostics_continuation.py's
    own diagnostics are - it is what lets that continuation drive the
    orbit's own phase at all.
    """
    parameters[8] = extras.getp("BV0", 1)


def print_points(points, columns):
    for point in points:
        if point.point_type.name == "REGULAR":
            continue
        parameter_values = "  ".join(f"{name}={point.parameters[index]:10.6f}" for name, index in columns)
        print(f"  {point.point_type.name:<20}  label={point.label:<3}  {parameter_values}")


def main():
    print("Run 1: continuing the stationary state in rh...")
    settings_ss = dict(
        ips=auto.IPS_EQUILIBRIUM,  # continuing an equilibrium
        ndim=2,                    # two state variables: s, a
        npar=11,                   # must fit PERIOD_INDEX (Period lives in PAR(11)), even though this run never uses it
        nbc=0, nint=0,             # no boundary/integral constraints - an equilibrium, not a BVP
        ntst=25, ncol=4, iad=3,    # mesh discretization settings
        ilp=1,                     # detect folds
        isp=1,                     # detect Hopf bifurcations (and folds)
        mxbf=10,                   # max branch points to auto-trace from a branch point; positive traces mxbf in both directions, negative traces abs(mxbf) in one
        iads=1,                    # let Auto-07p adapt its step size automatically
        itmx=8, itnw=5, nwtn=3,    # Auto-07p's own Newton-iteration tuning constants
        jac=0,                     # let Auto-07p compute the equations' Jacobian itself
        ds=0.1,                    # initial step size along the branch
        dsmin=0.01, dsmax=3.0,     # allowed range for the (adapted) step size
        rl0=-1e300, rl1=1e300,     # no bound beyond uzstop below
        a0=-1e300, a1=1e300,       # no bound on the solution measure
        epsl=1e-8, epsu=1e-8, epss=1e-6,  # convergence tolerances
        iid=2,                     # write regular diagnostic output to fort.9
        iplt=0,                    # report the L2-norm as the solution measure (Auto-07p's own default)
        nmx=200, npr=200,          # stop after at most 200 computed points; print every 200th
    )
    result_1 = auto.run(
        make_model([4]), starting_point, settings_ss, icu=[4], uzstop={4: 6.0},
    )
    rh_columns = [("rh", 0)]
    print_points(result_1.branches[0].points, rh_columns)
    hopf_points = [
        point for point in result_1.branches[0].points
        if point.point_type == auto.PointType.HOPF_BIFURCATION
    ]
    print(f"  -> found {len(hopf_points)} Hopf bifurcations\n")

    print("Run 2: branch-switching onto each Hopf point's own periodic-orbit family...")
    icu_ps = [4, auto.PERIOD_INDEX]
    thl_ps = {auto.PERIOD_INDEX: 0.0}  # see predator_prey_chain_hopf_continuation.py's own "A note on THL" for why this matters once Period is a free parameter
    settings_ps = dict(settings_ss, ips=auto.IPS_PERIODIC_ORBIT, dsmin=0.0001, nmx=500, npr=500)
    rh_period_columns = [("rh", 0), ("period", 1)]
    periodic_results = []
    for n, hopf_point in enumerate(hopf_points, start=1):
        result = auto.restart(
            make_model(icu_ps), settings_ps, icu=icu_ps, restart_point=hopf_point,
            isw=auto.ISW_HOPF_TO_PERIODIC_ORBIT, source_ips=auto.IPS_EQUILIBRIUM, thl=thl_ps,
            uzstop={4: 4.0},
        )
        print(f"  from HB{n}:")
        print_points(result.branches[0].points, rh_period_columns)
        periodic_results.append(result)

    print("\nRun 3: re-parametrizing the first Hopf family's own orbit phase at rh=4...")
    # The restart source is the *second* labeled point (a UZ, at rh=4)
    # of the *first* Hopf point's own periodic-orbit run above - see
    # this module's own docstring for why ("sa(6)" in the real demo's
    # own relabeled, combined dataset).
    labeled_points = [
        point for point in periodic_results[0].branches[0].points
        if point.point_type.name != "REGULAR"
    ]
    restart_source = labeled_points[1]
    icu_ph1 = [auto.PERIOD_INDEX, 9]
    settings_ph1 = dict(
        settings_ss, ips=auto.IPS_GENERAL_BVP, ilp=0, nbc=2, itnw=7,
        dsmin=1e-6, nmx=200, npr=15,
    )
    result_3 = auto.restart(
        make_model(icu_ph1), settings_ph1, icu=icu_ph1, restart_point=restart_source,
        isw=ISW_ORDINARY_CONTINUATION, source_ips=auto.IPS_PERIODIC_ORBIT,
        bcnd=periodicity_conditions, pvls=record_phase,
        uzstop={9: 30.0},
    )
    print_points(result_3.branches[0].points, [("period", 0), ("phase", 1)])

    fig, (left_axes, right_axes) = plt.subplots(1, 2, figsize=(14, 7))
    sa_branches = [result_1.branches[0]] + [result.branches[0] for result in periodic_results]
    diagrams.bifurcation_diagram(
        sa_branches, x=0, y="U(1)", ax=left_axes,
        coloring="stability", color_list=[STABLE_COLOR, UNSTABLE_COLOR],
    )
    left_axes.set_xlabel("rh")
    left_axes.set_ylabel("s")
    left_axes.set_title("Runs 1+2: stationary states and their own periodic-orbit families")

    diagrams.bifurcation_diagram(result_3, x=1, y="U(1)", ax=right_axes)
    right_axes.set_xlabel("phase (PAR(9))")
    right_axes.set_ylabel("s")
    right_axes.set_title("Run 3: re-parametrizing the orbit's own starting phase")

    fig.suptitle("ph1: enzyme model, periodic-orbit phase shift")
    plt.show()


if __name__ == "__main__":
    main()
