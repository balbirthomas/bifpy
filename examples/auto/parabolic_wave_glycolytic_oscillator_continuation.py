"""Continuing a glycolytic-oscillator reaction's own equilibrium,
first as an ordinary ODE and then as a parabolic PDE's own associated
travelling-wave ODE, finding a Hopf bifurcation there and
branch-switching onto a family of periodic wave-train solutions,
continuing that family with a different parameter free ("waves on a
ring"), and finally continuing one of those wave trains forward in
time - with bifpy's Auto Python API (bifpy.auto).

This is a direct port of Auto-07p's own "wav" demo (see
examples/auto/README.md for the full demo correspondence table) - same
model and settings as the real demo's own five-run script
(wav.f90/c.wav.1-5/wav.auto - the real script's own commented-out
sixth run is not executed by the real demo either). The first demo in
this directory for a parabolic PDE (`IPS` 11/12/14) - see
tests/test_parabolic_waves.py, tests/test_parabolic_wave_train.py and
tests/test_parabolic_time_evolution.py for the general mechanism each
problem type below uses, already verified there against closed-form
models; this demo instead exercises all three together, on one real,
already independently-verified model
(tests/test_parabolic_wave_train_fold_locus.py's own docstring already
transcribes and cross-checks this exact FUNC/STPNT against the real
installed Auto-07p, for a different continuation than any run below).

The model (a substrate-inhibition glycolytic-oscillator reaction,
concentrations u1, u2):

    R = u2/(p5+u2) * u1/(1+u1+p6*u1^2)
    u1' = -p1*(p4*R - (p2-u1))
    u2' = -p1*(p4*R - p7*(p3-u2))

p1-p7 are PAR(1)-PAR(7); p3 (the parameter continued throughout) is a
bulk substrate concentration.

Run 1 continues the plain ODE's own equilibrium in p3 (`IPS_EQUILIBRIUM`),
finding two folds and a Hopf bifurcation. Run 2 repeats the identical
continuation as a parabolic PDE's own spatially-homogeneous state
instead (`IPS_PARABOLIC_WAVES` - the same model, but Auto-07p's own
associated travelling-wave ODE built around it internally, at wave
speed/diffusion coefficient `WAVE_SPEED_INDEX`/
`WAVE_DIFFUSION_COEFFICIENT_INDEX` this module's own `starting_point`
sets - see tests/test_parabolic_waves.py's own docstring for the
mechanism) - the folds land at the identical parameter values (the
associated wave ODE's own extra terms do not affect a spatially
constant solution's own existence at all), but the Hopf point moves
measurably (635.591 here, vs. 662.202 in Run 1), since a Hopf
bifurcation's own location *does* depend on the extra terms' own
linearization.

Run 3 branch-switches from that Hopf point (`ISW_HOPF_TO_PERIODIC_ORBIT`,
source_ips=`IPS_PARABOLIC_WAVES`) directly onto the family of periodic
wave-train solutions bifurcating there (`IPS_PARABOLIC_WAVE_TRAIN`),
continuing in p3 together with `WAVE_TRAIN_WAVELENGTH_INDEX` (the
wave train's own spatial period, Auto-07p's own reserved slot for it -
the direct spatial analogue of a periodic orbit's own reserved time
period), stopping at the fourth `uzr`-labeled point found (`stop=["UZ4"]`,
the same early-termination technique henon_map_bifurcation_continuation.py's
own docstring introduces) - the third of those four (p3=610, matching
the real demo's own `loci`-style "UZ3" reference into this run's own
label sequence) is this module's own restart source for both runs
below, exactly as the real demo's own script uses it twice.

Run 4 restarts from that point, continuing the same wave-train family
with `WAVE_SPEED_INDEX` free instead of the wavelength (fixing the
wavelength - equivalently, the physical domain's own length, hence
"waves on a ring" - and letting the wave's own speed vary instead).
Run 5 restarts from the identical point again, switching to
`IPS_PARABOLIC_TIME_EVOLUTION_PERIODIC` (`icu=[auto.TIME_INDEX]`) to
watch that same wave train's own state evolve forward in time instead
of being continued as a family at all - the solution measure printed
below settles to an unchanging value almost immediately, confirming
the wave train restarted from is already very close to being an exact
solution.

Every value below matches the real installed Auto-07p (the auto-07p
Debian package) running wav.auto unmodified, digit for digit.

All five calls run via transpile=True (see
docs/guide/native_execution.rst) - the first port in this directory to
combine it with IPS_PARABOLIC_WAVES/IPS_PARABOLIC_WAVE_TRAIN/
IPS_PARABOLIC_TIME_EVOLUTION_PERIODIC together, and with a restart
whose own target problem type needs stpnt to fill in extra state
components (Runs 3 and 5). Every value across all five runs matches
the interpreted path to the same precision the values above already
match real Auto-07p to - one single last-digit difference in Run 2's
own Hopf point (635.591159 vs. 635.591158) out of 53 labeled points
total. Completes in around four seconds.

Ends by plotting three panels with bifpy.diagrams.bifurcation_diagram.
The left panel matches the real demo's own default PLAUT04 view for
its own combined 'wav' file (Runs 2+3 - its own plaut04.rc: "Graph
Type = 1", "3D = No", "X/Y Axis Bifurcation = 0, 1" - PLAUT04's own raw
column 1 is the solution measure, the standard L2-norm, the same
default abc's own docstring already establishes for a demo with no
view of its own to match - here confirmed directly by a real
plaut04.rc instead), colored by stability ("Coloring Method = -6" -
both IPS_PARABOLIC_WAVES and IPS_PARABOLIC_WAVE_TRAIN are
stability-aware, unlike the parabolic time-evolution/stationary-state
problem types parabolic_fisher_equation_time_evolution.py's own
docstring already covers). The middle panel shows Run 4 ('rng', waves
on a ring), saved to its own separate file with no view of its own to
match - the same abc-style fallback, p3 against the solution measure,
still colored by stability (IPS_PARABOLIC_WAVE_TRAIN throughout, same
as Run 3's own panel). The right panel shows Run 5 ('tim', time
evolution) - time against the solution measure, not stability-colored:
IPS_PARABOLIC_TIME_EVOLUTION_PERIODIC is not in
bifpy.auto._parsing._STABILITY_AWARE_IPS_VALUES at all.

Run this example with:

    source .venv/bin/activate
    python examples/auto/parabolic_wave_glycolytic_oscillator_continuation.py
"""

import matplotlib.pyplot as plt

from bifpy import auto, diagrams

# PLAUT04's own default stable/unstable colors (see chemical_reaction_chain_hopf_continuation.py's own docstring)
STABLE_COLOR = "#012169"
UNSTABLE_COLOR = "#C8102E"


def glycolytic_oscillator(state, parameters):
    """The right-hand side of the glycolytic-oscillator reaction,
    evaluated at the given state (containing u1, u2) and parameters
    (containing p1-p7, in that order - matching Auto-07p's own wav
    demo). Reused unchanged across every run below regardless of
    problem type, the same way every other parabolic-PDE problem type
    in this project works - Auto-07p's own FNWS/FNWP/FNPS build the
    associated wave ODE/wave-train/time-evolution equations around
    this same reaction term internally (see
    tests/test_parabolic_waves.py's own docstring for the general
    mechanism), never needing a different callback for a different
    problem type.
    """
    u1, u2 = state[0], state[1]
    p1, p2, p3, p4, p5, p6, p7 = parameters[0:7]
    r = u2 / (p5 + u2) * u1 / (1 + u1 + p6 * u1 ** 2)
    return [
        -p1 * (p4 * r - (p2 - u1)),
        -p1 * (p4 * r - p7 * (p3 - u2)),
    ]


def starting_point(state, parameters, normalized_time):
    """Sets bifpy's starting point: p1=3, p2=145, p3=500, p4=210,
    p5=3.4, p6=0.023, p7=0.2, at the real demo's own equilibrium there,
    with the wave speed fixed at 0.05 and the diffusion coefficient at
    1.0 (both only meaningful for Run 2 onward, harmlessly present but
    unused for Run 1's own plain-ODE equilibrium) - exactly Auto-07p's
    own wav demo's own STPNT, including its own PAR(16)=5.0 (present in
    the real demo's own STPNT but never read by any run below, kept
    here purely for settings-fidelity). normalized_time is not used
    directly here (the starting guess is the same constant point
    everywhere on the domain, quickly overwritten by Auto-07p's own
    corrector) - except that this same function also needs to be
    passed to two restarts below whose own target problem type
    extends the state dimension beyond what the point being restarted
    from provides (see bifpy.auto.restart's own docstring on stpnt),
    where Auto-07p calls it only to fill in exactly those new, extra
    state components.
    """
    parameters[0] = 3.0
    parameters[1] = 145.0
    parameters[2] = 500.0
    parameters[3] = 210.0
    parameters[4] = 3.4
    parameters[5] = 0.023
    parameters[6] = 0.2
    state[0] = 62.7662
    state[1] = 88.8308
    parameters[auto.WAVE_SPEED_INDEX - 1] = 0.05
    parameters[auto.WAVE_DIFFUSION_COEFFICIENT_INDEX - 1] = 1.0
    parameters[auto.WAVE_DIFFUSION_COEFFICIENT_INDEX] = 5.0


def print_points(points, columns):
    for point in points:
        if point.point_type.name == "REGULAR":
            continue
        parameter_values = "  ".join(f"{name}={point.parameters[index]:12.6f}" for name, index in columns)
        print(f"  {point.point_type.name:<21}  label={point.label:<3}  {parameter_values}")


def main():
    base = dict(
        npar=16,                   # the model has 7 real parameters; the rest of PAR is Auto-07p's own wave/wave-train/time-evolution bookkeeping
        nbc=0, nint=0,             # Auto-07p's own machinery supplies whatever boundary/integral conditions each problem type below needs
        ntst=25, ncol=4, iad=3,    # mesh discretization settings
        mxbf=10,                   # max branch points to auto-trace from a branch point; positive traces mxbf in both directions, negative traces abs(mxbf) in one
        iads=1,                    # let Auto-07p adapt its step size automatically
        itmx=8, itnw=5, nwtn=3,    # Auto-07p's own Newton-iteration tuning constants
        jac=0,                     # let Auto-07p compute the equations' Jacobian itself
        epsl=1e-6, epsu=1e-6, epss=1e-4,  # convergence tolerances
        iid=2,                     # write regular diagnostic output to fort.9
        iplt=0,                    # report the L2-norm as the solution measure (Auto-07p's own default)
    )
    # Every run below shares this exactly, even Run 1's own plain ODE,
    # where PAR(11) is not yet meaningful at all - matching the real
    # demo's own c.wav.* files, which all set it identically regardless.
    thl = {11: 0.0}
    # None of Auto-07p's own c.wav.* files set RL0/RL1/A0/A1 at all
    # (only Runs 3-4 pass a one-off RL1 override directly to the real
    # demo's own run()/load() call, reproduced explicitly below) - every
    # rl0/rl1/a0/a1 not shown below is Auto-07p's own real, unbounded
    # default (bifpy.auto._capi._SETTINGS_DEFAULTS), not an omission.

    print("Run 1: continuing the plain-ODE equilibrium in p3...")
    settings_1 = dict(
        base, ips=auto.IPS_EQUILIBRIUM, ndim=2,
        ilp=1, isp=2, isw=1, ds=0.5, dsmin=0.1, dsmax=5.0, nmx=500, npr=500,
    )
    result_1 = auto.run(
        glycolytic_oscillator, starting_point, settings_1, icu=[3], thl=thl, uzstop={3: 800.0}, transpile=True,
    )
    print_points(result_1.branches[0].points, [("p3", 0)])

    print("\nRun 2: the same equilibrium as a parabolic PDE's own spatially-homogeneous state...")
    settings_2 = dict(settings_1, ips=auto.IPS_PARABOLIC_WAVES)
    result_2 = auto.run(
        glycolytic_oscillator, starting_point, settings_2, icu=[3], thl=thl, uzstop={3: 800.0}, transpile=True,
    )
    print_points(result_2.branches[0].points, [("p3", 0)])
    hopf = next(point for point in result_2.branches[0].points if point.point_type == auto.PointType.HOPF_BIFURCATION)

    print("\nRun 3: branch-switching onto the periodic wave-train family...")
    icu_3 = [3, auto.WAVE_TRAIN_WAVELENGTH_INDEX]
    settings_3 = dict(
        base, ips=auto.IPS_PARABOLIC_WAVE_TRAIN, ndim=2,
        ilp=0, isp=0, ds=0.1, dsmin=0.1, dsmax=1.0, nmx=500, npr=500, rl1=700.0,
    )
    result_3 = auto.restart(
        glycolytic_oscillator, settings_3, icu=icu_3, restart_point=hopf,
        isw=auto.ISW_HOPF_TO_PERIODIC_ORBIT, source_ips=auto.IPS_PARABOLIC_WAVES,
        stpnt=starting_point, thl=thl,
        uzr={3: [610.0, 638.0], auto.WAVE_TRAIN_WAVELENGTH_INDEX: 500.0}, stop=["UZ4"], transpile=True,
    )
    print_points(result_3.branches[0].points, [("p3", 0), ("wavelength", 1)])
    uz_points = [
        point for point in result_3.branches[0].points
        if point.point_type == auto.PointType.USER_SPECIFIED_VALUE
    ]
    restart_source = uz_points[2]

    print("\nRun 4: fixed-wavelength waves on a ring (wave speed free instead)...")
    icu_4 = [3, auto.WAVE_SPEED_INDEX]
    settings_4 = dict(settings_3, rl1=1000.0, ds=0.5, dsmax=2.0, npr=50)
    result_4 = auto.restart(
        glycolytic_oscillator, settings_4, icu=icu_4, restart_point=restart_source, isw=1, thl=thl, transpile=True,
    )
    print_points(result_4.branches[0].points, [("p3", 0), ("wave_speed", 1)])

    print("\nRun 5: continuing the same wave train forward in time...")
    icu_5 = [auto.TIME_INDEX]
    settings_5 = dict(
        settings_3, ips=auto.IPS_PARABOLIC_TIME_EVOLUTION_PERIODIC,
        rl1=1000.0, ds=0.5, dsmax=2.0, nmx=230, npr=5,
    )
    result_5 = auto.restart(
        glycolytic_oscillator, settings_5, icu=icu_5, restart_point=restart_source, isw=1,
        source_ips=auto.IPS_PARABOLIC_WAVE_TRAIN, stpnt=starting_point, thl=thl, transpile=True,
    )
    print_points(result_5.branches[0].points, [("time", 0)])

    fig, (wav_axes, rng_axes, tim_axes) = plt.subplots(1, 3, figsize=(18, 7))
    branches_wav = list(result_2.branches) + list(result_3.branches)
    diagrams.bifurcation_diagram(
        branches_wav, x=0, y="solution_measure", ax=wav_axes,
        coloring="stability", color_list=[STABLE_COLOR, UNSTABLE_COLOR],
    )
    wav_axes.set_xlabel("p3")
    wav_axes.set_title("Runs 2+3: PDE equilibrium and wave-train family")

    diagrams.bifurcation_diagram(
        result_4, x=0, y="solution_measure", ax=rng_axes,
        coloring="stability", color_list=[STABLE_COLOR, UNSTABLE_COLOR],
    )
    rng_axes.set_xlabel("p3")
    rng_axes.set_title("Run 4: waves on a ring")

    diagrams.bifurcation_diagram(result_5, x=0, y="solution_measure", ax=tim_axes)
    tim_axes.set_xlabel("time")
    tim_axes.set_title("Run 5: time evolution")

    fig.suptitle("wav: glycolytic-oscillator parabolic wave train")
    plt.show()


if __name__ == "__main__":
    main()
