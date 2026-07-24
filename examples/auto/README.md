# bifpy.auto examples

Every script in this directory uses bifpy's Auto Python API
(`bifpy.auto`) directly - see `bifpy/auto/__init__.py`'s own module
docstring for what that API is.

The goal for this directory is a working, richly-documented Python
example for **every demo Auto-07p itself ships** (in the reference
clone's `demos/` directory), so this directory can also serve as a
concrete demonstration of bifpy's feature completeness relative to
Auto-07p itself. Unlike Auto-07p's own demo names (short, often
abbreviated directory names such as `ab`, `plp`, `bru`), bifpy's
example file names are always full, descriptive, non-abbreviated
names - the table below is what maps one to the other.

Run any example with:

```
source .venv/bin/activate
python examples/auto/<file>.py
```

## Status

This is a genuinely large undertaking (Auto-07p ships over 65 demos,
spanning problem types bifpy does not support yet) and is being built
incrementally.

## Notes

### `float(numpy.float32(...))` in some starting values

Several of the ports below set a fixed model parameter or starting
state value using `float(numpy.float32(x))` instead of the plain
number `x` - for example `float(numpy.float32(1.55))` rather than just
`1.55`. This is not a stylistic choice: it reproduces a real quirk of
the corresponding Auto-07p demo's own Fortran source.

The real demo sets that same value with a plain decimal literal that
has no `D0` suffix, e.g. `PAR(3)=1.55` or `U(1)=-2.329601E+00`.
Fortran evaluates a literal like that as default `REAL` (32-bit single
precision) before ever storing it in the `DOUBLE PRECISION` array it's
assigned to - regardless of how many digits are written. Numbers like
1.55 or 0.8 are not exactly representable in binary, so this silently
rounds them to their own nearest single-precision value first; *that*
rounded value, not the mathematically "clean" double-precision one, is
what the real demo actually starts from. `float(numpy.float32(x))`
reproduces this exactly: it rounds `x` to its own nearest single-
precision value, then widens it back to double, matching the real
demo's own bit pattern rather than the more accurate value `x` itself.

Which of a demo's own values need this depends only on whether the
real demo's own source happens to write a `D0` suffix there - not on
whether the value is a "genuine" free parameter. A value that stays
fixed throughout every run (like a reaction rate or timescale that is
never itself continued) keeps this same small inaccuracy for the
whole demo; a value that becomes free early only has it as its own
starting point, quickly overwritten by Auto-07p's own corrector.

## Demo correspondence

| Python example | Auto-07p demo | Notes |
|---|---|---|
| `cusp_fold_locus_continuation.py` | `cusp` | Direct port - same model, parameter names/order, and settings as the real demo, including its own `parnames`/`unames` AUTO-constants |
| `algebraic_continuation.py` | *(none)* | Introductory - a minimal algebraic continuation, not tied to a specific demo |
| `equilibrium_continuation.py` | *(none)* | Introductory - a minimal equilibrium continuation with Hopf detection |
| `periodic_orbit_continuation.py` | *(none, cf. `frc`, `lor`)* | Same cold-start technique as `frc`/`lor`, different (textbook) model |
| `brusselator_hopf_locus_continuation.py` | *(none, cf. `bru`)* | Same reaction as `bru`, but the plain ODE (equilibrium) case only - `bru` itself is the spatially-extended parabolic PDE version (`IPS=16`, time evolution with user-supplied boundary conditions - not the `IPS=11` sub-mode bifpy supports yet) |
| `bautin_fold_of_orbits_continuation.py` | *(none, cf. `plp`)* | Same fold-of-periodic-orbits restart technique as `plp`, different (textbook) model |
| `hopf_branch_switching.py` | *(none, cf. `ab`)* | Same Hopf-to-periodic-orbit branch-switch feature as `ab`, different (textbook) model |
| `logistic_map_period_doubling.py` | `log` | Direct port - same model and phenomenon (the period-doubling route to chaos) as the real demo, including its own `parnames`/`unames` AUTO-constants |
| `bratu_equation_fold_continuation.py` | `exp` | Direct port - same model (Bratu's equation), boundary conditions, and settings as the real demo, including its own `parnames`/`unames` AUTO-constants |
| `time_integration_stationary_solution.py` | `ivp` | Direct port - same model, parameters, and starting point as the real demo |
| `saddle_homoclinic_orbit_continuation.py` | *(none, cf. `kdv`)* | Same starting technique (`istart=2`, `iequib=0`, an explicit orbit guess) as `kdv`'s own first run, different (textbook) model |
| `sphere_optimization_continuation.py` | *(none, cf. `opt`)* | Same "maximize a linear functional over a sphere" structure as `opt`, in 2 variables rather than `opt`'s own 5, avoiding its own multi-stage restart sequence |
| `parabolic_wave_equilibrium_continuation.py` | *(none, cf. `bru`)* | Same spatially-homogeneous-solutions/wave-ODE technique `bru`'s own analysis would start from, different (textbook, linear) reaction |
| `bistable_front_continuation.py` | *(none)* | Introductory - a minimal stationary-state continuation (a standing front connecting two bistable states), not tied to a specific demo |
| `pendulum_wave_train_continuation.py` | *(none)* | Introductory - a minimal wave-train continuation (the pendulum equation's own periodic libration solutions), not tied to a specific demo |
| `heat_equation_time_evolution.py` | *(none, cf. `bru`)* | Same implicit-Euler-in-time/collocation-in-space technique `bru`'s own `IPS=16` run would use, different (textbook, linear) reaction; also demonstrates `IPS=14`'s own periodic boundary conditions |
| `saddle_node_homoclinic_continuation.py` | `mtn` | Direct port of the demo's own first run - same model, parameters, settings, and bundled `mtn.dat` starting data (`examples/auto/data/mtn.dat`) as the real demo, except `jac=0` (this example's own func does not supply an analytic Jacobian) |
| `henon_map_bifurcation_continuation.py` | `hen` | Direct port - same model, parameters, and settings as the real demo, including its own `parnames`/`unames` AUTO-constants, tracing the fold, period-doubling and Neimark-Sacker (torus) loci and the codimension-2 strong-resonance/fold-flip points where they cross. Auto-07p's own `STOP` AUTO-constant (which halts each locus run early at a specific codimension-2 point, then reverses direction) is not yet exposed by `bifpy.auto` - this example runs each locus to the real demo's own `UZSTOP` bounds in both directions instead, which shows strictly more of each locus, not a different result (see the module's own docstring) |
| `lorenz_equations_hopf_continuation.py` | `lrz` | Direct port - same model (the Lorenz equations), parameters, and settings as the real demo's own three-run script, including its own `parnames`/`unames` AUTO-constants: the trivial equilibrium's automatic branch-switch onto its two symmetric nontrivial equilibria, then a Hopf branch-switch from each onto its own bifurcating periodic-orbit family |
| `fitzhugh_nagumo_hopf_continuation.py` | `fhn` | Direct port - same model, parameters, and settings as the real demo's own four-run script: an equilibrium continuation to a Hopf bifurcation, a Hopf-to-periodic-orbit branch switch, and the same Hopf point continued as a two-parameter locus in both directions |
| `two_dimensional_map_period_doubling_cascade.py` | `dd2` | Direct port - same model, parameters, and settings (except `jac=0`) as the real demo's own four-run script, including its own `parnames`/`unames` AUTO-constants: a two-parameter period-doubling locus, then two successive explicit branch switches (`ISW=-1`) following the period-1 -> period-2 -> period-4 cascade |
| `periodically_forced_fitzhugh_nagumo_continuation.py` | `frc` | Direct port - same model, parameters, and settings as the real demo's own two-run script: Auto-07p's standard non-autonomous-to-autonomous forcing-oscillator trick, a homotopy to a nonzero forcing amplitude, then a restart continuing a different parameter (`ISW=1`, an ordinary, non-locus, non-branch-switch restart) |
| `predator_prey_chain_hopf_continuation.py` | `ppp` | Direct port - same model, parameters, and settings as the real demo's own three-run script: a three-species food chain's equilibrium continuation to a Hopf bifurcation, a Hopf-to-periodic-orbit branch switch, and the same Hopf point continued as a two-parameter locus, finding four generalized-Hopf (Bautin) points. Needs `thl={auto.PERIOD_INDEX: 0.0}` threaded through every call (the real demo's own `c.ppp` sets this) - omitting it still matches the very first computed point but silently diverges a few steps later |
| `chemical_reaction_chain_hopf_continuation.py` | `abc` | Direct port - same model, parameters, and settings as the real demo's own two-run script: a chemical reactor's equilibrium continuation crossing four separate Hopf bifurcations, each branch-switched onto its own bifurcating periodic-orbit family in turn |
| `chemical_reaction_chain_limit_cycle_locus_continuation.py` | `abcb` | Direct port - the same reactor `abc` already ports, parameters, settings, and `JAC=1` analytic Jacobian as the real demo's own five-run script: continuing the periodic-orbit family bifurcating from the first Hopf point to its own fold and branch point of cycles, then continuing each as its own locus (fold in two free parameters, branch point in three), switching back to ordinary cycle continuation in between to reach the branch point from a different direction. Matches the real demo digit-for-digit throughout, except two points immediately following the branch-point crossing in Run 4, where the extended system's own genuine singularity there amplifies an unavoidable last-digit floating-point difference - see the module's own docstring |
| `nonlinear_ode_eigenvalue_branch_switching.py` | `bvp` | Direct port - same model, parameters, and settings as the real demo's own two-run script (a general BVP, `IPS=4`, the first example in this directory to use an integral constraint): finds every branch point on the trivial solution, then branch-switches (`ISW=-1`) at each one, in both directions |
| `nonseparated_boundary_fold_locus_continuation.py` | `int` | Direct port - same model (Bratu's equation with a non-separated boundary condition), parameters, settings, and `JAC=1` analytic Jacobian as the real demo's own three-run script: finds a fold in one parameter, then continues it as a two-parameter locus. The first example in this directory where using the real demo's own `jac=0` shortcut instead of its analytic derivatives produces a materially different (not just lower-precision) result - see the module's own docstring |
| `enzyme_two_cell_branch_switching.py` | `enz` | Direct port - same model (a two-cell enzyme reaction), parameters, and settings as the real demo, including its own `parnames`/`unames` AUTO-constants. The first example in this directory to use `mxbf` (Auto-07p's own `MXBF=-1`: automatically switch onto the first bifurcating branch found, in one direction only, all within a single `run()` call - no bifpy-side branch-switching code needed) together with `stop=['LP3']` (each traced branch stops at its own third fold). Matches the real demo to 5-6 significant figures everywhere except the very last point's dependent state values, a known floating-point-sensitive near-degenerate branch crossing (see the module's own docstring) |
| `food_chain_periodic_orbit_pvls_bound.py` | `pp3` | Direct port of the real demo's own first two runs - same model as `ppp` (`predator_prey_chain_hopf_continuation.py`) but not the same parameter values (`pp3.f90`'s own `STPNT` sets `PAR(4)=4.0`, where `ppp`'s own `STPNT` sets it to `3.0` - the same equations do not imply the same starting parameters). The first example in this directory to use `pvls`'s own `extras.getp` (Auto-07p's own real `GETP` function, not a Python reimplementation): a combined norm computed via `extras.getp('NRM', ic)` over the whole periodic orbit, matching the real demo's own `PVLS` almost verbatim, bounded by `uzstop` on `PAR(9)`. Matches the real demo digit-for-digit for the equilibrium run and to 5-6 significant figures for the periodic-orbit run. The real demo's own third run (a Hopf locus, no `PVLS` involved) is not ported - identical in structure to `ppp`'s own already-ported run 3 |
| `ext_spurious_bvp_solutions.py` | `ext` | Direct port - same model, parameters, and settings as the real demo's own two-run script: a deliberately coarse, fixed mesh (`IAD=0`) makes the branch points found on the trivial solution measurably off their true integer eigenvalues, illustrating the discretization error the manual's own "Spurious Solutions to BVP" name refers to; the second run branch-switches (`ISW=-1`) from the third branch point found, at a finer mesh resolution (`NCOL=3`), onto the genuinely nonlinear bifurcating branch. Matches the real demo digit-for-digit throughout - see the module's own docstring for a naming subtlety worth knowing when picking "the third branch point" out of a labeled list |
| `a_to_b_reaction_hopf_continuation.py` | `ab` | Direct port - same model (a CSTR running the A -> B exothermic reaction), parameters, and settings as the real demo's own three-run script: sweeps one parameter to label six seed points (four via `UZR`, plus the run's own start and `UZSTOP` end), re-continues the equilibrium in a second parameter from every one of those six in turn (seven Hopf bifurcations found in total across them), then branch-switches onto each one's own bifurcating periodic-orbit family. Matches the real demo digit-for-digit for six of the seven periodic-orbit families; the seventh (closest to a homoclinic explosion) lands on a nearby-but-different point of a genuinely, rapidly oscillating trajectory - see the module's own docstring |
| `lorenz_period_doubling_cascade.py` | `lor` | Direct port - same model (the Lorenz equations, the same one `lrz`'s own `lorenz_equations_hopf_continuation.py` already ports) but a different part of its bifurcation structure: starts already on a large periodic orbit at rho=280 (read in from the real demo's own bundled `lor.dat`, via `dat=`), then branch-switches (`ISW=-1`) twice in a row at successive period-doublings, the start of the system's own period-doubling route to chaos at this rho. Matches the real demo digit-for-digit throughout |
| `chuas_circuit_hopf_continuation.py` | `chu` | Direct port - same model (Chua's circuit, using the real demo's own smoothed arctan-based resistor characteristic), parameters, and settings as the real demo's own two-run script: a single `run()` call with `MXBF=-2` automatically chains through three branches (crossing a branch point into a whole one-parameter family of further equilibria, then another branch point out of it, then a genuine Hopf bifurcation), then branch-switches onto the bifurcating periodic-orbit family. Matches the real demo digit-for-digit throughout, including every branch/label number |
| `hopf_to_homoclinic_orbit_continuation.py` | `phs` | Direct port - same model, parameters, and settings as the real demo's own two-run script: a Hopf bifurcation whose own bifurcating periodic orbits are continued all the way towards an exact homoclinic orbit (max u1 -> 1, max u2 -> 1/sqrt(3) in closed form, not just numerically). Matches the real demo to 5-6 significant figures throughout, with the same near-homoclinic final-point sensitivity already documented for `ab`'s own docstring |
| `vertical_hopf_to_homoclinic_continuation.py` | `vhb` | Direct port - same model, parameters, and settings as the real demo's own two-run script: nearly identical to `phs` (same second equation, same closed-form homoclinic limits), but a genuinely different, "vertical" Hopf bifurcation (the real demo's own name for it) at the same p=0. Matches the real demo to 5-6 significant figures throughout |
| `fish_harvest_hopf_continuation.py` | `pp2` | Direct port - same model (a harvested fish-shark predator-prey system), parameters, and settings as the real demo's own two-run script: a single `run()` call automatically chains through three branches (matching `MXBF=10`'s own both-directions convention), the last of which crosses a Hopf bifurcation, branch-switched onto its own bifurcating periodic-orbit family. The second example in this directory (after `pp3`) to use `pvls`'s own `extras.getp`, here `GETP('BV0', 1, U)` - a periodic orbit's own state at normalized time 0. Matches the real demo digit-for-digit throughout |
| `forced_fitzhugh_nagumo_coupling_continuation.py` | `ffn` | Direct port - same model, parameters, and settings as the real demo's own three-run script: combines `fhn`'s own classic FitzHugh-Nagumo cubic nonlinearity with `frc`'s own non-autonomous-to-autonomous forcing trick, but starting cold directly as a periodic orbit (no separate equilibrium/Hopf phase first, unlike `frc`). A homotopy in the forcing amplitude, then two further restarts continuing different parameters from two different points of that first run. Matches the real demo digit-for-digit throughout |
| `branch_point_locus_continuation.py` | `apbp` | Direct port - same model (Auto-07p's own "AP BP normal form"), parameters, and settings as the real demo's own four-run script: the first example in this directory to restart from a `BRANCH_POINT` with `ISW=2`/`ISW=3` ("branch point continuation", the manual's own BPCONT section) rather than a `FOLD`/`HOPF_BIFURCATION`. Needed no bifpy changes - both values thread straight through to Auto-07p's own real engine like every other `isw=` value. Matches the real demo digit-for-digit throughout |
| `limit_cycle_branch_point_locus_continuation.py` | `lcbp` | Direct port - the periodic-orbit counterpart of `apbp`: same "BPCONT" mechanism (`ISW=2`/`ISW=3`), same crossing-normal-form idea, but for a family of circular periodic orbits. Fixed a real bifpy bug along the way (`bifpy.auto._process._check_jac_callbacks` requiring `bcnd_jac`/`icnd_jac` for problem types that never call `bcnd`/`icnd` at all, rejecting this demo's own valid `NBC`/`NINT` combination) - see the module's own docstring, which also documents a `make_jac` requirement (one `d_equations_d_icu` column per `icu` entry, always) that a wrong-shaped return value can violate silently rather than raising cleanly. Matches the real demo to 5-6 significant figures throughout, except very near the model's own coordinate singularity |
| `coupled_pendula_period_doubling_locus.py` | `pen` | Direct port - same model (two identical, symmetrically-coupled pendula), parameters, and settings as the real demo's own six-run script: a large-amplitude rotation (from the real demo's own bundled `pen.dat`) crosses a period-doubling bifurcation, branch-switched onto an out-of-phase family and two further secondary branches beyond that, then the original period-doubling point is continued directly as its own two-parameter locus. Exposed and fixed a real bifpy bug along the way (see below) - matches the real demo digit-for-digit through run 1; from run 2 onward, one narrow, non-bug behavioural difference in which of two mirror-symmetric branches bifpy's own branch-switch lands on (a single choice made once, at run 2, inherited unchanged by runs 3/4) - see the module's own docstring |
| `torus_bifurcation_electronic_oscillator.py` | `tor` | Direct port - same model (a three-transistor electronic oscillator), parameters, settings, and `JAC=1` analytic Jacobian as the real demo's own six-run script: an equilibrium continuation to a Hopf bifurcation, two successive branch-switches onto bifurcating periodic-orbit families (finding a torus bifurcation along the way), then that torus bifurcation continued directly as its own locus, first in two parameters then three. `bifpy.auto` always derives `NICP` from `ICP`'s own size, matching real Auto-07p's own `auto/src/main.f90` (`AP%NICP=SIZE(ICU)`) exactly - there is no separate caller-facing `NICP` setting (see `bifpy.auto._process._check_no_nicu`); `jac`/`bcnd_jac`/`icnd_jac`'s own icu-derivative half is only ever written when Auto-07p actually asks for it (`IJAC==2`, not merely non-zero) - see `bifpy.auto._worker`'s own module docstring. Matches the real demo digit-for-digit throughout, except Run 6's own final point, whose period falls short of the real demo's own value once its corrector reaches a genuine period-growth singularity acutely sensitive to unavoidable last-digit floating-point differences - see the module's own docstring |
| `plant_bursting_nerve_cell_continuation.py` | `pla` | Direct port - same model (Plant's five-variable bursting-nerve-cell equations), parameters, and settings (including `NTST=150`/`NMX=9000`, not shortened) as the real demo's own three-run script: continuing the equilibrium in `gI` crosses two Hopf bifurcations, then each is branch-switched onto its own bifurcating periodic-orbit family, followed far enough (thousands of continuation steps each) to show unbounded period growth - Plant's own signature of an approach to a homoclinic bifurcation. Every one of bifpy's own ctypes callback trampolines (`FUNC_C`/`STPNT_C`/`PVLS_C`/`BCND_C`/`ICND_C`/`FOPT_C`) builds its own numpy view directly from a raw address rather than a ctypes `POINTER` instance, avoiding a reference cycle that would otherwise leak memory on every call - harmless at the call volumes every other demo needs, but consequential at this demo's own ~100 million calls - see `AGENTS.md`'s "Debugging Crashes" section. Matches the real demo digit-for-digit throughout, except a small step-count difference near the second periodic-orbit run's own approach to a homoclinic-like limit - the same targeted period and gI value are still reached - see the module's own docstring |
| `homoclinic_bifurcation_electronic_circuit.py` | `cir` | Direct port - same model as `tor`'s own three-transistor electronic circuit, parameters, and settings as the real demo's own three-run script: continuing a homoclinic orbit (started from the real demo's own bundled `cir.dat`) to two successively better truncation-interval approximations, then widening the free parameters to five of Auto-07p's own HomCont "test functions" (`ipsi`) to detect several codimension-two homoclinic singularities along the branch, then continuing the same branch in the opposite direction. The first example in this directory to exercise HomCont's own `restart` (`isw=1`, "no branch switch, just continue with a wider set of free parameters" - see `tests/test_homcont_restart_continuation.py`'s own docstring) rather than a single `run()` call. Auto-07p's own `WRLINE` (`auto/src/io.f90`) clamps a fort.7 data line's own raw state-variable columns (down to zero, in this demo's own run 2/3) whenever enough parameters are being monitored at once that its own fixed ~7-column budget leaves no room - `bifpy.auto._parsing`'s own fort.7 parsing accounts for this exactly, rather than misreading later *parameter* values as if they were state. Matches the real demo to 9+ significant digits throughout Runs 2 and 3; within Run 1 itself, the underlying orbit's own shape matches only to 3-4 significant digits from partway through the run onward (though the run's own monitored truncation-length parameter keeps matching far more precisely) - see the module's own docstring |
| `two_facilitator_metabolism_continuation.py` | `tfc` | Direct port - same model, parameters, settings, and `JAC=1` analytic Jacobian as the real demo's own six-run script: an equilibrium continuation to a Hopf bifurcation, branch-switching onto its own bifurcating periodic orbits, continuing a branch-point locus of those orbits in both directions (one of them far enough to show unbounded period growth) plus a restart with different step settings, tracing an isola of periodic orbits at one fixed period (`auto.PERIOD_INDEX` deliberately excluded from `icu` - see `bifpy.auto.run`'s own docstring for what that does), and continuing a second branch-point locus found along that isola. The first example in this directory to exercise `settings["npr"]` (Auto-07p's own `NPR` AUTO-constant - see below). Fixed two real bifpy gaps along the way: `bifpy.auto` had no way to set `NPR` at all (`auto/capi/bifpy_capi.f90` hardcoded it to 0), needed here to restart from the same non-special, periodically-saved point the real demo's own script does; and `PERIOD_INDEX`'s own "leave it out of `icu` and the period stays fixed" behavior was previously undocumented anywhere public-facing - both now fixed generally, not just for this demo. Matches the real demo digit-for-digit throughout, including right at one exceptionally degenerate point in Run 4 where several bifurcation curves genuinely coincide - see the module's own docstring |
| `optimization_of_periodic_solutions_continuation.py` | `ops` | Direct port - same model (an FHN-type relaxation oscillator), parameters, settings, and `JAC=1` analytic Jacobian as the real demo's own six-run script: an equilibrium continuation to a Hopf bifurcation, branch-switching onto its own bifurcating periodic orbits, locating a one-parameter extremum of an integral objective functional as a genuine branch point of the extended optimization system (`IPS_OPTIMIZATION_OF_PERIODIC_SOLUTIONS`, Auto-07p's own `IPS=15`), branch-switching onto the family with nonzero adjoint variables, then continuing first a two- then a three-parameter branch of that extremum's own locus with `icu` genuinely reconfigured at each step (not just widened). Restarting this problem type with `icu` genuinely reconfigured (Runs 5-6) needs `bifpy_restart` (`auto/capi/bifpy_capi.f90`) to set `AP%NFPR` from `FINDLB`'s own restart-point value, matching upstream Auto-07p's `FINDLB_OR_STOP` - without it, `AUTOOP`'s own restart-vs-first-entry check picks the wrong procedure and whichever parameter `icu` just added never varies. Matches the real demo digit-for-digit throughout |
| `linear_ode_eigenvalue_continuation.py` | `lin` | Direct port - same model, boundary/integral conditions, and settings as the real demo's own three-run script (a general BVP, `IPS=4`, combining a boundary condition and an integral constraint together in the same example, unlike `bvp`/`int` which each only use one): continuing the trivial solution of a linear ODE eigenvalue problem finds four branch points at the closed-form eigenvalues p1=1..4, branch-switches at the first one onto that eigenfunction's own amplitude family (p1 itself stays fixed at the eigenvalue - the family is the same eigenfunction at every amplitude, since the underlying equation is exactly linear), then continues a two-parameter curve of eigenvalues from a specific point of that family with `icu` genuinely reconfigured (the same technique `ops` already establishes). Matches the real demo digit-for-digit throughout |
| `nonlinear_ode_eigenvalue_boundary_switching.py` | `nep` | Direct port - same model, boundary conditions, and settings as the real demo's own two-run script (a general BVP, `IPS=4`, `NBC=4`/`NINT=0`): the same linear u1/u2 eigenvalue equations `lin` already ports, reached via a boundary condition on an auxiliary third variable instead of being continued directly, plus the real demo's own "loop over every branch point found, switch each way" idiom (the same one `bvp`/`abc` already establish - here there is only ever one branch point to find). Matches the real demo digit-for-digit throughout |
| `nonautonomous_boundary_value_continuation.py` | `non` | Direct port - same model, boundary conditions, and settings as the real demo's own single-run script (a general BVP, `IPS=4`): an explicitly position-dependent ("non-autonomous") equation turned into an ordinary one by adding the domain position itself as a third state variable, continued in its one free parameter through a genuine fold and back until the solution measure exceeds the real demo's own `A1=100` bound. The first example in this directory whose own `stpnt` sets a state value from `normalized_time` directly (matching the real demo's own `STPNT`'s `U(3)=T`), rather than a fixed constant. Matches the real demo digit-for-digit throughout |
| `von_karman_swirling_flow_continuation.py` | `kar` | Direct port - same model (the similarity-reduced Von Karman swirling-flow equations, rescaled onto a fixed domain), boundary conditions (three at the disk, three closed-form asymptotic matching conditions at the far field), and settings as the real demo's own single-run script. Matches the real demo to 6-9 significant digits at every fold in the continued parameter itself, and 8-9 down to 3-4 significant digits in the other free parameter as small last-digit differences compound across this genuinely delicate, repeatedly-folding structure - see the module's own docstring |
| `singularly_perturbed_bvp_continuation.py` | `spb` | Direct port - same model, boundary conditions, and settings as the real demo's own four-run script (a general BVP, `IPS=4`): a homotopy to the real nonlinear problem, then letting the singular-perturbation parameter shrink towards zero to sharpen an internal transition layer, then continuing the resulting sharp-layer solution in its own remaining free parameter, 15 steps at a time before continuing further with looser step-size limits. Matches the real demo digit-for-digit throughout |
| `plant_growth_branch_point_locus_continuation.py` | `sspg` | Direct port - same model (a size-structured plant-growth model), boundary conditions, `JAC=1` analytic Jacobian, and settings as the real demo's own script (the real demo's own name for it: "BPCONT for non-generic non-periodic BVP" - the same `ISW=2`/`ISW=3` branch-point-locus technique `apbp`/`lcbp` already establish for an equilibrium/periodic orbit, demonstrated here for a general BVP): continuing the trivial solution in one parameter finds a branch point, an ordinary branch-switch there shows the nontrivial family growing away from 0, then the same branch point is continued directly as its own two-parameter locus in both directions. Matches the real demo digit-for-digit throughout |
| `shearing_instability_heteroclinic_continuation.py` | `she` | Direct port - same model (five real Fourier-mode amplitudes of a shearing-instability pattern), `JAC=1` analytic Jacobian, and settings as the real demo's own three-run script (HomCont, `IPS=9`), including its own bundled `she.dat` starting orbit: continuing a heteroclinic orbit between two hyperbolic equilibria with both solved for during continuation (`IEQUIB=-2`, the same convention `tests/test_homcont_heteroclinic_solved_equilibria.py` already verifies), then repeated with both fixed at closed-form values instead (`IEQUIB=-1`, matching `tests/test_homcont_heteroclinic.py`), then continued further in the opposite direction. Matches the real demo digit-for-digit throughout |
| `enzyme_hopf_fold_locus_isola_continuation.py` | `plp` | Direct port - same model (a one-cell, two-substrate enzyme model, also appearing, continued differently, as Auto-07p's own `ph1` demo), `JAC=1` analytic Jacobian, and settings as the real demo's own script: an equilibrium continuation to two Hopf bifurcations, branch-switching onto each one's own bifurcating periodic orbits, continuing the first Hopf bifurcation and the first periodic-orbit fold each as their own two-parameter locus in both directions, then continuing an isola of periodic orbits found along the fold locus, in both directions, each stopping at its own first fold (`STOP=['LP1']`). Matches the real demo digit-for-digit throughout, except the isola's own backward direction, whose state values match to 4-5 significant digits - see the module's own docstring |
| `sphere_optimization_multistage_continuation.py` | `opt` | Direct port - same model ("maximize a linear functional over a sphere", `sphere_optimization_continuation.py`'s own 2-variable stand-in, here in the real demo's own 5 variables) and settings as the real demo's own four-run script: widens the number of free equation parameters by one at every restart from the previous fold - `bifpy.auto.restart` supports `IPS_OPTIMIZATION` (see `bifpy.results.SolutionPoint.extended_state` for how a restart with more than two free parameters carries forward Auto-07p's own larger extended optimization state correctly). Matches the real demo digit-for-digit throughout |

## Remaining Auto-07p demos, not yet ported

Categorized by problem type (each demo's *first* constants file's
`IPS` value; several demos touch more than one `IPS` across their own
multiple runs). A demo in the "already-supported problem types" list
does not yet have a bifpy port unless named in the table above -
listed here as tractable incremental work, not requiring new
problem-type research first.

**Already-supported problem types** (algebraic, equilibrium, periodic
orbit - `IPS` 0/1/2; maps - `IPS` -1; general BVP - `IPS` 4; time
integration - `IPS` -2; optimization - `IPS` 5; HomCont - `IPS` 9;
all parabolic-PDE sub-modes - `IPS` 11/12/14/16/17):
`apbp` (ported above), `brc`, `brf`, `cusp` (ported
above), `enz`/`chu` (ported above - both exercise `MXBF`'s
negative-sign convention, "trace each bifurcating branch in one
direction only", which is fully supported), `pcl`, `pla` (ported above),
`plp` (ported above), `pp2` (ported above), `pp3` (its own second/third runs need
`pvls=` to expose the full orbit mesh, not yet supported - see the
Pending Tasks list in `docs/TODO.md`), `sib`, `tfc` (ported above), `tor` (ported above), `wav`,
`ffn` (ported above), `lcbp` (ported above),
`pen` (ported above), `log` (ported above), `exp` (ported
above), `ivp` (ported above), `lrz` (ported above), `hen` (ported
above), `fhn` (ported above), `frc` (ported above), `ppp` (ported
above), `abc` (ported above)

**General boundary value problems** (`IPS` 4/7), not yet ported
(problem type now supported for `IPS=4` - plain BVP; `IPS=7`, BVP with
Floquet-multiplier computation, and BVP-specific two-parameter
fold/branch-point-locus continuation, are not yet verified):
`ext`, `ezp`, `fnc`, `fsh`, `kar` (ported above), `lin` (ported above),
`man`, `nag`, `nep` (ported above),
`non` (ported above),
`obv`, `ph1`, `pvl`, `r3b`, `spb` (ported above), `sspg` (ported above),
`stw`, `tim`, `um2`,
`um3`, `bvp` (ported above), `int` (ported above)

**HomCont** (`IPS` 9), not yet ported (problem type now supported,
including restart, family continuation, twisted orbits,
heteroclinic orbits, and `iequib` values that continue the equilibrium
too - `iequib=1`/`-2`; `iequib=2`, homoclinic orbits to a saddle-node,
needs a `dat`-file starting guess like `mtn`'s own, see
saddle_node_homoclinic_continuation.py): `cir` (ported above),
`fhh`, `fnb`, `kdv`, `kpr`, `rev`, `san`, `she` (ported above)

**Maps** (`IPS` -1) - all three of Auto-07p's own real demos for this
problem type are now ported (`log`, `hen`, `dd2` - see above).

**Parabolic PDEs** (`IPS` 11/12/14/16/17) - problem type now fully
supported (all five sub-modes); not yet ported as demos in their own
right: `bru`, `pd1`, `pd2` (also `wav`'s later runs) - each likely
needs its own reaction/parameter translation effort, not new
problem-type work

**Optimization** (`IPS` 5) - problem type now fully verified, including
restarting with `icu` genuinely widened (`opt`, ported above) and
`IPS=15` (optimization of periodic solutions, `ops`, ported above).

`c2c`, `p2c` and `snh` have no constants file in the reference clone
and have not been investigated yet.
