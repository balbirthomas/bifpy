# bifpy manual: a guided tour of bifpy.auto and bifpy.diagrams

Every script here uses bifpy's Auto Python API (`bifpy.auto`) to run a
continuation, and (from the third example on) bifpy's visualization API
(`bifpy.diagrams`) to plot the result. Unlike `examples/auto/` (a
working Python port of every demo Auto-07p itself ships, one script per
real demo - see that directory's own README.md), this directory is a
self-contained manual: read the examples in order, top to bottom, each
one building on ideas the previous ones already introduced, rather than
dipping in for a specific technique.

Every example is richly commented and richly documented in its own
module docstring - reading the source of each one *is* the manual;
this README is only a map of what order to read them in and what each
one covers, not a substitute for opening the files themselves.

Run any example with:

```
source .venv/bin/activate
python examples/manual/<file>.py
```

## Reading order

| # | Example | Model | New in `bifpy.auto` | New in `bifpy.diagrams` |
|---|---------|-------|----------------------|--------------------------|
| 1 | [`saddle_node_bifurcation.py`](saddle_node_bifurcation.py) | Saddle-node/fold normal form: `u**2 = p` | `auto.run`, a model's `func`/`stpnt`, settings, `ContinuationResult` | `bifurcation_diagram` (2D, default styling) |
| 2 | [`transcritical_bifurcation.py`](transcritical_bifurcation.py) | Transcritical normal form: `x' = p*x - x**2` | Continuing equilibria (`IPS_EQUILIBRIUM`), `Stability`, `eigenvalues`, `PointType.BRANCH_POINT` | `coloring="type"`, overlaying a hand-plotted curve on the same Axes |
| 3 | [`pitchfork_bifurcation.py`](pitchfork_bifurcation.py) | Pitchfork normal form: `x' = p*x - x**3` | `auto.restart`, branch-switching at a branch point (`isw=-1`) | Two separate calls sharing one Axes via `ax=` |
| 4 | [`hopf_bifurcation.py`](hopf_bifurcation.py) | Hopf normal form: `x' = p*x - y - ...` | Complex eigenvalues, `PointType.HOPF_BIFURCATION` | (same as #2-3, on a new model) |
| 5 | [`understanding_the_results_data_structures.py`](understanding_the_results_data_structures.py) | (reuses #4's own model) | A guided tour of every field of `ContinuationResult`/`SolutionBranch`/`SolutionPoint`/`NamedValues`/`PointType`/`Stability`/`Tangent` | *(none - plots with plain Matplotlib instead, to show what `bifpy.diagrams` is doing under the hood)* |
| 6 | [`periodic_orbit_continuation.py`](periodic_orbit_continuation.py) | A stable limit cycle with an exact circular orbit | `IPS_PERIODIC_ORBIT`, cold-starting an orbit, `auto.PERIOD_INDEX`, `PeriodicOrbit`, `floquet_multipliers` | `solution_diagram` (first use) |
| 7 | [`periodic_orbit_from_hopf.py`](periodic_orbit_from_hopf.py) | (reuses #4's own model) | Branch-switching from an equilibrium onto periodic orbits (`isw=ISW_HOPF_TO_PERIODIC_ORBIT`) | Combining `bifurcation_diagram` and `solution_diagram` in one figure |
| 8 | [`van_der_pol_periodic_orbit.py`](van_der_pol_periodic_orbit.py) | Van der Pol oscillator (van der Pol, 1926; van der Pol & van der Mark, 1927) | Cross-checking a periodic orbit against direct numerical integration (Scipy) when no closed form exists | Overlaying several orbits (`coloring="label"`), a first 3D `solution_diagram` |
| 9 | [`predator_prey_paradox_of_enrichment.py`](predator_prey_paradox_of_enrichment.py) | Rosenzweig-MacArthur predator-prey model (Rosenzweig, 1971) | A second, independent equilibrium-then-cycles worked example, on a real cited model | A three-panel figure combining both diagram types |
| 10 | [`cusp_catastrophe_continuation.py`](cusp_catastrophe_continuation.py) | Cusp normal form: `mu + lambda*x - x**3 = 0` | Continuing a fold's own *locus* in two parameters (`isw=ISW_SPECIAL_POINT_LOCUS`, the default) | A 3D surface built from several plain-Matplotlib one-parameter runs, combined with a `bifurcation_diagram` |
| 11 | [`homoclinic_orbit_continuation.py`](homoclinic_orbit_continuation.py) | A homoclinic (saddle-to-saddle) orbit | `IPS_HOMCONT`, `HomoclinicOrbit`, `truncation_length` | `solution_diagram` on a `HomoclinicOrbit`, real-time reconstruction |

Examples 1-4 use standard textbook normal forms (the simplest possible
equation exhibiting each bifurcation, with no other structure to
distract from it) - the same four bifurcations covered in an
introductory nonlinear dynamics course (e.g. Strogatz, "Nonlinear
Dynamics and Chaos"). Examples 8-9 use real, historically or
ecologically significant models instead, each cited in its own
docstring, chosen so their own published, independently-known
qualitative behavior (a relaxation oscillation; the "paradox of
enrichment") gives an additional way to judge whether bifpy's own
output looks right, beyond the closed-form checks every example
already includes.

## What every example checks itself against

Every example prints bifpy's own computed values alongside an
independently-known answer - a closed form solved by hand (examples
1-7, 10-11), a well-known limiting case (example 8's own mu -> 0+
amplitude and period), or a direct numerical integration performed
independently of Auto-07p, using Scipy (examples 8-9) - rather than
asking you to simply trust the output or the plot. Look for this
comparison in each example's own printed table before trusting its own
plot.
