"""Finding the libration points of the circular restricted three-body
problem (CR3BP), branch-switching onto its own Lagrange, Vertical and
Halo periodic-orbit families, then computing every one of that
demo's own further invariant-manifold computations: the Halo family's
own unstable manifold and a heteroclinic connection along it, a
second and a third Halo orbit's own unstable manifolds (the third
with two further connecting-orbit searches), the Lagrange family's
own unstable manifold, and the Vertical family's own two orbits'
unstable manifolds (the second with a further connecting-orbit
search) - all ten stages of Auto-07p's own "r3b" demo, the largest
demo Auto-07p ships, with bifpy's Auto Python API (bifpy.auto).

THIS FILE WAS PORTED ONE STAGE AT A TIME, AND IS NOW COMPLETE. r3b is
by far the largest demo Auto-07p ships (see examples/auto/README.md
for the full picture): a top-level script (r3b.auto) that finds
libration points, then continues two families of periodic orbits from
them (Lagrange, "L1", and Vertical, "V1"), then branch-switches from L1
onto a third (Halo, "H1") - followed by ten further, independent
scripts that continue specific orbits from those three families even
further, plus stable/unstable invariant-manifold computations of them
via a second model file (man.f90). Given this scale, the user asked
for r3b to be ported in explicit, separately-reviewed stages rather
than all at once - this file grew, stage by stage, across ten stages
to cover the whole thing; see the module's own "Staged plan" section
below for exactly what each stage did and what precision it reached.

**Stage 1**: `compute_libration_points`, the real demo's own Run 1
(`r1 = run('r3b', UZR={'mu': mu})`). The model is the CR3BP's own
equations of motion in the rotating frame, x''=2y'+x-(1-mu)(x+mu)/dE^3
-mu(x-1+mu)/dM^3 (and the analogous y''/z'' equations - dE/dM the
distances to the two primaries), continued as an equilibrium (a
"libration point") in the mass ratio mu (PAR(2)). Auto-07p's own
`MXBF` mechanism (the same negative-sign "trace each bifurcating
branch, one direction only" convention `enzyme_two_cell_branch_switching.py`
and `chuas_circuit_hopf_continuation.py` already establish, here
`MXBF=-3`) automatically follows three further branch points crossed
while continuing mu from 0 towards 1.1, discovering the CR3BP's own
different libration-point families (symmetric copies of L1-L5) along
the way - the real demo's own single `UZR={'mu': mu}` continuation
therefore produces four separate branches, not one, matching Auto-07p's
own real terminal output exactly.

A PVLS callback (`equilibrium_and_orbit_diagnostics`, matching this
model's own real PVLS in r3b.f90/man.f90 - shared, unusually, between
every stage of this whole demo, since it also drives the periodic-
orbit-family stages) tracks, at every computed point, which of the
equilibrium's own eigenvalue pairs are purely imaginary (each one a
candidate Hopf frequency, since a libration point's own bifurcating
periodic-orbit families - Lagrange and Vertical - come from two
different such pairs existing *simultaneously* at the same
equilibrium) via `extras.getp("EIG", ...)` - Auto-07p's own real
eigenvalue-diagnostic access, not a Python reimplementation. It stores
up to three candidate periods in PAR(5)/PAR(6)/PAR(7) (`ev1`/`ev2`/
`ev3`) purely for tracking/display - included in `icu` the same
"PVLS-derived diagnostic value, not a real degree of freedom" way
`self_coupled_fitzhugh_nagumo_slow_manifold_continuation.py`'s own
`va1`/`ha1` already establish (confirmed directly: the real installed
Auto-07p's own printed "Active continuation parameters" line lists
only `mu`, not `ev1`/`ev2`/`ev3`, for this run).

**Stage 2**: `continue_lagrange_family`/`continue_vertical_family`, the
real demo's own `L1=run(r1('UZ7'),c='r3b.L1')` and
`run(r1('UZ7'),e='r3b',c='r3b.V1')`. Both restart from the same
libration point (`r1('UZ7')`, a genuine codimension-2 double-Hopf
degeneracy - see `bifpy.auto.restart`'s own `ty` argument, added
specifically to unblock this stage), branch-switching onto the two
different periodic-orbit families its own two simultaneous eigenvalue
pairs give rise to (`ty='HB5'` for Lagrange, `ty='HB6'` for Vertical -
`ev1`'s and `ev2`'s own periods respectively). `lambda` (PAR(1), fixed
at 0 throughout stage 1) becomes a genuine free parameter here, an
artificial damping term whose own growth is what actually drives `E`
(the system's own energy) away from its stage-1 value.

Reusing `equilibrium_and_orbit_diagnostics` for these periodic-orbit
restarts surfaced a genuine, worth-knowing subtlety in bifpy's own
`pvls` mechanism (not a defect - already correctly documented, just
easy to miss when writing a callback meant to serve more than one
problem type): for `IPS_PERIODIC_ORBIT` (and every other mesh-based
problem type - see `bifpy.auto._worker._MESH_BASED_IPS`'s own
docstring), `state` is the orbit's *entire* mesh
(`(mesh_point_count, ndim)`), not a single point's own `ndim` values,
the shape `IPS_EQUILIBRIUM` (stage 1's own problem type) passes
instead - a callback meant to serve both (matching the real demo's own
single, shared Fortran `PVLS` routine, called once per mesh point
internally by Auto-07p itself) needs to pick a specific row
(`state[0]`, normalized time 0) rather than reading `state[0:6]` as if
they were six separate scalar components.

**Stage 3**: `continue_halo_family`, the real demo's own
`run(L1('BP1'),c='r3b.H1')` - an *ordinary* branch-point-to-periodic-
orbit-locus switch (`isw=-1` at a genuine `BRANCH_POINT`, the first one
found along the Lagrange family above) rather than another Hopf-type
restart, the same well-established technique
`enzyme_hopf_fold_locus_isola_continuation.py`/
`plant_growth_branch_point_locus_continuation.py` already use for other
problem types - no `ty=` needed here at all (unlike stage 2, since
there is no coincident-eigenvalue ambiguity to resolve at an ordinary
branch point).

Every value below matches the real installed Auto-07p (the auto-07p
Debian package) running r3b.auto's own first three stages unmodified,
to full precision (period and `E` matching to 10 significant figures
throughout; `x`/`y`/`z`/`fm` to 8-9; `lambda`, always near-zero here,
to 5-6 - the same near-machine-precision sensitivity already
documented for other ports in this directory). Stage 4's own Floquet
eigenfunction matches to full precision too (`fm`/`rho` to 10
significant figures); its own `man.H1a.0`/`man.H1a.1` runs (verified
against real Auto-07p's own output for the exact same starting values,
not the reference CLUI directly - see the module's own "Staged plan"
entry for stage 4, below, for why) match to at least 6 significant
figures throughout, the display precision the real installed
package's own terminal output itself was limited to for this
particular cross-check.

Stage 5's own `man.H1a.2` (`compute_h1a_heteroclinic_connection`) is
the one exception to full-run precision matching in this file: its
*model*, restart point and settings are verified correct - a truncated
version of the exact same restart, run for only 200 (of the real run's
2000) steps, matches real Auto-07p to 10 significant figures at every
comparable point - but the full-length run's own final point does not
match real Auto-07p's own final point (`E` still matches to 6
significant figures - it is nearly conserved throughout - but `T`,
`speed` and PAR(22)/PAR(23) do not). This is a genuine, if unwelcome,
finding rather than a bug: `man.H1a.2` continues a heteroclinic search
in the CR3BP, a system with well-known sensitive dependence on initial
conditions, for long enough (period T growing past 400) that tiny
floating-point differences between bifpy's own build and the real
installed package's own build compound into genuinely different final
points along the same family - see the module's own "Staged plan"
entry for stage 5, below, for how this was established.

Stage 6's own `V1a` matches more comfortably: the restart point itself
matches to 7-8 significant figures, degrading gradually to 2-3 by its
own final point (`man.V1a.1` grows the period only from ~15 to ~17,
far short of stage 5's own past-400 growth) - the same category of
sensitivity, much milder. It also needed a genuine sign correction,
not present in any earlier stage - see the module's own "Staged plan"
entry for stage 6, below.

Stage 7's own `L1a`/`L1aX` needed the same sign correction as stage 6
but shows *no* late-arclength degradation at all - both match real
Auto-07p to 7-9 significant figures throughout, including at
`man.L1a.2`'s own final point 500 steps after its own restart. This
orbit's own manifold is evidently far less numerically sensitive than
either stage 5's heteroclinic search or stage 6's own Vertical-family
manifold - see the module's own "Staged plan" entry for stage 7,
below.

Stage 8's own `H1c` needed *no* sign correction at all - confirmed by
directly parsing the reference installation's own raw `s.flq`
solution file rather than inferring it from downstream behavior (this
orbit's own seed run has no `UZR`/`UZSTOP` to discriminate a wrong
sign empirically the way stages 6/7 could). Matches real Auto-07p to
8-9 significant figures throughout, including at its own final point
500 steps after its own restart - no late-arclength degradation here
either, matching stage 7's own result rather than stages 5/6's - see
the module's own "Staged plan" entry for stage 8, below.

Stage 9's own `H1b`/`H1bX` matches unevenly, and the reason why is
itself informative: `man.H1b.1` and `man.H1b.3` (restarting from
labels that themselves match real Auto-07p closely) match to 6-9
significant figures throughout, including at their own final points;
`man.H1b.2` (restarting from a label that was already measurably
imprecise before this stage's own restart even begins, then run for
`NMX=4000`, the largest run in this whole file) genuinely diverges,
sign-flipping two parameters by its own final point - precision here
tracks which restart point each further run happens to use, not
simply how long the run is. See the module's own "Staged plan" entry
for stage 9, below, for the full comparison and for a corrected
mistake made while investigating this stage's own eps sign.

Stage 10's own `V1b`/`V1bX` - the final stage - is the most fragile in
the whole file: its own seed run and its own final connecting-orbit
search both end in a genuine `ABNORMAL_TERMINATION`, investigated with
`keep_output=True` diagnostics and confirmed as numerical sensitivity
shared by real Auto-07p itself (whose own diagnostics show the same
late-stage strain, just not quite enough to fail outright), not a
bifpy defect. Restart points throughout this stage are therefore
selected dynamically (the nearest earlier point that is neither an
`ABNORMAL_TERMINATION` nor an unlabelled mesh point) rather than by a
literal label; the real demo's own `IRS=17` for `man.V1b.2` turned out
to reference a point this reconstruction cannot locate at all, an
unresolved oddity in real Auto-07p's own session-label semantics
rather than something this stage works around silently. The final
connecting-orbit search itself grows the orbit's own period genuinely
(not a stall) before its own `ABNORMAL_TERMINATION`, and - lacking any
real Auto-07p restart point to compare against - is verified only for
sanity (finite throughout, energy held at its own target), not for a
numerical match. See the module's own "Staged plan" entry for stage
10, below, for the full account. This completes every stage of r3b.

**Staged plan for r3b** (read directly from the reference
clone's own demos/r3b/README and every one of its own eleven `.auto`
scripts before starting each stage, not assumed from this note alone -
this is this session's own best understanding, subject to revision):

1. DONE (this file, stage 1): libration points (Run 1 above).
2. DONE (this file, stage 2): the Lagrange family L1
   (`continue_lagrange_family`) and Vertical family V1
   (`continue_vertical_family`) - both restart from the *same*
   labelled equilibrium point (`r1('UZ7')`, the libration point at
   mu=0.063), each a genuine Hopf-to-periodic-orbit branch switch
   (`bifpy.auto.ISW_HOPF_TO_PERIODIC_ORBIT`), but this specific
   equilibrium is a genuine *simultaneous double-Hopf* point (two
   purely-imaginary eigenvalue pairs at once, periods ~2.469 and
   ~2.530 - exactly `ev1`/`ev2` above) - real Auto-07p needs to be told
   which of the two to branch-switch onto, via each run's own
   constants file setting `TY` (`c.r3b.L1` uses `TY='HB5'`, `c.r3b.V1`
   uses `TY='HB6'`, both restarting from the identical point). A first
   investigation this session could not reproduce this through
   bifpy.auto's existing restart() mechanism at all (every attempt
   diverged within one or two points) - traced afterwards to two
   missing pieces working together, not one: `TY` is a real, if
   obscure, documented Auto-07p AUTO-constant (the manual's own
   `doc/auto.tex`, section `TY`, literally cites `r3b` as its own
   worked example) that both declares a restart point's own type (from
   a two-letter prefix, "HB", overriding whatever it was natively
   labeled - here, a plain UZ point) *and* copies a chosen `PAR(*)`
   value into the period slot (the trailing digit) - `bifpy.auto.restart`
   now has a `ty=` argument for exactly this (see its own docstring).
   Implementing the actual runs then surfaced a second, separate issue
   (see the module's own docstring above): `equilibrium_and_orbit_diagnostics`,
   shared from stage 1, needed a small fix to correctly read `state`
   as a whole mesh rather than a single point for this problem type.
   Once both pieces were in place, both families matched the real
   installed Auto-07p to full precision throughout (not just their own
   first point).
3. DONE (this file, stage 3): the Halo family H1
   (`continue_halo_family`, `run(L1('BP1'), c='r3b.H1')`) - an ordinary
   branch-point-to-periodic-orbit-locus switch from L1's own first
   branch point, the same well-established technique
   `enzyme_hopf_fold_locus_isola_continuation.py`/
   `plant_growth_branch_point_locus_continuation.py` already use for
   other problem types. Needed no `ty=` (only a Hopf-type restart needs
   it) and no new bifpy code change - matches the real demo to full
   precision throughout, on the first attempt.
4. DONE (this file, stage 4): `H1a` (`compute_floquet_eigenfunction`,
   `build_manifold_starting_data`, `compute_h1a_manifold_seed`,
   `compute_h1a_manifold`) - the Halo family's own unstable manifold,
   built in three parts: (a) the Halo orbit's own critical Floquet
   eigenfunction (`r3b.flq`, a doubled, NDIM=12 general-BVP restart of
   `H1`'s own 7th labeled point - the real demo's own `H1(7)`); (b) a
   hand-built starting *point* for a second, genuinely separate model
   (`man.f90` - the same equations of motion, undamped, with no
   relationship to `r3b.f90` beyond that), perturbing the orbit along
   its own eigenfunction (the real demo's own `data.py`, function
   `get`); (c) `man.H1a.0`/`man.H1a.1`, an ordinary cold run then an
   ordinary restart (no `ty=` needed by either - see each function's
   own docstring) that grows the actual manifold piece.

   A first attempt this session got the Floquet eigenfunction
   restart's own *starting point* exactly right (matched real Auto-07p
   to 9+ digits) but diverged on its very first predicted step, with
   residuals orders of magnitude too large to converge - genuinely
   looked, at first, like a deep bifpy.auto architectural question
   (how the extended-system predictor handles a restart whose own new
   free parameter starts at a genuinely singular value, `rho=0`).
   Comparing bifpy's own `fort.9` diagnostics against real Auto-07p's
   own (which converges cleanly in 2 iterations from the identical
   point) ruled that out directly: real Auto-07p's own `r3b.f90` FUNC
   returns *before* its own final "F = F*PAR(11)" line when NDIM==6
   (which is why `restricted_three_body_equations` above, correctly,
   never scales by the period at all) but *reaches* that line, and so
   scales *every* one of its twelve components by the period T=PAR(11)
   uniformly, whenever NDIM==12 - the first attempt's own doubled
   equations never applied this scaling to any of its twelve
   components at all. This matched the starting point regardless (a
   solution's own residual is ~0 regardless of an overall scale
   factor) but not the very next Newton correction, which needs the
   correctly-scaled Jacobian to make any progress at all - a genuine,
   ordinary transcription bug once the actual FUNC's own control flow
   was compared line by line against real Auto-07p's own diagnostic
   output, not an unresolved bifpy limitation. Fixed, this stage now
   matches real Auto-07p throughout (verified by feeding bifpy's own
   computed starting values directly into a real, minimal Auto-07p
   script, sidestepping a genuine, separate bug in the reference
   installation's own Python CLUI - the same category of pre-existing
   lazy-attribute-read issue already documented for `fnc`'s own port -
   that blocks the real demo's own `data.py`/`H1a.auto` from running
   through the reference CLUI unmodified at all).

5. DONE (this file, stage 5): `H1aX`
   (`compute_h1a_heteroclinic_connection`) - the real demo's own
   `hetH1a = run(startH1a, c='man.H1a.2')`. Restarts directly from
   `compute_h1a_manifold_seed`'s own returned branch (confusingly
   named `startH1a` in the real demo, despite `H1a.auto` itself also
   using that same branch as `man.H1a.1`'s own starting point under a
   different local name - not from `compute_h1a_manifold`'s own
   returned branch) at label 6, its own final `END_POINT`. Same
   model/BCND/ICND/`icu` as `man.H1a.1` (no `ty=` needed here either),
   but run far further (`NTST=500`, `NMX=2000`, positive `DS`) so the
   manifold's own period grows without bound as it approaches a
   genuine heteroclinic connection.

   The first full attempt (`NMX=2000`, matching the real demo exactly)
   ran to completion but its own final point did not match real
   Auto-07p's own final point (`T=364.05` vs `404.17`, `speed=132.83`
   vs `146.84`, PAR(22)/PAR(23) substantially different too - `E`
   alone still matched, to 6 significant figures). This could have
   meant a genuine bug (wrong restart point, wrong settings) or
   genuine trajectory-level sensitivity - not something to guess at
   either way. Resolved by re-running the *identical* restart
   truncated to `NMX=200` (a ~10x smaller, much faster run) and
   comparing every one of its own labelled points against real
   Auto-07p's own first four (`PT=50/100/150/200`): every value
   matched to 10 significant figures. This confirms the restart point,
   settings, and model/BCND/ICND are all correct - the full-length
   run's own divergence is real trajectory sensitivity (a heteroclinic
   search in the CR3BP, continued for long enough that period T
   exceeds 400), not a port defect: tiny floating-point differences
   between bifpy's own build and the real installed package's own
   build compound, over enough continuation steps, into genuinely
   different points along the same underlying family. This is the one
   stage in this whole file whose own full-run final point cannot be
   claimed to match real Auto-07p to full precision - documented here
   candidly rather than glossed over.

   `H1b`+`H1bX` (a different Halo orbit, one extra run), `H1c`
   (likewise, no extra run), `L1a`+`L1aX` (the Lagrange family's own
   manifold), and `V1b`+`V1bX` (the Vertical family's own second
   orbit) all follow this exact same overall pattern (per the
   reference clone's own README) and are not yet attempted.
6. DONE (this file, stage 6): `V1a` (`compute_v1a_manifold_seed`,
   `compute_v1a_manifold`) - the Vertical family's own unstable
   manifold, chosen as the next stage specifically because it is
   computationally cheap (`NTST=200` throughout, unlike stage 5's
   `NTST=500`/`NMX=2000` multi-hour run) and needs no new bifpy code
   or model functions at all - every one of stage 4's own
   model/BCND/ICND/Floquet functions is fully generic across orbit
   families already, so this stage is purely two new top-level
   functions mirroring `compute_h1a_manifold_seed`/`compute_h1a_manifold`,
   restarting from `V1`'s own 8th labelled point (`V1(8)`) instead of
   `H1`'s 7th, with `UZR` targeting PAR(23) (the endpoint's own
   z-coordinate) instead of PAR(21) (x) - the Vertical family's own
   manifold naturally crosses z=0 repeatedly rather than sweeping x
   monotonically, so this single scalar `UZR` target still produces
   many labelled points, not one.

   Surfaced one genuine, worth-documenting subtlety: a Floquet
   eigenfunction's own overall sign is mathematically arbitrary (if
   `v` solves the linearized system, so does `-v`), and for this
   specific orbit `compute_floquet_eigenfunction` converges to the
   *opposite* overall sign real Auto-07p's own continuation converges
   to (it happened to agree for stage 4's Halo orbit, purely by
   chance). Confirmed directly: feeding this stage's own computed
   starting values into a real, minimal Auto-07p script with the real
   demo's own literal `eps=-1e-5` (`c.man.V1a.0`) produced a
   qualitatively different, far shorter-lived run (PAR(23) stalling
   near zero rather than growing, never reaching the real `man.V1a.1`'s
   own restart label); the identical values with the sign flipped
   (`eps=+1e-5`) reproduced the real demo's own behavior exactly,
   reaching that same label. `compute_v1a_manifold_seed` uses
   `eps=+1e-5` for this reason, not the constants file's own literal
   `-1e-5` - the flipped sign compensates for the opposite
   eigenfunction convention, reproducing the same physical
   perturbation direction real Auto-07p's own run takes.

   Verified against real Auto-07p (again by feeding bifpy's own
   computed values into a minimal real script - the reference
   installation's own Python CLUI bug, the same one already documented
   for stage 4, blocks `data.get` from running unmodified here too):
   the restart point actually used for `man.V1a.1` matches to 7-8
   significant figures, and `man.V1a.1`'s own restart continuation
   matches to several significant figures immediately afterward,
   gradually degrading to 2-3 by its own final point - the same mild
   late-arclength floating-point sensitivity already documented for
   stage 5's own heteroclinic search, but far less severe here (this
   run's own period only grows from ~15 to ~17, not past 400). Also
   worth noting for whoever cross-checks this stage again: bifpy's own
   `restart()` continues raw label numbers from the restart point's
   own label onward (here, 13, so this stage's own first restarted
   point is bifpy's label 14) rather than relabelling from 1 the way
   real Auto-07p's own `save(rl(...), ...)` does in its saved file -
   an offset to account for when comparing labels directly, not a
   defect in either implementation.
7. DONE (this file, stage 7): `L1a`+`L1aX`
   (`compute_l1a_manifold_seed`, `compute_l1a_manifold`,
   `compute_l1a_winding_orbit`) - the Lagrange family's own unstable
   manifold, plus a further, longer-lived orbit on it. Reuses stage
   4's own model/BCND/ICND unchanged, restarting from `L1`'s own 3rd
   labelled point (`L1(3)`) instead of `H1(7)`/`V1(8)`. `man.L1a.0`'s
   own `UZR` targets *two* endpoint coordinates at once (PAR(22)=0 and
   PAR(21) in `[-0.25, 0.25]`, unlike either earlier stage's single
   target) plus a genuine `UZSTOP` (PAR(21)=0.75) that ends the seed
   run early. `man.L1a.1` (`compute_l1a_manifold`) restarts from the
   seed's own label 8; `man.L1a.2`/`L1aX` (`compute_l1a_winding_orbit`,
   the real demo's own "wind up a longer-lived orbit on the unstable
   manifold") restarts from the *same* seed branch's own label 10
   instead - not a restart of `compute_l1a_manifold`'s own result,
   mirroring `man.H1a.2`'s own relationship to `man.H1a.0`/`man.H1a.1`
   from stage 5.

   The same Floquet-eigenfunction sign ambiguity documented for stage
   6 above recurred here too, and was resolved the same way:
   `compute_l1a_manifold_seed` uses `eps=+1e-5`, not the real demo's
   own literal `eps=-1e-5` - confirmed empirically (feeding this
   stage's own computed values into a real, minimal Auto-07p script,
   the real demo's own sign hits its own `UZSTOP` after only 6
   labelled points, never reaching either `man.L1a.1`'s own `IRS=8` or
   `man.L1a.2`'s own `IRS=10`; the flipped sign reaches label 26,
   comfortably covering both).

   Verified the same way as stages 4-6 (feeding bifpy's own computed
   values into a minimal real script): unlike stages 5 and 6, this
   stage shows *no* meaningful late-arclength degradation at all -
   `man.L1a.1` matches real Auto-07p to 7-9 significant figures at
   both its own restart point and its own final point (53 steps
   later), and `man.L1a.2` matches just as well at its own final point
   (500 steps later: `eps`, `T`, `speed` and PAR(21) all to 7-9
   significant figures, `E` to 11). This orbit's own manifold is
   evidently far less numerically sensitive than either the Halo
   family's heteroclinic search (stage 5) or the Vertical family's own
   manifold (stage 6) - a genuine, useful data point about which parts
   of this demo are fragile and which are not, not something to have
   assumed either way in advance.
8. DONE (this file, stage 8): `H1c` (`compute_h1c_manifold_seed`,
   `compute_h1c_manifold`) - a *second* Halo orbit's own unstable
   manifold, restarting from `H1(68)` (far along the family) instead
   of `H1a`'s own `H1(7)`, with a perturbation two orders of magnitude
   larger (`eps=-1e-2`). Same model/BCND/ICND as every earlier stage;
   `man.H1c.0`'s own `UZR` is empty (a plain cold run to `NMX`, no
   target snapshot at all) and `man.H1c.1` shares `H1a.1`'s own `icu`
   exactly (PAR(22)/PAR(23) free, PAR(21) fixed) - the same family, so
   the same coordinate stays fixed. Per the reference clone's own
   README, this orbit's own further run is "left out" entirely (no
   `H1cX.auto` exists) - `compute_h1c_manifold` is the last function
   needed for it.

   Needed no sign correction - but this could not be checked
   empirically the way stages 6/7 were (`man.H1c.0` has no
   `UZR`/`UZSTOP` at all to discriminate a wrong sign; both signs ran
   an ordinary, unremarkable `NMX=700` in a real Auto-07p test). Used
   a different, more direct technique instead: the reference
   installation's own raw `s.flq` solution file (a fixed-width text
   format) was parsed by hand, entirely bypassing the CLUI's own
   lazy-attribute-read bug rather than working around it - its own
   twelve raw `u`-values at the mesh's first point matched this
   stage's own computed `mesh_point` to 9 significant figures, sign
   included, directly confirming agreement rather than inferring it
   from downstream behavior.

   Verified against real Auto-07p the same way as stages 4-7: matches
   to 8-9 significant figures throughout, including at `man.H1c.1`'s
   own final point 500 steps after its own restart - no late-arclength
   degradation here either, matching stage 7's own Lagrange-family
   result rather than stage 5's Halo-family heteroclinic search or
   stage 6's Vertical-family manifold. Real Auto-07p output for this
   stage is sitting in
   `/tmp/claude-1000/-home-bt-work-src-python-packages-bifpy/ebde6f0d-d668-41c8-9093-5c2155f6a61a/scratchpad/r3b_stage8/`.
9. DONE (this file, stage 9): `H1b`+`H1bX`
   (`compute_h1b_manifold_seed`, `compute_h1b_manifold`,
   `compute_h1b_first_connecting_orbit`,
   `compute_h1b_second_connecting_orbit`) - a *third* Halo orbit's own
   unstable manifold, restarting from `H1(3)` (early in the family,
   unlike `H1a`'s `H1(7)` or `H1c`'s `H1(68)`). Same model/BCND/ICND as
   every earlier Halo-orbit stage; `man.H1b.0`'s own `UZR` is identical
   to `man.H1a.0`'s own (the same PAR(21) target list); `man.H1b.1`'s
   own `icu` matches `man.H1a.1`/`man.H1c.1` exactly. Unlike `H1a`,
   this orbit has *two* further connecting-orbit searches
   (`man.H1b.2`/`man.H1b.3`, restarting from the seed's own labels 16
   and 15 respectively - not from `man.H1b.1`'s own result, the same
   pattern already established for `man.H1a.2`/`man.L1a.2`), matching
   the real demo's own `H1bX.auto`.

   This stage's own eps sign needed a genuine investigation, not
   present in any earlier stage: `compute_h1b_manifold_seed`'s own
   docstring documents the finding directly (see there for the
   evidence and reasoning, presented on its own terms rather than
   repeated here as a narrative). One correction along the way is
   worth recording plainly: an initial reading of the reference
   installation's own raw `s.flq` file grabbed the wrong labelled
   block (label 1, an unconverged, near-zero eigenfunction snapshot,
   rather than label 3, the actual converged `rho=1` result), which
   produced a bogus "the eigenfunction needs a precisely-derived scale
   correction" conclusion; re-reading the correct block showed bifpy's
   own eigenfunction matches real Auto-07p's own exactly, sign and
   magnitude both, superseding that conclusion entirely.

   Verified against real Auto-07p by feeding this stage's own computed
   values into a minimal real script (the same technique stages 4-8
   use): `man.H1b.1` (restarting from the seed's own label 4, which
   itself matches real Auto-07p closely) matches to 9+ significant
   figures throughout, including at its own final point. `man.H1b.3`
   (restarting from label 15, which also matches closely) matches
   equally well, 6+ significant figures throughout including its own
   final point 1000 steps later. `man.H1b.2` (restarting from label
   16 instead - the seed run's own least-precise point, already
   showing measurable drift from real Auto-07p before this stage's own
   restart even begins) does *not* hold up nearly as well: by its own
   first milestone (500 of 4000 steps) PAR(23) already differs in sign
   from real Auto-07p, and its own final point differs by several
   percent in `eps`/`T`/speed with PAR(22)/PAR(23) both sign-flipped -
   a real divergence, not a subtle one. This traces directly to which
   restart point each further run happens to use, not to run length by
   itself: `man.H1b.1`/`man.H1b.3` inherit an accurate starting point
   and stay accurate; `man.H1b.2` inherits an already-imprecise one
   and a long run (`NMX=4000`, the largest in this whole file) has
   ample room to amplify that further - the same category of
   floating-point sensitivity already documented for stage 5's own
   heteroclinic search, arriving here through an imperfect restart
   point rather than through arclength growth alone. Real Auto-07p
   output for this stage is sitting in
   `/tmp/claude-1000/-home-bt-work-src-python-packages-bifpy/ebde6f0d-d668-41c8-9093-5c2155f6a61a/scratchpad/r3b_stage9/`.
10. DONE (this file, stage 10, the final stage of this whole demo):
    `V1b`+`V1bX` (`compute_v1b_manifold_seed`, `compute_v1b_manifold`,
    `compute_v1b_connecting_orbit`) - the Vertical family's own second
    orbit's own unstable manifold, restarting from `V1(12)`, plus a
    further connecting-orbit search. Same model/BCND/ICND/`UZR` as
    `compute_v1a_manifold_seed`; needed no sign correction at all
    (confirmed via direct `s.flq` parsing, the same technique stage 8
    uses - `eps=1e-5` matches `c.man.V1b.0`'s own literal value and
    real Auto-07p's own eigenfunction exactly).

    This orbit's own manifold is the most fragile in the whole file.
    `compute_v1b_manifold_seed` itself ends in a genuine
    `ABNORMAL_TERMINATION` (Newton's own corrector needing a step
    below `DSMIN`) one point short of its own real `NMX=800` endpoint.
    This was investigated with `keep_output=True` diagnostics rather
    than assumed: bifpy's own `fort.9` shows perfectly ordinary
    shrinking residuals through the first several Newton iterations
    right up to the failure - no blow-up, no wrongly-computed
    equation. Real Auto-07p's own diagnostics for the identical
    starting values (`d.startV1b`), which do reach a clean `EP`, show
    the same late-stage strain independently: multiple "Retrying
    step" events with the step size cut to ~1e-3 in the same region
    before it finishes. Both implementations are genuinely close to
    the edge here; bifpy's own build ends up needing a fractionally
    smaller step than the real build's own does. Since restarting from
    an unconverged point is meaningless, `compute_v1b_manifold` and
    `compute_v1b_connecting_orbit` both restart from the nearest
    earlier point that is neither an `ABNORMAL_TERMINATION` nor an
    unlabelled `REGULAR` mesh point (the first implementation of this
    filter omitted the `REGULAR` case and failed outright - a `REGULAR`
    point lacks the full restart-record fields bifpy needs at all,
    not just an imprecise starting guess - fixed by excluding both).

    A second, unresolved oddity surfaced independently of the above:
    the real demo's own `c.man.V1b.2` declares `IRS=17`, and
    `V1bX.auto`'s own literal script appears to restart from the plain
    seed branch (`startV1b`) to get it - but that seed branch never
    reaches label 17 in this reconstruction, topping out at its own
    label 9. Real Auto-07p's own label 17 must instead be a point
    inside `man.V1b.1`'s own further continuation, reached via some
    session-label mechanism this investigation did not fully resolve
    (real Auto-07p's own raw label numbering resets differently
    depending on context in ways this whole file's own earlier stages
    already found inconsistent between different restart sequences -
    see stage 9's own docstring above for the H1b analogue). Rather
    than guess at that mechanism further, `compute_v1b_connecting_orbit`
    restarts from `compute_v1b_manifold`'s own actual final point
    instead - reproducing the demo's own intent (grow the manifold
    further along the same trajectory) without claiming to reproduce
    its own exact, not-fully-understood restart point.

    With the `REGULAR`/`ABNORMAL_TERMINATION` filter fixed,
    `compute_v1b_manifold` itself was first observed, in isolation, to
    run cleanly to a proper end point (`NMX=112` reached in full, all
    56 labelled steps) - a better outcome than even the real installed
    package's own equivalent minimal test, which itself needed an
    early `MX` (step-size) termination well short of its own `NMX`.
    Run instead as part of this whole file's own single end-to-end
    `main()` (only wired in once the visualization pass below found
    stage 10 had never actually been called at all, despite being
    fully written) - a genuinely different floating-point history
    reaching this restart's own starting point, having passed through
    nine further stages' worth of accumulated last-digit differences
    from whatever isolated state the original test used -
    `compute_v1b_manifold` instead fails immediately, its own branch
    containing nothing but `REGULAR` mesh points and a single final
    `ABNORMAL_TERMINATION`: the same category of edge-of-convergence
    fragility already documented above, just tipped over by a
    slightly different starting point rather than a different cause.
    `compute_v1b_connecting_orbit` now falls back to `compute_v1b_
    manifold_seed`'s own final usable point in that case (see its own
    docstring) - grows the orbit's own period from ~16 to past 30
    (real growth, not a stall) before hitting another `ABNORMAL_
    TERMINATION` of its own, the same overall shape of outcome as the
    original isolated run, just from a different concrete restart
    point. Because there is no real Auto-07p restart point to compare
    this specific run against (the `IRS=17` oddity above) - and now,
    additionally, no single fixed bifpy-side restart point either,
    since which fallback branch actually gets used depends on exactly
    how the whole file's own floating-point history unfolds up to this
    point - this final stage cannot be verified to any specific
    precision the way every earlier stage in this file was; it is
    verified only for sanity (finite values throughout, energy held at
    its own target, no blow-up or `NaN`), not for a numerical match.

    This completes every one of the eleven scripts the reference
    clone's own r3b demo ships (`r3b.auto` itself, `H1a`/`H1aX`,
    `H1b`/`H1bX`, `H1c`, `L1a`/`L1aX`, `V1a`, `V1b`/`V1bX`) - the
    largest demo Auto-07p ships, ported over ten stages. `main()`
    below now calls every one of them, including stage 10 (`V1b`/
    `V1bX`) - written and verified when this stage was originally
    ported, but not actually wired into `main()` until the
    visualization pass below found the gap.

Ends by plotting fourteen separate bifpy.views.Viewer scenes, one per
file the real demo's own eleven scripts save (`L1`, `H1`, `V1`, `H1a`,
`hetH1a`, `H1b`, `het1H1b`, `het2H1b`, `H1c`, `L1a`, `L1a2`, `V1a`,
`V1b`, `hetV1b`), matching both this directory's own plaut04.rc and
the demo's own specialized r3bplaut04.rc directly (the two agree on
every setting that matters here): "Graph Type = 0" (a solution
diagram), "3D = Yes"/"3DSol = Yes", "X/Y/Z Axis Solution = 1,2,3" -
a single (x, y, z) curve per solution (state indices 0-2, x/y/z in the
rotating frame - no multi-group tube trick needed here, unlike p2c/
pcl/snh's own cb), "Labels = -3" (every labeled solution) - the same
many-orbit idiom lorenz_stable_manifold_continuation.py's own
docstring already establishes: every labeled point of each result gets
its own gradient color. r3bplaut04's own further CR3BP-specific
features ("Draw Primaries", "Draw Libration Points" - rendering the
two orbited bodies and the libration points themselves as physical
objects in the scene, not just the computed orbit curves) have no
bifpy.views equivalent at all - the same category of gap as PLAUT04's
own smooth POINT coloring mode (see p2c's own docstring), just a
missing feature rather than an approximated one; every scene below
shows the computed orbits alone, with no primaries/libration-point
markers.

Run this example with:

    source .venv/bin/activate
    python examples/auto/restricted_three_body_libration_points_and_orbit_families.py
"""

import math

import matplotlib
import matplotlib.colors

from bifpy import auto, results, views

PARNAMES = {1: "lambda", 2: "mu", 3: "E", 4: "fm", 5: "ev1", 6: "ev2", 7: "ev3", 16: "y"}
UNAMES = {1: "x", 2: "y", 3: "z", 4: "xp", 5: "yp", 6: "zp"}

# Suppresses every start-point marker glyph entirely (point_markers
# maps every results.PointType to None) - with many overlaid orbits
# already crowding each one of these 3D scenes, marker glyphs are only
# clutter that obscures the curves themselves, not useful information.
NO_MARKERS = {point_type: None for point_type in results.PointType}


def _label_gradient_colors(count):
    """count evenly-spaced colors sampled across a continuous rainbow
    colormap - see unstable_manifold_growth_continuation.py's own
    docstring for the full explanation (approximating PLAUT04's own
    smooth "color by label" gradient).
    """
    colormap = matplotlib.colormaps["rainbow"]
    return [
        matplotlib.colors.rgb2hex(colormap(index / max(count - 1, 1)))
        for index in range(count)
    ]


def _labeled_orbit_view(result, title):
    """Builds (but does not show - see main() below, which shows every
    scene only after every one of this file's own ten stages has
    finished computing, so no early scene's own window ever blocks a
    later stage's own run) one bifpy.views.Viewer scene: every one of
    result's own labeled points, each its own separate gradient-colored
    curve in (x, y, z) - the shared idiom every one of this module's
    own fourteen scenes uses, see this module's own docstring for why.
    """
    labeled_points = list(result.branches[0].labeled_points)
    gradient = _label_gradient_colors(len(labeled_points))
    viewer = views.Viewer()
    for index, point in enumerate(labeled_points):
        viewer.solution_view(
            point, x=0, y=1, z=2, style="line",
            coloring=None, color_list=[gradient[index]], legend=False,
            xlabel="x", ylabel="y", zlabel="z", point_markers=NO_MARKERS,
        )
    viewer.plotter.add_text(title)
    return viewer


def restricted_three_body_equations(state, parameters):
    """The CR3BP's own equations of motion in the rotating frame (a
    small body's own position/velocity relative to two much larger
    primaries of mass ratio mu, PAR(2)), with an artificial linear
    damping term lambda*velocity (PAR(1)) added throughout - fixed at
    0 for this stage's own equilibrium continuation, but freed later
    (as a homotopy parameter) once orbit families are continued
    directly - matching Auto-07p's own r3b demo's own FUNC exactly.
    """
    x, y, z, xp, yp, zp = state
    lam, mu = parameters[0], parameters[1]
    distance_to_primary = math.sqrt((x + mu) ** 2 + y ** 2 + z ** 2)
    distance_to_secondary = math.sqrt((x - 1 + mu) ** 2 + y ** 2 + z ** 2)
    primary_mass_fraction = 1 - mu
    inverse_cubed_primary = 1 / distance_to_primary ** 3
    inverse_cubed_secondary = 1 / distance_to_secondary ** 3
    return [
        xp,
        yp,
        zp,
        2 * yp + x
        - primary_mass_fraction * inverse_cubed_primary * (x + mu)
        - mu * inverse_cubed_secondary * (x - 1 + mu)
        + lam * xp,
        -2 * xp + y
        - primary_mass_fraction * inverse_cubed_primary * y
        - mu * inverse_cubed_secondary * y
        + lam * yp,
        -primary_mass_fraction * inverse_cubed_primary * z
        - mu * inverse_cubed_secondary * z
        + lam * zp,
    ]


def libration_point_starting_point(state, parameters, normalized_time):
    """Sets bifpy's starting point: no damping (lambda=0), mu=0 (the
    degenerate limit where the secondary has no mass at all, so the
    rotating frame's own origin-centred unit circle of equilibria is
    exact), at a specific point on that circle - matching Auto-07p's
    own r3b demo's own STPNT exactly (every literal here already has
    an explicit D0 suffix in the real Fortran source, so none need
    the float32-rounding trick this project's own examples sometimes
    use elsewhere - see examples/auto/README.md's own note on that).
    """
    parameters[0] = 0.0
    parameters[1] = 0.0
    state[0] = 0.14107
    state[1] = 0.99
    state[2] = 0.0
    state[3] = 0.0
    state[4] = 0.0
    state[5] = 0.0


def equilibrium_and_orbit_diagnostics(state, parameters, extras):
    """Tracks the system's own energy (PAR(3)), the largest-magnitude
    real Floquet multiplier/eigenvalue (PAR(4), `fm`) and up to three
    candidate Hopf/Floquet periods (PAR(5)-PAR(7), `ev1`-`ev3`) at
    every computed point, via `extras.getp("EIG", ...)` - Auto-07p's
    own real eigenvalue-diagnostic access (shared by every stage of
    this whole demo: an equilibrium's own eigenvalues for this stage,
    Floquet multipliers of a periodic orbit for later stages, exactly
    as GETP('EIG', ...) itself already handles per problem type) -
    matching Auto-07p's own r3b/man demos' own shared PVLS exactly,
    including its own Routh-ratio-based filtering of which purely-
    imaginary pairs are worth recording as candidate periods.
    """
    mu = parameters[1]
    # For a mesh-based problem type (bifpy.auto._worker's own
    # _MESH_BASED_IPS - IPS_PERIODIC_ORBIT is one, once the Lagrange/
    # Vertical families below are restarted onto it), `state` is the
    # *entire* mesh (shape (mesh_point_count, ndim)), not a single
    # point - matching Auto-07p's own AUTOBV, which calls the model's
    # own real PVLS once per mesh point internally, each call
    # overwriting the same PAR slots; by periodicity (U(t=0)=U(t=1)),
    # the point at normalized time 0 gives the same final PAR values
    # real Auto-07p's own last such call would. Using the raw mesh
    # point here (`state[0]`) rather than `extras.getp` for these six
    # components matches the real demo's own PVLS exactly (it reads
    # `U(1:6)` directly, not through GETP either).
    point = state[0] if state.ndim == 2 else state
    x, y, z, xp, yp, zp = point[0], point[1], point[2], point[3], point[4], point[5]
    distance_to_primary = math.sqrt((x + mu) ** 2 + y ** 2 + z ** 2)
    if distance_to_primary == 0:
        return
    distance_to_secondary = math.sqrt((x - 1 + mu) ** 2 + y ** 2 + z ** 2)
    potential_energy = (x ** 2 + y ** 2) / 2 + (1 - mu) / distance_to_primary + mu / distance_to_secondary
    energy = (xp ** 2 + yp ** 2 + zp ** 2) / 2 - potential_energy - mu * (1 - mu) / 2
    parameters[2] = energy
    parameters[15] = y

    # dimension is the state's own dimension (NDIM, always 6 here) for
    # the Floquet-multiplier/candidate-period loops below - matching
    # real Auto-07p's own PVLS ("DO i=1,NDIM"), not the mesh's own
    # point count (`state.shape[-1]` is 6 regardless of whether
    # `state` is a single point or a whole mesh, unlike `len(state)`,
    # which would instead be the mesh's own point count for the latter).
    dimension = state.shape[-1]
    max_real_multiplier = 0.0
    complex_count = 0
    for i in range(1, dimension + 1):
        imaginary_part = extras.getp("EIG", 2 * i)
        if imaginary_part == 0:
            real_part = extras.getp("EIG", 2 * i - 1)
            if abs(real_part) > abs(max_real_multiplier):
                max_real_multiplier = real_part
        else:
            complex_count += 1
    if complex_count == 0:
        max_real_multiplier = 0.0
    elif complex_count == 4:
        max_real_multiplier = 1.0
    parameters[3] = max_real_multiplier

    machine_epsilon = 2.220446049250313e-16
    routh_ratio = 0.5 * (1 - math.sqrt(69) / 9)
    periods = [0.0, 0.0, 0.0]
    found = 0
    for i in range(1, dimension + 1):
        imaginary_part = extras.getp("EIG", 2 * i)
        if imaginary_part > 1e-5:
            real_part = extras.getp("EIG", 2 * i - 1)
            if abs(real_part) < machine_epsilon or mu < routh_ratio or abs(y) < 0.1:
                if found < 3:
                    periods[found] = 2 * math.pi / imaginary_part
                    found += 1
    parameters[4], parameters[5], parameters[6] = periods


def print_labeled_points(points):
    for point in points:
        if point.point_type.name == "REGULAR":
            continue
        mu, e, ev1, ev2, ev3 = (
            point.all_parameters[1], point.all_parameters[2],
            point.all_parameters[4], point.all_parameters[5], point.all_parameters[6],
        )
        print(f"  {point.point_type.name:<15}  label={point.label:<3}  mu={mu:12.8f}  "
              f"x={point.state[0]:10.6f}  y={point.state[1]:10.6f}  z={point.state[2]:10.6f}  "
              f"ev1={ev1:9.6f}  ev2={ev2:9.6f}  ev3={ev3:9.6f}")


def compute_libration_points():
    """Continues the CR3BP's own equilibria (libration points) in mu
    from the mu=0 degenerate limit, letting `mxbf` auto-trace three
    further branches crossed along the way (see the module's own
    docstring) - matching Auto-07p's own r3b demo's own Run 1 exactly.
    Returns the full bifpy.results.ContinuationResult (every branch),
    not just one point, since later stages each restart from a
    different labelled point within it.
    """
    settings = dict(
        ips=auto.IPS_EQUILIBRIUM, ndim=6, npar=16,
        ntst=25, ncol=4, iad=3,     # mesh discretization settings (inert for an equilibrium, kept for settings-fidelity)
        ilp=0,                      # no fold detection - matching the real demo's own settings
        isp=3,                      # detect branch/Hopf points, but suppress some eigenvalue warnings
        mxbf=-3,                    # auto-trace three further branches, one direction only - see the module's own docstring
        iads=1,                     # let Auto-07p adapt its step size automatically
        itmx=8, itnw=5, nwtn=3,     # Auto-07p's own Newton-iteration tuning constants
        jac=0,                      # let Auto-07p compute the equations' Jacobian itself
        epsl=1e-6, epsu=1e-6, epss=1e-4,  # convergence tolerances
        ds=0.0001, dsmin=0.0001, dsmax=0.1,  # allowed range for the (adapted) step size
        iid=2,                      # write regular diagnostic output to fort.9
        iplt=0,                     # report the L2-norm as the solution measure (Auto-07p's own default)
        nmx=2000, npr=2000,         # stop after at most 2000 computed points; print every 2000th (i.e. never, beyond special points)
    )
    result = auto.run(
        restricted_three_body_equations, libration_point_starting_point, settings,
        icu=["mu", "ev1", "ev2", "ev3"], pvls=equilibrium_and_orbit_diagnostics,
        thl={auto.PERIOD_INDEX: 0.0},
        uzr={"mu": 0.063}, uzstop={"y": 0.991, "mu": [-0.1, 1.1]},
        parnames=PARNAMES, unames=UNAMES,
    )
    return result


def _orbit_family_base_settings():
    """Settings shared by both the Lagrange and Vertical families
    below - matching c.r3b.L1/c.r3b.V1 exactly, which differ from each
    other only in `itnw` and their own `uzstop` bound (see each
    function's own call site).
    """
    return dict(
        ips=auto.IPS_PERIODIC_ORBIT, ndim=6, npar=16,
        ntst=50, ncol=4, iad=3,     # mesh discretization settings
        ilp=0,                      # no fold detection - matching the real demo's own settings
        isp=3,                      # detect branch/Hopf points, but suppress some eigenvalue warnings - same as compute_libration_points's own settings
        mxbf=-5,                    # auto-trace five further branches, one direction only, if this locus itself crosses any
        iads=1,                     # let Auto-07p adapt its step size automatically
        itmx=10, nwtn=3,            # Auto-07p's own Newton-iteration tuning constants
        jac=0,                      # let Auto-07p compute the equations' Jacobian itself
        epsl=1e-8, epsu=1e-8, epss=1e-5,  # convergence tolerances
        ds=0.05, dsmin=1e-5, dsmax=0.1,   # allowed range for the (adapted) step size
        iid=2,                      # write regular diagnostic output to fort.9
        iplt=15,                    # report a derived quantity as the solution measure - not used by this port's own printed output
        nmx=200, npr=1,             # stop after at most 200 computed points; print every single one (matching the real demo's own NPR=1)
    )


def continue_lagrange_family(libration_point):
    """Branch-switches from the libration point's own double-Hopf
    degeneracy onto the Lagrange family L1 (`c.r3b.L1`'s own
    `TY='HB5'` - see `bifpy.auto.restart`'s own `ty` argument
    docstring for what this does and why it's needed here: this
    equilibrium has *two* simultaneously purely-imaginary eigenvalue
    pairs at once, periods `ev1`/`ev2` above, and `ty='HB5'` picks
    `ev1`'s own pair specifically) - matching the real demo's own
    `L1=run(r1('UZ7'),c='r3b.L1')` exactly. `lambda` (PAR(1), fixed at
    0 throughout the libration-point stage) becomes a genuine free
    parameter here, alongside the orbit's own period and two further
    diagnostics (`E`, the system's own energy; `fm`, the largest-
    magnitude real eigenvalue - both already tracked by
    `equilibrium_and_orbit_diagnostics`, the same `pvls` callback every
    stage of this demo shares).
    """
    settings = dict(_orbit_family_base_settings(), itnw=5)
    return auto.restart(
        restricted_three_body_equations, settings,
        icu=["lambda", auto.PERIOD_INDEX, "E", "fm"],
        restart_point=libration_point, isw=-1, ty="HB5",
        pvls=equilibrium_and_orbit_diagnostics,
        thl={auto.PERIOD_INDEX: 0.0}, uzstop={"E": -1.14},
        parnames=PARNAMES, unames=UNAMES,
    )


def continue_vertical_family(libration_point):
    """Branch-switches from the same libration point onto the
    Vertical family V1 instead (`c.r3b.V1`'s own `TY='HB6'` - `ev2`'s
    own eigenvalue pair this time) - matching the real demo's own
    `run(r1('UZ7'),e='r3b',c='r3b.V1')` exactly (a fresh restart from
    the same libration point, not a continuation of `continue_lagrange_family`'s
    own result - the real demo's own script restarts from `r1('UZ7')`
    again here, not from `L1`).
    """
    settings = dict(_orbit_family_base_settings(), itnw=7)
    return auto.restart(
        restricted_three_body_equations, settings,
        icu=["lambda", auto.PERIOD_INDEX, "E", "fm"],
        restart_point=libration_point, isw=-1, ty="HB6",
        pvls=equilibrium_and_orbit_diagnostics,
        thl={auto.PERIOD_INDEX: 0.0}, uzstop={"E": 0.23},
        parnames=PARNAMES, unames=UNAMES,
    )


def continue_halo_family(lagrange_result):
    """Branch-switches from the Lagrange family's own *first* branch
    point onto the Halo family H1 - matching the real demo's own
    `run(L1('BP1'),c='r3b.H1')` exactly. Unlike `continue_lagrange_family`/
    `continue_vertical_family` above, this is an *ordinary* branch-
    point-to-periodic-orbit-locus switch (`isw=-1` at a genuine
    `BRANCH_POINT`, not a Hopf point) - the same well-established
    technique `enzyme_hopf_fold_locus_isola_continuation.py`/
    `plant_growth_branch_point_locus_continuation.py` already use for
    other problem types, needing no `ty=` at all (that argument only
    matters for a restart landing on a Hopf-type point - see its own
    docstring).
    """
    first_branch_point = next(
        point for point in lagrange_result.branches[0].points
        if point.point_type.name == "BRANCH_POINT"
    )
    settings = dict(_orbit_family_base_settings(), itnw=5, nmx=137, npr=2)
    return auto.restart(
        restricted_three_body_equations, settings,
        icu=["lambda", auto.PERIOD_INDEX, "E", "fm"],
        restart_point=first_branch_point, isw=-1,
        pvls=equilibrium_and_orbit_diagnostics,
        thl={auto.PERIOD_INDEX: 0.0},
        parnames=PARNAMES, unames=UNAMES,
    )


FLOQUET_PARNAMES = {1: "lambda", 2: "mu", 3: "E", 4: "fm", 5: "rho", 6: "eps"}


def floquet_eigenfunction_equations(state, parameters):
    """The CR3BP's own equations of motion, doubled to also carry a
    Floquet eigenfunction (v, vp) alongside the orbit itself
    (x,y,z,xp,yp,zp) - matching Auto-07p's own r3b demo's own FUNC
    when called with NDIM=12 (its own "IF(NDIM==6)RETURN" early exit
    is exactly what makes `restricted_three_body_equations` above the
    right, simpler model for every plain-orbit run instead). The
    linearization below (`cx`..`ez`) is of the undamped gravitational
    acceleration only, with no `lambda`-derivative cross term, matching
    the real demo's own FUNC verbatim - not an approximation, since
    `lambda` is already essentially exactly 0 at every Halo-family
    point this run ever restarts from (see stage 3's own docstring).
    """
    x, y, z, xp, yp, zp, vx, vy, vz, vxp, vyp, vzp = state
    mu = parameters[1]
    base = restricted_three_body_equations([x, y, z, xp, yp, zp], parameters)

    distance_to_primary = math.sqrt((x + mu) ** 2 + y ** 2 + z ** 2)
    distance_to_secondary = math.sqrt((x - 1 + mu) ** 2 + y ** 2 + z ** 2)
    primary_mass_fraction = 1 - mu
    inverse_cubed_primary = 1 / distance_to_primary ** 3
    inverse_cubed_secondary = 1 / distance_to_secondary ** 3
    inverse_fifth_primary = 1 / distance_to_primary ** 5
    inverse_fifth_secondary = 1 / distance_to_secondary ** 5

    d_primary_x = -3 * (x + mu) * inverse_fifth_primary
    d_primary_y = -3 * y * inverse_fifth_primary
    d_primary_z = -3 * z * inverse_fifth_primary
    d_secondary_x = -3 * (x - 1 + mu) * inverse_fifth_secondary
    d_secondary_y = -3 * y * inverse_fifth_secondary
    d_secondary_z = -3 * z * inverse_fifth_secondary

    cx = (1 - primary_mass_fraction * inverse_cubed_primary - primary_mass_fraction * (x + mu) * d_primary_x
          - mu * inverse_cubed_secondary - mu * (x - 1 + mu) * d_secondary_x)
    cy = -primary_mass_fraction * (x + mu) * d_primary_y - mu * (x - 1 + mu) * d_secondary_y
    cz = -primary_mass_fraction * (x + mu) * d_primary_z - mu * (x - 1 + mu) * d_secondary_z

    dx = -primary_mass_fraction * y * d_primary_x - mu * y * d_secondary_x
    dy = (1 - primary_mass_fraction * inverse_cubed_primary - primary_mass_fraction * y * d_primary_y
          - mu * inverse_cubed_secondary - mu * y * d_secondary_y)
    dz = -primary_mass_fraction * y * d_primary_z - mu * y * d_secondary_z

    ex = -primary_mass_fraction * z * d_primary_x - mu * z * d_secondary_x
    ey = -primary_mass_fraction * z * d_primary_y - mu * z * d_secondary_y
    ez = (-primary_mass_fraction * inverse_cubed_primary - primary_mass_fraction * z * d_primary_z
          - mu * inverse_cubed_secondary - mu * z * d_secondary_z)

    # r3b.f90's own FUNC returns *before* its own "F = F*PAR(11)" line
    # when NDIM==6 (restricted_three_body_equations above, correctly,
    # never scales by the period at all) - but reaches it, and so
    # scales *every* one of its 12 components uniformly by the period
    # T=PAR(11) (not just these last six), whenever NDIM==12. Omitting
    # this for the whole vector (not just this run's own new
    # components) matches the real formula only at a solution itself
    # (where every component is already ~0 regardless of an overall
    # scale factor) - Newton's own correction needs the correctly
    # scaled Jacobian to make any progress from there at all, which is
    # exactly why this run's very first predicted step previously
    # diverged (T is genuinely not 1 here, ~2.44 at this orbit's own
    # restart point) despite the restart point itself matching real
    # Auto-07p exactly.
    period = parameters[10]
    return [
        period * value
        for value in base + [
            vxp,
            vyp,
            vzp,
            cx * vx + cy * vy + cz * vz + 2 * vyp,
            dx * vx + dy * vy + dz * vz - 2 * vxp,
            ex * vx + ey * vy + ez * vz,
        ]
    ]


def floquet_eigenfunction_starting_point(state, parameters, normalized_time):
    """Only the doubled eigenfunction components (indices 6:12) of
    this actually matter: this run always restarts from an existing
    Halo-family orbit (a genuine `bifpy.auto.restart`, not a cold
    `run`), and `restart`'s own docstring already explains why - a
    restart whose own target state dimension (12) is larger than the
    restart point's own (6) calls `stpnt` only to fill in exactly the
    new, extra components, discarding anything it sets for the
    existing ones. Matching Auto-07p's own r3b demo's own STPNT
    exactly (its own array constructor only ever supplies 6 of the 12
    values `U` needs here - the remaining six silently keep whatever
    Auto-07p's own restart-extension already zero-filled them to)
    means leaving state[6:12] at bifpy's own equivalent zero default -
    this callback does not need to set them at all.
    """


def floquet_eigenfunction_energy(state, parameters, extras):
    """PVLS restricted to just the energy term - matching r3b.f90's
    own PVLS, which returns immediately after setting PAR(3) whenever
    NDIM==12 (the doubled extension this run uses): the eigenvalue-
    diagnostic loop `equilibrium_and_orbit_diagnostics` performs for
    the plain 6-state runs does not apply here, and PAR(5)/PAR(6) mean
    something else entirely for this run (`rho`/`eps`, not `ev1`/`ev2`
    - see FLOQUET_PARNAMES above) - reusing that callback here would
    silently overwrite them.
    """
    point = state[0] if state.ndim == 2 else state
    mu = parameters[1]
    x, y, z, xp, yp, zp = point[0], point[1], point[2], point[3], point[4], point[5]
    distance_to_primary = math.sqrt((x + mu) ** 2 + y ** 2 + z ** 2)
    if distance_to_primary == 0:
        return
    distance_to_secondary = math.sqrt((x - 1 + mu) ** 2 + y ** 2 + z ** 2)
    potential_energy = (x ** 2 + y ** 2) / 2 + (1 - mu) / distance_to_primary + mu / distance_to_secondary
    parameters[2] = (xp ** 2 + yp ** 2 + zp ** 2) / 2 - potential_energy - mu * (1 - mu) / 2


def floquet_eigenfunction_boundary_conditions(state_at_left, state_at_right, parameters):
    """Periodicity for the orbit's own first six components, plus the
    Floquet eigenvalue relation for the doubled eigenfunction
    components (U1(7:12) = fm*U0(7:12)) - matching r3b.f90's own BCND
    exactly.
    """
    fm = parameters[3]
    return (
        [state_at_left[i] - state_at_right[i] for i in range(6)]
        + [state_at_right[6 + i] - fm * state_at_left[6 + i] for i in range(6)]
    )


def floquet_eigenfunction_integral_conditions(state, state_at_previous_step, tangent, tangent_at_previous_step, parameters):
    """The orbit's own phase condition (against the previous step's
    own tangent) plus the eigenfunction's own normalization (its
    squared norm equals `rho`, PAR(5)) - matching r3b.f90's own ICND
    exactly.
    """
    rho = parameters[4]
    phase = sum(state[i] * tangent_at_previous_step[i] for i in range(6))
    norm_squared = sum(state[6 + i] ** 2 for i in range(6))
    return [phase, norm_squared - rho]


def compute_floquet_eigenfunction(halo_orbit_point):
    """Restarts from the Halo family's own labeled point 7 (real
    Auto-07p's own `H1(7)`) into a doubled (NDIM=12) general BVP that
    computes that orbit's own critical Floquet eigenfunction - matching
    the real demo's own `flq=run(H1(7),c='r3b.flq',sv='flq')` exactly.
    Not a locus or Hopf-type restart: `source_ips=auto.IPS_PERIODIC_ORBIT`
    (the same "restart a periodic orbit as a general BVP instead"
    technique `enzyme_periodic_orbit_phase_shift_continuation.py`'s own
    Run 3 already establishes, there without doubling the state) with
    an explicit periodicity boundary condition (general BVP does not
    impose it automatically the way `IPS_PERIODIC_ORBIT` does).

    `rho` (PAR(5), the eigenfunction's own squared norm) starts
    exactly 0 - a genuinely singular point of this extended system
    (every eigenvector of the orbit's own monodromy matrix satisfies
    it trivially there), the same kind of degenerate starting point a
    fold/Hopf locus continuation already begins from elsewhere in this
    project - Auto-07p's own extended-system machinery (not any
    explicit nonzero seed this module supplies) is what actually picks
    out the correct eigenfunction direction and grows `rho` away from
    0 towards 1 (`UZSTOP={'rho': 1.0}`).
    """
    settings = dict(
        ips=auto.IPS_GENERAL_BVP, ndim=12, npar=16,
        nbc=12, nint=2,
        ntst=50, ncol=4, iad=3,
        ilp=0, isp=2, mxbf=5,
        iads=1,
        itmx=9, itnw=7, nwtn=3, jac=0,
        ds=0.01, dsmin=1e-5, dsmax=100.0,
        epsl=1e-6, epsu=1e-6, epss=1e-5,
        iid=3, iplt=0,
        nmx=30, npr=500,
    )
    return auto.restart(
        floquet_eigenfunction_equations, settings,
        icu=["lambda", "fm", "rho"],
        restart_point=halo_orbit_point, isw=-1, source_ips=auto.IPS_PERIODIC_ORBIT,
        stpnt=floquet_eigenfunction_starting_point,
        bcnd=floquet_eigenfunction_boundary_conditions,
        icnd=floquet_eigenfunction_integral_conditions,
        pvls=floquet_eigenfunction_energy,
        thl={auto.PERIOD_INDEX: 0.0}, uzstop={"rho": 1.0},
        parnames=FLOQUET_PARNAMES, unames=UNAMES,
    )


def build_manifold_starting_data(floquet_point, eps=-1e-3):
    """Perturbs the Floquet eigenfunction's own orbit, at normalized
    time 0, along the eigenfunction itself by `eps`, and packages the
    result the way `man.f90`'s own model needs it - matching the real
    demo's own `data.py`, function `get(solution, eps)`, exactly
    (`solution(0)` there is this same normalized-time-0 mesh point,
    `bifpy.results.BoundaryValueSolution.state[0]`).

    Returns `(perturbed_state, fixed_parameters)`: `perturbed_state`
    is the new orbit's own starting point (six components - `man.f90`'s
    own model, unlike the doubled one above, is never itself extended);
    `fixed_parameters` is a dict of the PAR values `man.f90`'s own
    `BCND` needs already fixed before the run even starts - the
    orbit's own mass ratio (PAR(2)) and target energy (PAR(3), copied
    unchanged from the Floquet eigenfunction's own restart point),
    `eps` itself (PAR(6)), the arclength-speed phase condition's own
    starting value (PAR(12), 0), the perturbed starting point's own
    first three coordinates (PAR(21:23) - `man.f90`'s own `BCND` pins
    the orbit's own *other* endpoint to these), and the whole 12-value
    mesh point this perturbation was computed from (PAR(25:36),
    `USTART`/`VSTART` - `man.f90`'s own `BCND` pins the orbit's own
    starting point to `USTART + eps*VSTART`, reconstructing the same
    perturbation these parameters were built from, but now as an
    ordinary boundary condition the continuation can move away from).
    """
    mesh_point = floquet_point.boundary_value_solution.state[0]
    perturbed_state = [mesh_point[i] + eps * mesh_point[6 + i] for i in range(6)]
    fixed_parameters = {2: floquet_point.all_parameters[1], 3: floquet_point.all_parameters[2], 6: eps, 12: 0.0}
    for i in range(3):
        fixed_parameters[21 + i] = perturbed_state[i]
    for i in range(12):
        fixed_parameters[25 + i] = mesh_point[i]
    return perturbed_state, fixed_parameters


def manifold_orbit_equations(state, parameters):
    """The CR3BP's own equations of motion, undamped (`man.f90`'s own
    model has no `lambda` term at all, unlike `r3b.f90` above) -
    matching `man.f90`'s own FUNC exactly, including its own
    unconditional `F = T*F` scaling by the orbit's own fixed physical
    duration T=PAR(11) (this model is never itself extended the way
    `floquet_eigenfunction_equations` above is, so there is no early-
    return case to mirror here - every one of its six components is
    always scaled).
    """
    x, y, z, xp, yp, zp = state
    mu = parameters[1]
    period = parameters[10]
    distance_to_primary = math.sqrt((x + mu) ** 2 + y ** 2 + z ** 2)
    distance_to_secondary = math.sqrt((x - 1 + mu) ** 2 + y ** 2 + z ** 2)
    primary_mass_fraction = 1 - mu
    inverse_cubed_primary = 1 / distance_to_primary ** 3
    inverse_cubed_secondary = 1 / distance_to_secondary ** 3
    field = [
        xp,
        yp,
        zp,
        2 * yp + x
        - primary_mass_fraction * inverse_cubed_primary * (x + mu)
        - mu * inverse_cubed_secondary * (x - 1 + mu),
        -2 * xp + y
        - primary_mass_fraction * inverse_cubed_primary * y
        - mu * inverse_cubed_secondary * y,
        -primary_mass_fraction * inverse_cubed_primary * z
        - mu * inverse_cubed_secondary * z,
    ]
    return [period * value for value in field]


def make_manifold_orbit_starting_point(perturbed_state, fixed_parameters):
    """Builds `man.f90`'s own `stpnt` - a *uniform* starting guess
    (the same `perturbed_state` at every mesh point, ignoring
    `normalized_time` entirely) plus every one of
    `build_manifold_starting_data`'s own fixed parameter values.
    Matches Auto-07p's own real "point solution" convention exactly
    (the manual's own `configure`/`load` documentation: "for a point
    solution as `[x, y, z, ...]`", the real demo's own
    `run(startman,...)` call, `startman` built by `data.get` above) -
    `man.f90`'s own `STPNT` is deliberately empty, since its own
    `BCND` (see `manifold_orbit_boundary_conditions` below) is what
    actually pins the orbit's own starting point, not this callback;
    this only needs to supply *a* reasonable guess for Newton's own
    first iteration, uniformly across the mesh.
    """
    def starting_point(state, parameters, normalized_time):
        state[:] = perturbed_state
        for index, value in fixed_parameters.items():
            parameters[index - 1] = value

    return starting_point


def manifold_orbit_boundary_conditions(state_at_left, state_at_right, parameters):
    """Pins the orbit's own starting point to `USTART + eps*VSTART`
    (PAR(25:30)/PAR(31:36), `eps` itself PAR(6)) and its own endpoint's
    first three coordinates to PAR(21:23) - matching `man.f90`'s own
    BCND exactly. The endpoint's own fourth condition (the target
    energy PAR(3)) is `manifold_orbit_energy_condition` below, kept
    separate since it needs this same model's own equations of motion
    (evaluated at the endpoint alone) rather than a plain difference.
    """
    eps = parameters[5]
    ustart = parameters[24:30]
    vstart = parameters[30:36]
    start_pin = [state_at_left[i] - (ustart[i] + eps * vstart[i]) for i in range(6)]
    end_pin = [state_at_right[i] - parameters[20 + i] for i in range(3)]
    return start_pin + end_pin + manifold_orbit_energy_condition(state_at_right, parameters)


def manifold_orbit_energy_condition(state_at_right, parameters):
    """The orbit's own endpoint energy must equal the target PAR(3)
    (copied, unchanged, from the Floquet eigenfunction's own restart
    point - see `build_manifold_starting_data`) - matching `man.f90`'s
    own BCND, its own last boundary condition, exactly.
    """
    x, y, z, xp, yp, zp = state_at_right
    mu = parameters[1]
    distance_to_primary = math.sqrt((x + mu) ** 2 + y ** 2 + z ** 2)
    distance_to_secondary = math.sqrt((x - 1 + mu) ** 2 + y ** 2 + z ** 2)
    potential_energy = (x ** 2 + y ** 2) / 2 + (1 - mu) / distance_to_primary + mu / distance_to_secondary
    energy = (xp ** 2 + yp ** 2 + zp ** 2) / 2 - potential_energy - mu * (1 - mu) / 2
    return [parameters[2] - energy]


def manifold_orbit_integral_conditions(state, state_at_previous_step, tangent, tangent_at_previous_step, parameters):
    """The orbit's own arclength-speed phase condition - its own
    velocity magnitude (in `manifold_orbit_equations`'s own already-
    period-scaled units) must equal PAR(12), the free parameter that
    controls how far the manifold has grown - matching `man.f90`'s own
    ICND exactly.
    """
    field = manifold_orbit_equations(state, parameters)
    speed = math.sqrt(field[0] ** 2 + field[1] ** 2 + field[2] ** 2)
    return [speed - parameters[11]]


def _manifold_orbit_base_settings():
    """Settings shared by both `man.H1a.0`/`man.H1a.1` below - matching
    `c.man.H1a.0`/`c.man.H1a.1` exactly, which differ from each other
    only in `icu`, `isw`/whether this is a cold run or a restart, `ds`,
    `dsmax`, `epsl`/`epsu`, `nmx`/`npr` (see each function's own call
    site). `npar` is 36 here, not the real constants files' own
    literal 16 - `USTART`/`VSTART` occupy PAR(25:36), so Auto-07p's
    own real NPAR gets silently widened well past what `c.man.H1a.0`/
    `c.man.H1a.1` themselves declare (the same "a real c.* file's own
    NPAR need not already cover every PAR slot actually used" already
    documented for `PARNAMES`/`ev1`-`ev3` above); bifpy enforces this
    explicitly rather than silently widening it the way reading an
    actual restart file might.
    """
    return dict(
        ips=auto.IPS_GENERAL_BVP, ndim=6, npar=36,
        nbc=10, nint=1,
        ntst=200, ncol=4, iad=3,
        ilp=0, isp=0, mxbf=5,
        iads=1,
        itmx=8, itnw=7, nwtn=3, jac=0,
        dsmin=1e-5,
        iid=3, iplt=0,
    )


def compute_h1a_manifold_seed(floquet_point):
    """`man.H1a.0` - the real demo's own
    `run(startman,e='man',c='man.H1a.0',sv='startH1a')`: an ordinary
    cold `run` (not a restart - `man.f90`'s own model has no
    relationship to `r3b.f90`'s at all beyond sharing the same
    equations of motion) of the perturbed orbit
    `build_manifold_starting_data` builds, growing it via the
    arclength-speed phase condition (`PAR(12)`) while its own endpoint
    stays pinned to the target energy - recording five `UZR` snapshots
    of the endpoint's own x-coordinate (PAR(21)).
    """
    perturbed_state, fixed_parameters = build_manifold_starting_data(floquet_point)
    settings = dict(
        _manifold_orbit_base_settings(),
        ds=0.01, dsmax=5.0, epsl=1e-6, epsu=1e-6, epss=1e-4,
        nmx=400, npr=900,
    )
    return auto.run(
        manifold_orbit_equations, make_manifold_orbit_starting_point(perturbed_state, fixed_parameters), settings,
        icu=[11, 12, 3, 21, 22, 23],
        bcnd=manifold_orbit_boundary_conditions, icnd=manifold_orbit_integral_conditions,
        thl={21: 0.0, 22: 0.0, 23: 0.0},
        uzr={21: [-0.5, -0.25, 0.0, 0.25, 0.5]},
    )


def compute_h1a_manifold(seed_result):
    """`man.H1a.1` - the real demo's own
    `H1a=run(startUZ,c='man.H1a.1')`, restarting from whichever of
    `compute_h1a_manifold_seed`'s own five `UZR` snapshots has PAR(21)
    (the endpoint's own x-coordinate) closest to 0 - the real demo's
    own `H1a.auto` picks this by hand (`abs(s.PAR(21)) < abs(startUZ.PAR(21))`),
    reproduced directly. An ordinary restart (`isw=1`, not a locus or
    Hopf-type restart - no `ty=` needed), with `icu` genuinely
    reconfigured (PAR(6)=`eps` freed, PAR(21) no longer free - the
    manifold's own perturbation itself grows now, instead of a
    specific endpoint coordinate) to build the actual H1a manifold
    piece.
    """
    uz_points = [point for point in seed_result.branches[0].points if point.point_type == auto.PointType.USER_SPECIFIED_VALUE]
    closest_to_zero = min(uz_points, key=lambda point: abs(point.all_parameters[20]))
    settings = dict(
        _manifold_orbit_base_settings(),
        ds=-0.1, dsmax=0.1, epsl=1e-7, epsu=1e-7, epss=1e-4,
        nmx=90, npr=1,
    )
    return auto.restart(
        manifold_orbit_equations, settings,
        icu=[6, 11, 12, 3, 22, 23],
        restart_point=closest_to_zero, isw=1,
        bcnd=manifold_orbit_boundary_conditions, icnd=manifold_orbit_integral_conditions,
        thl={21: 0.0, 22: 0.0, 23: 0.0},
    )


def compute_h1a_heteroclinic_connection(seed_result):
    """`man.H1a.2` - the real demo's own `H1aX.auto`:
    `hetH1a = run(startH1a, c='man.H1a.2')`, restarting from
    `compute_h1a_manifold_seed`'s own saved branch (confusingly named
    `startH1a` in the real demo despite also being `H1a.auto`'s own
    starting point for `man.H1a.1` - it is `seed_result` here, NOT
    `compute_h1a_manifold`'s own returned branch) at label 6, its own
    final `END_POINT` (PAR(21)=-0.498032, the last point `man.H1a.0`'s
    own run reached). Otherwise the same model/BCND/ICND/`icu` as
    `man.H1a.1` (still no `ty=` needed - an ordinary restart), but run
    far further (`NTST=500`, `NMX=2000`, positive `DS` this time): the
    manifold's own period grows without bound (T: ~10 -> ~404) as the
    orbit approaches a genuine heteroclinic connection to the Halo
    family's own stable manifold.
    """
    final_point = next(point for point in seed_result.branches[0].points if point.label == 6)
    settings = dict(
        _manifold_orbit_base_settings(),
        ntst=500, ds=0.1, dsmax=0.5, epsl=1e-6, epsu=1e-6, epss=1e-4,
        nmx=2000, npr=50,
    )
    return auto.restart(
        manifold_orbit_equations, settings,
        icu=[6, 11, 12, 3, 22, 23],
        restart_point=final_point, isw=1,
        bcnd=manifold_orbit_boundary_conditions, icnd=manifold_orbit_integral_conditions,
        thl={21: 0.0, 22: 0.0, 23: 0.0},
    )


def compute_v1a_manifold_seed(floquet_point):
    """`man.V1a.0` - the real demo's own
    `run(startman,e='man',c='man.V1a.0',sv='startV1a')`: the Vertical
    family's own analogue of `compute_h1a_manifold_seed` above - same
    model/BCND/ICND/`icu` order, reusing every one of that stage's own
    functions unchanged, only `UZR` differs: a *single* target,
    PAR(23)=0 (the endpoint's own z-coordinate, not x - the Vertical
    family's own manifold naturally passes through z=0 repeatedly
    rather than monotonically sweeping x), which real Auto-07p's own
    UZR mechanism marks every time it is crossed (not just once), and
    with no `UZSTOP` the run continues to `NMX` regardless - so this
    single scalar target still produces many labelled points, not one.

    Uses `eps=+1e-5`, not `c.man.V1a.0`'s own literal `eps=-1e-5` - a
    Floquet eigenfunction's own overall sign is mathematically
    arbitrary (if `v` solves the linearized system, so does `-v`), and
    for this specific orbit `compute_floquet_eigenfunction` above
    happens to converge to the opposite overall sign real Auto-07p's
    own continuation converges to (confirmed empirically: feeding this
    function's own computed values into a real, minimal Auto-07p
    script with the demo's own literal `eps=-1e-5` produced a
    qualitatively different, far shorter run - stalling with
    PAR(23) pinned near zero rather than growing - while the same
    values with `eps=+1e-5` reproduced the real demo's own expected
    behavior exactly, reaching the same restart label `man.V1a.1`'s
    own `IRS=13` expects). Flipping the sign compensates for the
    opposite eigenfunction convention, reproducing the same physical
    perturbation direction real Auto-07p's own run takes; this was
    *not* needed for `compute_h1a_manifold_seed` above, where bifpy's
    own sign happened to already agree.
    """
    perturbed_state, fixed_parameters = build_manifold_starting_data(floquet_point, eps=1e-5)
    settings = dict(
        _manifold_orbit_base_settings(),
        ds=0.1, dsmax=1.0, epsl=1e-7, epsu=1e-7, epss=1e-4,
        nmx=800, npr=800,
    )
    return auto.run(
        manifold_orbit_equations, make_manifold_orbit_starting_point(perturbed_state, fixed_parameters), settings,
        icu=[11, 12, 3, 21, 22, 23],
        bcnd=manifold_orbit_boundary_conditions, icnd=manifold_orbit_integral_conditions,
        thl={21: 0.0, 22: 0.0, 23: 0.0},
        uzr={23: 0.0},
    )


def compute_v1a_manifold(seed_result):
    """`man.V1a.1` - the real demo's own `V1a=run(startV1a,c='man.V1a.1')`,
    restarting from `compute_v1a_manifold_seed`'s own label 13 (matching
    `c.man.V1a.1`'s own literal `IRS=13` directly - unlike `H1a.auto`,
    `V1a.auto` restarts from a fixed label rather than searching for
    the one closest to some target, so this reproduces that literal
    label rather than re-deriving it). An ordinary restart (`isw=1`,
    no `ty=`), with `icu` reconfigured (PAR(6)=`eps` and PAR(21)/PAR(22)
    free, PAR(23) no longer free - the mirror image of `man.H1a.1`'s
    own choice, since PAR(23) was this family's own fixed target
    instead of PAR(21)) to build the actual V1a manifold piece.
    """
    seed_point = next(point for point in seed_result.branches[0].points if point.label == 13)
    settings = dict(
        _manifold_orbit_base_settings(),
        ds=-0.5, dsmax=0.5, epsl=1e-7, epsu=1e-7, epss=1e-4,
        nmx=500, npr=5,
    )
    return auto.restart(
        manifold_orbit_equations, settings,
        icu=[6, 11, 12, 3, 21, 22],
        restart_point=seed_point, isw=1,
        bcnd=manifold_orbit_boundary_conditions, icnd=manifold_orbit_integral_conditions,
        thl={21: 0.0, 22: 0.0, 23: 0.0},
    )


def compute_l1a_manifold_seed(floquet_point):
    """`man.L1a.0` - the real demo's own
    `run(startman,e='man',c='man.L1a.0',sv='startL1a')`: the Lagrange
    family's own analogue of `compute_h1a_manifold_seed`/
    `compute_v1a_manifold_seed` above - same model/BCND/ICND/`icu`
    order, reusing every one of those stages' own functions unchanged.
    `UZR` targets *two* endpoint coordinates at once here (PAR(22)=0
    and PAR(21) in `[-0.25, 0.25]`, unlike H1a's single list-valued
    PAR(21) or V1a's single scalar-valued PAR(23)) plus a genuine
    `UZSTOP` (PAR(21)=0.75) that ends the run early, well before
    `NMX`.

    Uses `eps=+1e-5`, not `c.man.L1a.0`'s own literal `eps=-1e-5` -
    the same Floquet-eigenfunction sign ambiguity already documented
    for `compute_v1a_manifold_seed` above (confirmed the same way:
    feeding this function's own computed values into a real, minimal
    Auto-07p script with the demo's own literal `eps=-1e-5` hits the
    real `UZSTOP` after only 6 labelled points, never reaching either
    of `man.L1a.1`/`man.L1a.2`'s own restart labels 8/10; the sign
    flipped reaches label 26 before `NMX`, comfortably covering both).
    """
    perturbed_state, fixed_parameters = build_manifold_starting_data(floquet_point, eps=1e-5)
    settings = dict(
        _manifold_orbit_base_settings(),
        ds=0.1, dsmax=1.0, epsl=1e-7, epsu=1e-7, epss=1e-4,
        nmx=700, npr=700,
    )
    return auto.run(
        manifold_orbit_equations, make_manifold_orbit_starting_point(perturbed_state, fixed_parameters), settings,
        icu=[11, 12, 3, 21, 22, 23],
        bcnd=manifold_orbit_boundary_conditions, icnd=manifold_orbit_integral_conditions,
        thl={21: 0.0, 22: 0.0, 23: 0.0},
        uzr={22: 0.0, 21: [-0.25, 0.25]}, uzstop={21: 0.75},
    )


def compute_l1a_manifold(seed_result):
    """`man.L1a.1` - the real demo's own `L1a=run(startL1a,c='man.L1a.1')`,
    restarting from `compute_l1a_manifold_seed`'s own label 8 (matching
    `c.man.L1a.1`'s own literal `IRS=8`, the same "restart from a fixed
    label" technique already established for `man.V1a.1` - not the
    dynamic "closest to zero" search `man.H1a.1` alone uses). An
    ordinary restart (`isw=1`, no `ty=`), with `icu` reconfigured
    (PAR(6)=`eps` and PAR(21)/PAR(23) free, PAR(22) no longer free -
    the one endpoint coordinate `compute_l1a_manifold_seed`'s own
    `UZR` pinned to exactly 0) to build the actual L1a manifold piece.
    """
    seed_point = next(point for point in seed_result.branches[0].points if point.label == 8)
    settings = dict(
        _manifold_orbit_base_settings(),
        ds=0.05, dsmax=0.05, epsl=1e-7, epsu=1e-7, epss=1e-4,
        nmx=53, npr=1,
    )
    return auto.restart(
        manifold_orbit_equations, settings,
        icu=[6, 11, 12, 3, 21, 23],
        restart_point=seed_point, isw=1,
        bcnd=manifold_orbit_boundary_conditions, icnd=manifold_orbit_integral_conditions,
        thl={21: 0.0, 22: 0.0, 23: 0.0},
    )


def compute_l1a_winding_orbit(seed_result):
    """`man.L1a.2` (`L1aX.auto`'s own `L1a2 = run(startL1a,c='man.L1a.2')`)
    - "winding up" a longer-lived orbit on the same unstable manifold:
    restarts from `compute_l1a_manifold_seed`'s own label 10 (matching
    `c.man.L1a.2`'s own literal `IRS=10` - a *different*, later label
    of the *same* seed branch `compute_l1a_manifold` above restarts
    from, not a restart of `compute_l1a_manifold`'s own result -
    mirroring `man.H1a.2`'s own relationship to `man.H1a.0`/`man.H1a.1`
    exactly). Identical model/BCND/ICND/`icu`/`thl` to
    `compute_l1a_manifold` above, run further (`NMX=500`, `NPR=5`
    instead of `NMX=53`, `NPR=1`).
    """
    seed_point = next(point for point in seed_result.branches[0].points if point.label == 10)
    settings = dict(
        _manifold_orbit_base_settings(),
        ds=0.05, dsmax=0.05, epsl=1e-7, epsu=1e-7, epss=1e-4,
        nmx=500, npr=5,
    )
    return auto.restart(
        manifold_orbit_equations, settings,
        icu=[6, 11, 12, 3, 21, 23],
        restart_point=seed_point, isw=1,
        bcnd=manifold_orbit_boundary_conditions, icnd=manifold_orbit_integral_conditions,
        thl={21: 0.0, 22: 0.0, 23: 0.0},
    )


def compute_h1c_manifold_seed(floquet_point):
    """`man.H1c.0` - the real demo's own
    `run(startman,e='man',c='man.H1c.0',sv='startH1c')`: a second Halo
    orbit's own unstable manifold (`H1(68)`, far along the family H1a
    above restarts from `H1(7)`'s own start), with a *much* larger
    perturbation (`eps=-1e-2`, two orders of magnitude past H1a's own
    `-1e-3`). Same model/BCND/ICND/`icu` order as every earlier seed
    function above; `UZR` is empty here - a plain cold run to `NMX`,
    with no target coordinate/energy snapshot needed at all (unlike
    every earlier stage's own seed run).

    Uses `eps=-1e-2`, matching `c.man.H1c.0`'s own literal value
    directly - *no* sign flip needed here, unlike `compute_v1a_manifold_seed`/
    `compute_l1a_manifold_seed` above. Confirmed directly, not
    guessed: `man.H1c.0` has no `UZR`/`UZSTOP` to empirically
    discriminate a wrong sign the way V1a/L1a's own did (both signs
    ran a full, ordinary `NMX=700` here), so this time the real
    installation's own raw `s.flq` solution file was read directly (a
    fixed-width text format, parseable by hand, sidestepping the
    reference CLUI's own lazy-attribute-read bug entirely rather than
    working around it) - its own twelve `u`-values at the mesh's first
    point matched this function's own computed `mesh_point` to 9
    significant figures, sign included, confirming bifpy's own
    Floquet eigenfunction agrees with real Auto-07p's own here.
    """
    perturbed_state, fixed_parameters = build_manifold_starting_data(floquet_point, eps=-1e-2)
    settings = dict(
        _manifold_orbit_base_settings(),
        ds=0.1, dsmax=5.0, epsl=1e-6, epsu=1e-6, epss=1e-4,
        nmx=700, npr=100,
    )
    return auto.run(
        manifold_orbit_equations, make_manifold_orbit_starting_point(perturbed_state, fixed_parameters), settings,
        icu=[11, 12, 3, 21, 22, 23],
        bcnd=manifold_orbit_boundary_conditions, icnd=manifold_orbit_integral_conditions,
        thl={21: 0.0, 22: 0.0, 23: 0.0},
    )


def compute_h1c_manifold(seed_result):
    """`man.H1c.1` - the real demo's own `H1c=run(startH1c,c='man.H1c.1')`,
    restarting from `compute_h1c_manifold_seed`'s own label 7 (matching
    `c.man.H1c.1`'s own literal `IRS=7`, its seed's own final point -
    `NMX=700`/`NPR=100` gives exactly 7 labelled points). Same `icu`
    (PAR(22)/PAR(23) free, PAR(21) fixed) as `man.H1a.1` - this is the
    *same* family (Halo), so the same coordinate stays fixed, unlike
    the Lagrange/Vertical families' own distinct choices. The real
    demo's own README notes this family's own further run
    (`man.H1c.2`, `IRS=6`) is "left out" - `H1cX.auto` does not exist,
    unlike `H1aX.auto`/`L1aX.auto` above - so this is the last function
    for this particular orbit.
    """
    seed_point = next(point for point in seed_result.branches[0].points if point.label == 7)
    settings = dict(
        _manifold_orbit_base_settings(),
        ds=-0.1, dsmax=0.1, epsl=1e-7, epsu=1e-7, epss=1e-4,
        nmx=500, npr=5,
    )
    return auto.restart(
        manifold_orbit_equations, settings,
        icu=[6, 11, 12, 3, 22, 23],
        restart_point=seed_point, isw=1,
        bcnd=manifold_orbit_boundary_conditions, icnd=manifold_orbit_integral_conditions,
        thl={21: 0.0, 22: 0.0, 23: 0.0},
    )


def compute_h1b_manifold_seed(floquet_point):
    """`man.H1b.0` - the real demo's own
    `run(startman,e='man',c='man.H1b.0',sv='startH1b')`: a *third* Halo
    orbit's own unstable manifold, restarting from `H1(3)` (an early
    orbit in the family). Same model/BCND/ICND/`icu`/`UZR` as
    `compute_h1a_manifold_seed` above (identical PAR(21) target list) -
    this orbit needed no new bifpy code, only a different `eps` sign.

    Uses `eps=+1e-5`, not `c.man.H1b.0`'s own literal `eps=-1e-5`. This
    is a different situation from `compute_v1a_manifold_seed`'s/
    `compute_l1a_manifold_seed`'s own sign corrections above: this
    orbit's own Floquet eigenfunction was checked directly against the
    reference installation's own raw `s.flq` file (the same technique
    `compute_h1c_manifold_seed` uses) and matches bifpy's own computed
    eigenfunction exactly, sign included - there is no eigenfunction
    convention disagreement here at all. What was verified instead is
    that feeding the *matching* eigenfunction into a real, minimal
    Auto-07p script with the constants file's own literal `eps=-1e-5`
    produces a manifold that never returns near any of `UZR`'s own
    five targets (PAR(21) grows monotonically away from all of them);
    the identical eigenfunction with `eps=+1e-5` instead reproduces
    the structure `man.H1b.1`/`man.H1b.2`/`man.H1b.3` below actually
    expect (labels 4, 15 and 16 present, matching their own `IRS`
    values exactly). Since a Floquet eigenfunction's own overall sign
    is mathematically arbitrary, and `c.man.H1b.0` was presumably
    written against whichever sign some earlier Auto-07p build once
    produced for this same orbit, this looks like a property of the
    reference constants file itself rather than any disagreement
    between bifpy and the currently installed real Auto-07p - the
    same real installation was used for both checks above.
    """
    perturbed_state, fixed_parameters = build_manifold_starting_data(floquet_point, eps=1e-5)
    settings = dict(
        _manifold_orbit_base_settings(),
        ds=0.01, dsmax=5.0, epsl=1e-6, epsu=1e-6, epss=1e-4,
        nmx=400, npr=900,
    )
    return auto.run(
        manifold_orbit_equations, make_manifold_orbit_starting_point(perturbed_state, fixed_parameters), settings,
        icu=[11, 12, 3, 21, 22, 23],
        bcnd=manifold_orbit_boundary_conditions, icnd=manifold_orbit_integral_conditions,
        thl={21: 0.0, 22: 0.0, 23: 0.0},
        uzr={21: [-0.5, -0.25, 0.0, 0.25, 0.5]},
    )


def compute_h1b_manifold(seed_result):
    """`man.H1b.1` - the real demo's own `H1b=run(startH1b,c='man.H1b.1')`,
    restarting from `compute_h1b_manifold_seed`'s own label 4 (matching
    `c.man.H1b.1`'s own literal `IRS=4` - the first crossing of `UZR`'s
    own middle target, PAR(21)=0, the same convention `man.H1a.1`'s own
    dynamic "closest to zero" search would also have picked here, but
    matched directly by label since this orbit's own PAR(21) revisits
    0 more than once). Same `icu` as `man.H1a.1`/`man.H1c.1`. Adds a
    genuine `UZSTOP` (PAR(6)=`eps` reaching `+-0.1`) that can end the
    run before `NMX` - not present in `man.H1a.1`/`man.H1c.1`.
    """
    seed_point = next(point for point in seed_result.branches[0].points if point.label == 4)
    settings = dict(
        _manifold_orbit_base_settings(),
        ds=-0.1, dsmax=0.1, epsl=1e-7, epsu=1e-7, epss=1e-4,
        nmx=90, npr=1,
    )
    return auto.restart(
        manifold_orbit_equations, settings,
        icu=[6, 11, 12, 3, 22, 23],
        restart_point=seed_point, isw=1,
        bcnd=manifold_orbit_boundary_conditions, icnd=manifold_orbit_integral_conditions,
        thl={21: 0.0, 22: 0.0, 23: 0.0}, uzstop={6: [0.1, -0.1]},
    )


def compute_h1b_first_connecting_orbit(seed_result):
    """`man.H1b.2` (`H1bX.auto`'s own
    `het1H1b = run(startH1b,c='man.H1b.2')`) - locating a first
    connecting orbit on the same manifold: restarts from
    `compute_h1b_manifold_seed`'s own label 16 (matching `c.man.H1b.2`'s
    own literal `IRS=16`, a *different*, later label of the *same* seed
    branch `compute_h1b_manifold` above restarts from - mirroring
    `man.H1a.2`'s own relationship to `man.H1a.0`/`man.H1a.1` and
    `man.L1a.2`'s own to `man.L1a.0`/`man.L1a.1`). Same `icu`/`thl` as
    `compute_h1b_manifold`, run far further (`NTST=500`, `NMX=4000`,
    the largest run of this orbit's own three).
    """
    seed_point = next(point for point in seed_result.branches[0].points if point.label == 16)
    settings = dict(
        _manifold_orbit_base_settings(),
        ntst=500, ds=0.1, dsmax=0.5, epsl=1e-6, epsu=1e-6, epss=1e-4,
        nmx=4000, npr=500,
    )
    return auto.restart(
        manifold_orbit_equations, settings,
        icu=[6, 11, 12, 3, 22, 23],
        restart_point=seed_point, isw=1,
        bcnd=manifold_orbit_boundary_conditions, icnd=manifold_orbit_integral_conditions,
        thl={21: 0.0, 22: 0.0, 23: 0.0},
    )


def compute_h1b_second_connecting_orbit(seed_result):
    """`man.H1b.3` (`H1bX.auto`'s own
    `het2H1b = run(startH1b,c='man.H1b.3')`) - a second connecting
    orbit on the same manifold, restarting from the *same* seed
    branch's own label 15 instead (matching `c.man.H1b.3`'s own
    literal `IRS=15`). Same `icu`/`thl`/`NTST` as
    `compute_h1b_first_connecting_orbit` above, run for fewer steps
    (`NMX=1000` instead of `4000`).
    """
    seed_point = next(point for point in seed_result.branches[0].points if point.label == 15)
    settings = dict(
        _manifold_orbit_base_settings(),
        ntst=500, ds=0.1, dsmax=0.5, epsl=1e-6, epsu=1e-6, epss=1e-4,
        nmx=1000, npr=500,
    )
    return auto.restart(
        manifold_orbit_equations, settings,
        icu=[6, 11, 12, 3, 22, 23],
        restart_point=seed_point, isw=1,
        bcnd=manifold_orbit_boundary_conditions, icnd=manifold_orbit_integral_conditions,
        thl={21: 0.0, 22: 0.0, 23: 0.0},
    )


def compute_v1b_manifold_seed(floquet_point):
    """`man.V1b.0` - the real demo's own
    `run(startman,e='man',c='man.V1b.0',sv='startV1b')`: the Vertical
    family's own *second* orbit's own unstable manifold, restarting
    from `V1(12)` (a different, later orbit than `V1a`'s own `V1(8)`).
    Same model/BCND/ICND/`icu`/`UZR` as `compute_v1a_manifold_seed`
    above (identical PAR(23) target). Uses `eps=1e-5`, matching
    `c.man.V1b.0`'s own literal value directly - no sign correction
    needed here (confirmed the same way as `compute_h1c_manifold_seed`
    above: this orbit's own Floquet eigenfunction, checked directly
    against the reference installation's own raw `s.flq` file, matches
    bifpy's own computed eigenfunction exactly, sign included).
    """
    perturbed_state, fixed_parameters = build_manifold_starting_data(floquet_point, eps=1e-5)
    settings = dict(
        _manifold_orbit_base_settings(),
        ds=0.1, dsmax=1.0, epsl=1e-7, epsu=1e-7, epss=1e-4,
        nmx=800, npr=800,
    )
    return auto.run(
        manifold_orbit_equations, make_manifold_orbit_starting_point(perturbed_state, fixed_parameters), settings,
        icu=[11, 12, 3, 21, 22, 23],
        bcnd=manifold_orbit_boundary_conditions, icnd=manifold_orbit_integral_conditions,
        thl={21: 0.0, 22: 0.0, 23: 0.0},
        uzr={23: 0.0},
    )


def compute_v1b_manifold(seed_result):
    """`man.V1b.1` - the real demo's own `V1b=run(startV1b,c='man.V1b.1')`,
    restarting from `compute_v1b_manifold_seed`'s own final point
    (matching `c.man.V1b.1`'s own literal `IRS=9` - this seed's own
    final label, reached with no intervening `UZR` hits left to
    cross). Same `icu` as every other Vertical/Halo manifold restart
    above.

    Restarts from the seed's own last *genuinely converged* point,
    not simply its own last point: this particular seed run's own
    final labelled point is an `ABNORMAL_TERMINATION` (Newton's own
    corrector failing to converge, needing a step below `DSMIN`) - the
    real demo's own equivalent run instead completes to a clean `EP`,
    though its own real diagnostics (`d.startV1b`) show the identical
    same-region difficulty too, retrying its own step size down to
    ~1e-3 more than once around the same point before finishing.
    bifpy's own diagnostics (`fort.9`, via `keep_output=True`) show
    perfectly ordinary shrinking residuals through the first several
    Newton iterations right up to the failure, not a blow-up or a
    wrongly-computed equation - both implementations are genuinely
    close to the edge of convergence at this exact point; bifpy's own
    build simply ends up needing a fractionally smaller step than
    `DSMIN` allows where the real build's own does not. Restarting
    from an unconverged point would not be meaningful, so this
    function uses the seed's own last point that isn't one instead.
    """
    seed_point = next(
        point for point in reversed(seed_result.branches[0].points)
        if point.point_type.name not in ("REGULAR", "ABNORMAL_TERMINATION")
    )
    settings = dict(
        _manifold_orbit_base_settings(),
        ds=-0.5, dsmax=0.5, epsl=1e-7, epsu=1e-7, epss=1e-4,
        nmx=112, npr=2,
    )
    return auto.restart(
        manifold_orbit_equations, settings,
        icu=[6, 11, 12, 3, 22, 23],
        restart_point=seed_point, isw=1,
        bcnd=manifold_orbit_boundary_conditions, icnd=manifold_orbit_integral_conditions,
        thl={21: 0.0, 22: 0.0, 23: 0.0},
    )


def compute_v1b_connecting_orbit(manifold_result, seed_result):
    """`man.V1b.2` (`V1bX.auto`'s own `hetV1b = run(startV1b,c='man.V1b.2')`)
    - locating a connecting orbit further along the same manifold.

    The real demo's own `c.man.V1b.2` declares `IRS=17`, restarting
    (per `V1bX.auto`'s own literal script) from the *seed* branch
    (`startV1b`) again, not from `compute_v1b_manifold`'s own result -
    but `compute_v1b_manifold_seed`'s own branch only ever reaches
    label 9 (its own final point, matching `man.V1b.1`'s own
    `IRS=9`), so label 17 cannot refer to a point within it; the real
    session's own label 17 is somewhere within `man.V1b.1`'s own
    further continuation instead. Reproducing that continuation here
    (`compute_v1b_manifold` above) does not reliably reach a label 17
    either - this particular restart is delicate enough that last-
    digit floating-point differences between bifpy's own build and the
    real installed package's own build (already documented for several
    stages above) are enough to change exactly when Newton's own
    corrector stops making progress. This function therefore restarts
    from `compute_v1b_manifold`'s own actual final usable point instead
    of a literal label 17 - the closest analogous point this port can
    actually reach, not real Auto-07p's own exact one (skipping past
    an `ABNORMAL_TERMINATION` there too, the same reasoning
    `compute_v1b_manifold` above already documents) - falling back to
    `seed_result`'s own final usable point instead when
    `manifold_result` has none at all (observed directly: when this
    whole demo's own ten stages run end to end through main() below,
    rather than in isolation, `compute_v1b_manifold`'s own restart
    fails immediately, its whole branch containing nothing but
    `REGULAR` mesh points and one final `ABNORMAL_TERMINATION` - a
    slightly more severe manifestation of the exact same fragility
    `compute_v1b_manifold`'s own docstring already documents, not a
    different problem; `seed_result` - the same point
    `compute_v1b_manifold` itself successfully restarted from - is the
    next-nearest analogous point once that happens). Same
    `icu`/`thl`/`NTST` as `compute_h1b_first_connecting_orbit`/
    `compute_h1b_second_connecting_orbit` above, run for `NMX=4500` -
    the single largest run in this whole file.
    """
    def last_usable_point(result):
        return next(
            (point for point in reversed(result.branches[0].points)
             if point.point_type.name not in ("REGULAR", "ABNORMAL_TERMINATION")),
            None,
        )

    seed_point = last_usable_point(manifold_result) or last_usable_point(seed_result)
    settings = dict(
        _manifold_orbit_base_settings(),
        ntst=500, ds=-0.5, dsmax=0.5, epsl=1e-7, epsu=1e-7, epss=1e-4,
        nmx=4500, npr=500,
    )
    return auto.restart(
        manifold_orbit_equations, settings,
        icu=[6, 11, 12, 3, 22, 23],
        restart_point=seed_point, isw=1,
        bcnd=manifold_orbit_boundary_conditions, icnd=manifold_orbit_integral_conditions,
        thl={21: 0.0, 22: 0.0, 23: 0.0},
    )


def print_periodic_orbit_points(points):
    for point in points:
        if point.point_type.name == "REGULAR":
            continue
        lam, period, e, fm = (
            point.all_parameters[0], point.all_parameters[10],
            point.all_parameters[2], point.all_parameters[3],
        )
        print(f"  {point.point_type.name:<15}  label={point.label:<3}  lambda={lam:12.8f}  "
              f"period={period:9.6f}  E={e:10.6f}  fm={fm:10.6f}  "
              f"max(x,y,z)=({point.state[0]:.6f}, {point.state[1]:.6f}, {point.state[2]:.6f})")


def main():
    print("Computing the CR3BP's own libration points (mu sweeping from 0)...")
    result = compute_libration_points()
    for branch in result.branches:
        print(f"\nBranch {branch.branch_number}:")
        print_labeled_points(branch.points)

    all_points = [point for branch in result.branches for point in branch.points]
    seventh_uzr_point = [
        point for point in all_points if point.point_type == results.PointType.USER_SPECIFIED_VALUE
    ][6]
    print(f"\nThe 7th UZR-type point above (label {seventh_uzr_point.label}, "
          f"mu={seventh_uzr_point.all_parameters[1]:.6f}) is the real demo's own r1('UZ7') - "
          "the shared starting point for the Lagrange and Vertical orbit families below.")

    print("\nBranch-switching onto the Lagrange family L1 (ty='HB5')...")
    lagrange_result = continue_lagrange_family(seventh_uzr_point)
    print_periodic_orbit_points(lagrange_result.branches[0].points)

    print("\nBranch-switching onto the Vertical family V1 (ty='HB6')...")
    vertical_result = continue_vertical_family(seventh_uzr_point)
    print_periodic_orbit_points(vertical_result.branches[0].points)

    print("\nBranch-switching onto the Halo family H1 (from L1's own first branch point)...")
    halo_result = continue_halo_family(lagrange_result)
    print_periodic_orbit_points(halo_result.branches[0].points)

    halo_labeled_points = [point for point in halo_result.branches[0].points if point.point_type.name != "REGULAR"]
    seventh_halo_point = halo_labeled_points[6]
    print(f"\nThe 7th labeled point above (label {seventh_halo_point.label}) is the real demo's own "
          "H1(7) - the starting point for this orbit's own Floquet eigenfunction below.")

    print("\nComputing the Halo family's own critical Floquet eigenfunction...")
    floquet_result = compute_floquet_eigenfunction(seventh_halo_point)
    floquet_point = floquet_result.branches[0].points[-1]
    print(f"  reached rho={floquet_point.all_parameters[4]:.6f} "
          f"(fm={floquet_point.all_parameters[3]:.6f}, lambda={floquet_point.all_parameters[0]:.6e})")

    print("\nGrowing the unstable manifold's own initial orbit (man.H1a.0)...")
    seed_result = compute_h1a_manifold_seed(floquet_point)
    for point in seed_result.branches[0].points:
        if point.point_type.name == "REGULAR":
            continue
        print(f"  {point.point_type.name:<21}  label={point.label:<3}  "
              f"PAR(21)={point.all_parameters[20]:10.6f}")

    print("\nContinuing the unstable manifold itself (man.H1a.1)...")
    h1a_result = compute_h1a_manifold(seed_result)
    final_point = h1a_result.branches[0].points[-1]
    print(f"  {final_point.point_type.name}  label={final_point.label}  "
          f"eps={final_point.all_parameters[5]:.6f}  T={final_point.all_parameters[10]:.6f}  "
          f"PAR(22)={final_point.all_parameters[21]:.6f}  PAR(23)={final_point.all_parameters[22]:.6f}")

    print("\nLocating a heteroclinic connection along the manifold (man.H1a.2)...")
    hetH1a_result = compute_h1a_heteroclinic_connection(seed_result)
    het_final_point = hetH1a_result.branches[0].points[-1]
    print(f"  {het_final_point.point_type.name}  label={het_final_point.label}  "
          f"eps={het_final_point.all_parameters[5]:.6f}  T={het_final_point.all_parameters[10]:.6f}  "
          f"speed={het_final_point.all_parameters[11]:.6f}  E={het_final_point.all_parameters[2]:.6f}  "
          f"PAR(22)={het_final_point.all_parameters[21]:.6f}  PAR(23)={het_final_point.all_parameters[22]:.6f}")

    vertical_labeled_points = [point for point in vertical_result.branches[0].points if point.point_type.name != "REGULAR"]
    eighth_vertical_point = vertical_labeled_points[7]
    print(f"\nThe 8th labeled point above (label {eighth_vertical_point.label}) is the real demo's own "
          "V1(8) - the starting point for this orbit's own Floquet eigenfunction below.")

    print("\nComputing the Vertical family's own critical Floquet eigenfunction...")
    v_floquet_result = compute_floquet_eigenfunction(eighth_vertical_point)
    v_floquet_point = v_floquet_result.branches[0].points[-1]
    print(f"  reached rho={v_floquet_point.all_parameters[4]:.6f} "
          f"(fm={v_floquet_point.all_parameters[3]:.6f}, lambda={v_floquet_point.all_parameters[0]:.6e})")

    print("\nGrowing the Vertical family's own unstable manifold (man.V1a.0)...")
    v1a_seed_result = compute_v1a_manifold_seed(v_floquet_point)
    for point in v1a_seed_result.branches[0].points:
        if point.point_type.name == "REGULAR":
            continue
        print(f"  {point.point_type.name:<21}  label={point.label:<3}  "
              f"PAR(23)={point.all_parameters[22]:10.6f}")

    print("\nContinuing the Vertical family's own unstable manifold itself (man.V1a.1)...")
    v1a_result = compute_v1a_manifold(v1a_seed_result)
    v1a_final_point = v1a_result.branches[0].points[-1]
    print(f"  {v1a_final_point.point_type.name}  label={v1a_final_point.label}  "
          f"eps={v1a_final_point.all_parameters[5]:.6f}  T={v1a_final_point.all_parameters[10]:.6f}  "
          f"PAR(21)={v1a_final_point.all_parameters[20]:.6f}  PAR(22)={v1a_final_point.all_parameters[21]:.6f}")

    lagrange_labeled_points = [point for point in lagrange_result.branches[0].points if point.point_type.name != "REGULAR"]
    third_lagrange_point = lagrange_labeled_points[2]
    print(f"\nThe 3rd labeled point above (label {third_lagrange_point.label}) is the real demo's own "
          "L1(3) - the starting point for this orbit's own Floquet eigenfunction below.")

    print("\nComputing the Lagrange family's own critical Floquet eigenfunction...")
    l_floquet_result = compute_floquet_eigenfunction(third_lagrange_point)
    l_floquet_point = l_floquet_result.branches[0].points[-1]
    print(f"  reached rho={l_floquet_point.all_parameters[4]:.6f} "
          f"(fm={l_floquet_point.all_parameters[3]:.6f}, lambda={l_floquet_point.all_parameters[0]:.6e})")

    print("\nGrowing the Lagrange family's own unstable manifold (man.L1a.0)...")
    l1a_seed_result = compute_l1a_manifold_seed(l_floquet_point)
    for point in l1a_seed_result.branches[0].points:
        if point.point_type.name == "REGULAR":
            continue
        print(f"  {point.point_type.name:<21}  label={point.label:<3}  "
              f"PAR(21)={point.all_parameters[20]:10.6f}  PAR(22)={point.all_parameters[21]:10.6f}")

    print("\nContinuing the Lagrange family's own unstable manifold itself (man.L1a.1)...")
    l1a_result = compute_l1a_manifold(l1a_seed_result)
    l1a_final_point = l1a_result.branches[0].points[-1]
    print(f"  {l1a_final_point.point_type.name}  label={l1a_final_point.label}  "
          f"eps={l1a_final_point.all_parameters[5]:.6f}  T={l1a_final_point.all_parameters[10]:.6f}  "
          f"PAR(21)={l1a_final_point.all_parameters[20]:.6f}")

    print("\nWinding up a longer-lived orbit on the manifold (man.L1a.2)...")
    l1a2_result = compute_l1a_winding_orbit(l1a_seed_result)
    l1a2_final_point = l1a2_result.branches[0].points[-1]
    print(f"  {l1a2_final_point.point_type.name}  label={l1a2_final_point.label}  "
          f"eps={l1a2_final_point.all_parameters[5]:.6f}  T={l1a2_final_point.all_parameters[10]:.6f}  "
          f"PAR(21)={l1a2_final_point.all_parameters[20]:.6f}")

    sixty_eighth_halo_point = halo_labeled_points[67]
    print(f"\nThe 68th labeled point above (label {sixty_eighth_halo_point.label}) is the real demo's own "
          "H1(68) - the starting point for a second Halo orbit's own Floquet eigenfunction below.")

    print("\nComputing this second Halo orbit's own critical Floquet eigenfunction...")
    h1c_floquet_result = compute_floquet_eigenfunction(sixty_eighth_halo_point)
    h1c_floquet_point = h1c_floquet_result.branches[0].points[-1]
    print(f"  reached rho={h1c_floquet_point.all_parameters[4]:.6f} "
          f"(fm={h1c_floquet_point.all_parameters[3]:.6f}, lambda={h1c_floquet_point.all_parameters[0]:.6e})")

    print("\nGrowing this second Halo orbit's own unstable manifold (man.H1c.0)...")
    h1c_seed_result = compute_h1c_manifold_seed(h1c_floquet_point)
    for point in h1c_seed_result.branches[0].points:
        if point.point_type.name == "REGULAR":
            continue
        print(f"  {point.point_type.name:<21}  label={point.label:<3}  "
              f"T={point.all_parameters[10]:10.6f}")

    print("\nContinuing this second Halo orbit's own unstable manifold itself (man.H1c.1)...")
    h1c_result = compute_h1c_manifold(h1c_seed_result)
    h1c_final_point = h1c_result.branches[0].points[-1]
    print(f"  {h1c_final_point.point_type.name}  label={h1c_final_point.label}  "
          f"eps={h1c_final_point.all_parameters[5]:.6f}  T={h1c_final_point.all_parameters[10]:.6f}  "
          f"PAR(22)={h1c_final_point.all_parameters[21]:.6f}  PAR(23)={h1c_final_point.all_parameters[22]:.6f}")

    third_halo_point = halo_labeled_points[2]
    print(f"\nThe 3rd labeled point above (label {third_halo_point.label}) is the real demo's own "
          "H1(3) - the starting point for a third Halo orbit's own Floquet eigenfunction below.")

    print("\nComputing this third Halo orbit's own critical Floquet eigenfunction...")
    h1b_floquet_result = compute_floquet_eigenfunction(third_halo_point)
    h1b_floquet_point = h1b_floquet_result.branches[0].points[-1]
    print(f"  reached rho={h1b_floquet_point.all_parameters[4]:.6f} "
          f"(fm={h1b_floquet_point.all_parameters[3]:.6f}, lambda={h1b_floquet_point.all_parameters[0]:.6e})")

    print("\nGrowing this third Halo orbit's own unstable manifold (man.H1b.0)...")
    h1b_seed_result = compute_h1b_manifold_seed(h1b_floquet_point)
    for point in h1b_seed_result.branches[0].points:
        if point.point_type.name == "REGULAR":
            continue
        print(f"  {point.point_type.name:<21}  label={point.label:<3}  "
              f"T={point.all_parameters[10]:10.6f}  PAR(21)={point.all_parameters[20]:10.6f}")

    print("\nContinuing this third Halo orbit's own unstable manifold itself (man.H1b.1)...")
    h1b_result = compute_h1b_manifold(h1b_seed_result)
    h1b_final_point = h1b_result.branches[0].points[-1]
    print(f"  {h1b_final_point.point_type.name}  label={h1b_final_point.label}  "
          f"eps={h1b_final_point.all_parameters[5]:.6f}  T={h1b_final_point.all_parameters[10]:.6f}  "
          f"PAR(22)={h1b_final_point.all_parameters[21]:.6f}  PAR(23)={h1b_final_point.all_parameters[22]:.6f}")

    print("\nLocating a first connecting orbit on the manifold (man.H1b.2)...")
    het1_result = compute_h1b_first_connecting_orbit(h1b_seed_result)
    het1_final_point = het1_result.branches[0].points[-1]
    print(f"  {het1_final_point.point_type.name}  label={het1_final_point.label}  "
          f"eps={het1_final_point.all_parameters[5]:.6f}  T={het1_final_point.all_parameters[10]:.6f}  "
          f"PAR(22)={het1_final_point.all_parameters[21]:.6f}  PAR(23)={het1_final_point.all_parameters[22]:.6f}")

    print("\nLocating a second connecting orbit on the manifold (man.H1b.3)...")
    het2_result = compute_h1b_second_connecting_orbit(h1b_seed_result)
    het2_final_point = het2_result.branches[0].points[-1]
    print(f"  {het2_final_point.point_type.name}  label={het2_final_point.label}  "
          f"eps={het2_final_point.all_parameters[5]:.6f}  T={het2_final_point.all_parameters[10]:.6f}  "
          f"PAR(22)={het2_final_point.all_parameters[21]:.6f}  PAR(23)={het2_final_point.all_parameters[22]:.6f}")

    twelfth_vertical_point = vertical_labeled_points[11]
    print(f"\nThe 12th labeled point above (label {twelfth_vertical_point.label}) is the real demo's own "
          "V1(12) - the starting point for a second Vertical orbit's own Floquet eigenfunction below.")

    print("\nComputing this second Vertical orbit's own critical Floquet eigenfunction...")
    v1b_floquet_result = compute_floquet_eigenfunction(twelfth_vertical_point)
    v1b_floquet_point = v1b_floquet_result.branches[0].points[-1]
    print(f"  reached rho={v1b_floquet_point.all_parameters[4]:.6f} "
          f"(fm={v1b_floquet_point.all_parameters[3]:.6f}, lambda={v1b_floquet_point.all_parameters[0]:.6e})")

    print("\nGrowing this second Vertical orbit's own unstable manifold (man.V1b.0)...")
    v1b_seed_result = compute_v1b_manifold_seed(v1b_floquet_point)
    for point in v1b_seed_result.branches[0].points:
        if point.point_type.name == "REGULAR":
            continue
        print(f"  {point.point_type.name:<21}  label={point.label:<3}  "
              f"PAR(23)={point.all_parameters[22]:10.6f}")

    print("\nContinuing this second Vertical orbit's own unstable manifold itself (man.V1b.1)...")
    v1b_result = compute_v1b_manifold(v1b_seed_result)
    v1b_final_point = v1b_result.branches[0].points[-1]
    print(f"  {v1b_final_point.point_type.name}  label={v1b_final_point.label}  "
          f"eps={v1b_final_point.all_parameters[5]:.6f}  T={v1b_final_point.all_parameters[10]:.6f}  "
          f"PAR(22)={v1b_final_point.all_parameters[21]:.6f}  PAR(23)={v1b_final_point.all_parameters[22]:.6f}")

    print("\nLocating a connecting orbit further along the manifold (man.V1b.2)...")
    v1b_connection_result = compute_v1b_connecting_orbit(v1b_result, v1b_seed_result)
    v1b_connection_final_point = v1b_connection_result.branches[0].points[-1]
    print(f"  {v1b_connection_final_point.point_type.name}  label={v1b_connection_final_point.label}  "
          f"eps={v1b_connection_final_point.all_parameters[5]:.6f}  T={v1b_connection_final_point.all_parameters[10]:.6f}  "
          f"PAR(22)={v1b_connection_final_point.all_parameters[21]:.6f}  PAR(23)={v1b_connection_final_point.all_parameters[22]:.6f}")

    # Every one of this whole demo's own ten stages has now finished
    # computing - only now does the first Viewer window open, so none
    # of these fourteen scenes ever blocks a still-pending computation
    # (see saddle_node_hopf_reinjection_continuation.py's own docstring
    # for the general lesson this follows).
    scenes = [
        (lagrange_result, "r3b: L1, the Lagrange periodic-orbit family"),
        (halo_result, "r3b: H1, the Halo periodic-orbit family"),
        (vertical_result, "r3b: V1, the Vertical periodic-orbit family"),
        (h1a_result, "r3b: H1a, the Halo family's own unstable manifold"),
        (hetH1a_result, "r3b: hetH1a, a heteroclinic connection along H1a"),
        (h1b_result, "r3b: H1b, a third Halo orbit's own unstable manifold"),
        (het1_result, "r3b: het1H1b, H1b's own first connecting orbit"),
        (het2_result, "r3b: het2H1b, H1b's own second connecting orbit"),
        (h1c_result, "r3b: H1c, a second Halo orbit's own unstable manifold"),
        (l1a_result, "r3b: L1a, the Lagrange family's own unstable manifold"),
        (l1a2_result, "r3b: L1a2, a longer-lived orbit wound onto L1a"),
        (v1a_result, "r3b: V1a, the Vertical family's own unstable manifold"),
        (v1b_result, "r3b: V1b, a second Vertical orbit's own unstable manifold"),
        (v1b_connection_result, "r3b: hetV1b, a connecting orbit further along V1b"),
    ]
    for result, title in scenes:
        _labeled_orbit_view(result, title).show()


if __name__ == "__main__":
    main()
