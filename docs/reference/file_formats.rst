Result Files and Restart Records
====================================

:doc:`worker_architecture` describes *how* Auto-07p gets driven; this
chapter describes what comes back - the plain text files Auto-07p
itself writes as it runs, how :mod:`bifpy.auto._parsing` turns them
into :mod:`bifpy.results` objects, and the non-obvious traps in doing
that correctly. This is the layer most likely to need new code when
adding coverage for a problem-type detail bifpy does not yet parse -
read this chapter before extending :mod:`bifpy.auto._parsing`.

Why file-based, not in-memory
-----------------------------------

Auto-07p writes its own results incrementally to disk as it computes
them, under names it chooses itself (``fort.7``, ``fort.8``,
``fort.9`` for a fresh run; ``b.<name>``/``s.<name>``/``d.<name>`` for
a named one) - :mod:`bifpy.auto._process` runs every continuation in
its own fresh temporary directory and reads these files back once
Auto-07p exits, rather than capturing anything from Auto-07p while it
runs. This is a direct consequence of :doc:`worker_architecture`'s own
"why a subprocess at all": Auto-07p can call a hard Fortran ``STOP`` on
many error paths, ending its own process with no chance for any
in-memory hand-off back to Python to run first - only whatever
Auto-07p already wrote to disk before that point survives. Redirecting
these writes into memory instead (rather than reading the files back
after the fact) was considered and rejected for the same reason: it
would need invasive changes throughout vendored ``io.f90``, for no
benefit disk I/O doesn't already provide here.

One practical consequence: :func:`~bifpy.auto.run`/
:func:`~bifpy.auto.restart` delete this temporary directory once its
contents are fully parsed into the returned
:class:`~bifpy.results.ContinuationResult` on success, but keep it (and
report its path in a raised :exc:`~bifpy.auto.AutoError`) on failure,
for inspection. Getting this right needs more than putting the
deletion call after the parsing code: an exception raised *during*
parsing (a bifpy-side bug, not an Auto-07p failure) must not silently
leak the directory either - both functions wrap the parse-and-attach
phase in ``try``/``finally`` specifically so a directory is always
either cleaned up or deliberately kept, never abandoned by accident.
Keep this exception-safety in mind when adding a new post-processing
step in this same phase (a new ``attach_*`` call, for instance): it
needs no special handling of its own to stay covered, but removing the
surrounding ``try``/``finally`` would silently reopen this exact class
of leak.

``fort.7``: the point-by-point continuation log
------------------------------------------------------

``fort.7`` is a plain text table, one line per computed point, holding
the continuation parameter(s), a representative solution measure, and
(for a labeled point) a type code - :func:`~bifpy.auto._parsing.parse_fort7`
turns it into a :class:`~bifpy.results.ContinuationResult` of
:class:`~bifpy.results.SolutionBranch` objects, split by Auto-07p's own
reported ``branch_number`` (a single run can switch onto a
newly-discovered branch partway through, so points are grouped by this
field, never assumed to all belong to one branch). Two structural
details worth knowing before touching this parser:

- Auto-07p prints only the *first* tracked continuation parameter
  right after a point's own label; any further ones are appended at
  the very end of the line, after every state column - not
  contiguously with the first. A parser assuming all tracked
  parameters sit together will silently read the wrong values for the
  second and later ones.
- What a labeled point's own reported ``state`` actually represents
  varies by problem type, and is not always "the state at some single
  physical point": it is each state component's own maximum over the
  whole mesh, independently per component, for a periodic orbit, a
  general boundary value problem, or a parabolic-PDE stationary state
  - not the joint state vector at any one mesh location. For the
  parabolic-PDE time-evolution/wave sub-modes it is instead one
  specific mesh point (the domain's first, last, or midpoint,
  differing *between* those sub-modes). Never rely on this single
  summary value where the full mesh profile is available instead (see
  below) - it exists for problem types with no meaningful single
  "the" state at all, and its precise meaning is a property of the
  *problem type*, confirmed against Auto-07p's own source for that
  type specifically, not something safe to assume generalizes from one
  problem type to a structurally similar-looking one.

``fort.8``: full solution profiles, in more than one format
--------------------------------------------------------------------

``fort.8`` holds the *complete* discretized solution at each labeled
point - every mesh point's state, not just a summary - needed for a
periodic orbit, a homoclinic orbit, a general boundary value problem,
or a parabolic-PDE profile. It also holds a labeled point's own
restart data (tangent/direction information) even for problem types
with no mesh at all. The one fact most worth internalizing before
touching this file's own parsing or writing code: **"fort.8" names two
structurally unrelated record formats, not one** - sharing a filename
is a coincidence of Auto-07p's own naming, not evidence of a shared
layout:

- The **algebraic/equilibrium format** (Auto-07p's own ``WRTSP8``,
  ``auto/src/ae.f90``) - one flat record per labeled point: the
  tangent vector and every parameter value, no mesh at all.
  :func:`~bifpy.auto._parsing.parse_fort8_algebraic_data` reads it;
  :func:`~bifpy.auto._parsing.write_restart_record` writes it. A
  header field that, in the other format below, counts mesh points is
  instead a plain "was direction data written" boolean here - the same
  field position, an entirely different meaning.
- The **mesh-family format** (Auto-07p's own ``WRTBV8``,
  ``auto/src/bvp.f90``) - shared, byte-for-byte, by periodic orbits,
  optimality orbits, homoclinic orbits, and general boundary value
  problems alike (confirmed directly against Auto-07p's own source for
  each, not assumed from structural similarity): a full mesh of state
  values plus a matching mesh of tangent values, then the parameter
  block. :func:`~bifpy.auto._parsing._read_fort8_bvp_family_record` is
  the shared low-level reader; :func:`~bifpy.auto._parsing.parse_fort8_periodic_orbits`/
  :func:`~bifpy.auto._parsing.parse_fort8_optimality_orbits`/
  :func:`~bifpy.auto._parsing.parse_fort8_boundary_value_solutions`
  wrap it for each result type bifpy attaches the data to
  (:class:`~bifpy.results.PeriodicOrbit`,
  :class:`~bifpy.results.OptimalityOrbit`,
  :class:`~bifpy.results.BoundaryValueSolution`,
  :class:`~bifpy.results.HomoclinicOrbit`); the matching
  ``attach_*`` functions merge them into a
  :class:`~bifpy.results.ContinuationResult`.
  :func:`~bifpy.auto._parsing._write_mesh_restart_record` is the
  shared writer, wrapped per result type the same way.

  Deliberately **not** reused for every mesh-shaped result: a
  :class:`~bifpy.results.HomoclinicOrbit` gets its own type (with
  ``truncation_length`` in place of a period) rather than being folded
  into :class:`~bifpy.results.PeriodicOrbit`, even though both are read
  by the identical Fortran writer - a homoclinic orbit does not repeat,
  and calling its own length in time a "period" would be a domain
  error, not a naming preference. The same reasoning applies to
  :class:`~bifpy.results.BoundaryValueSolution`, which has no
  period-equivalent field at all (a general boundary value problem has
  no Auto-07p reserved-parameter convention for its own "domain
  length" the way a periodic orbit or homoclinic orbit does). Give a
  genuinely new domain concept its own type rather than reusing a
  structurally-convenient but semantically-wrong existing one.

**Never discard or hardcode a field that looks unused today.** Every
header/body field ``fort.8`` carries has a named home somewhere in
:mod:`bifpy.auto._parsing`'s own private raw-record layer
(:class:`~bifpy.auto._parsing._Fort8MeshRecord`/
:class:`~bifpy.auto._parsing._Fort8AlgebraicRecord`/
:class:`~bifpy.auto._parsing._PointMetadata`) and a matching
:class:`~bifpy.results.SolutionPoint` field, even ones no current
bifpy feature reads back out - a field's own restart-file writer
always sources it from real, captured data, never a literal
placeholder. This is not completeness for its own sake: a field that
looks safely ignorable in isolation (``NPARI``, the count Auto-07p's
own ``READBV`` uses to split a restart file's parameters correctly)
silently corrupts memory the moment a restart chains off a point that
is itself already the product of an earlier restart: Auto-07p needs
the *real* count from the original record, and a writer that hardcodes
it to ``0`` "since nothing reads it" has no way to supply it. This
class of bug - the corrupting write and its eventual crash far apart
in both code and time - is exactly what ``valgrind --track-origins=yes``
is for (:doc:`testing_conventions`'s own "Debugging crashes and
surprising results"), and is much harder to find from inspection
alone. When adding support for a field this project's own parsing
does not yet capture, capture and thread it through completely, the
same way, rather than parsing only the subset an immediate feature
happens to need.

A **restart file is not something bifpy can write "close enough"** -
Auto-07p's own reader (``FINDLB``/``READSOL``, ``auto/src/io.f90``)
expects the exact field widths and line layout its own writer
produces, and diverging from them fails far from the actual mistake:
a header line even slightly wider than Auto-07p's own fixed
``CHARACTER(100)`` read buffer is silently truncated, discarding
trailing fields with no error until a confusing "End of file" much
later, deep inside Auto-07p's own parsing. Every restart writer in
:mod:`bifpy.auto._parsing` therefore matches Auto-07p's own writer's
*exact* field widths (:func:`~bifpy.auto._parsing.write_restart_record`'s
own docstring gives ``WRTSP8``'s precise ``FORMAT`` string), not merely
"wide enough." The mesh-family format has a second trap on top of
this: each mesh point's own row must be written on its own physical
line(s), never combined with an adjacent mesh point's values onto one
line even where a row's own value count would not otherwise fill it -
Auto-07p's own reader reads one mesh point per list-directed ``READ``
statement, which always starts a fresh line and silently discards any
leftover values from the previous one. When adding a new writer for a
result type this chapter doesn't already cover, build a small
standalone Fortran program calling the real reader directly against a
hand-built file to validate the exact format in isolation, the same
way this project's own restart-file support originally was - a much
faster way to isolate a header/body mismatch than debugging through a
full subprocess round trip.

A restart also needs to write *exactly* what Auto-07p's own front end
would - not a reduced form merely proven sufficient for one scenario.
For an algebraic/equilibrium restart, Auto-07p recomputes the tangent
fresh and ignores whatever the file says (confirmed by running a
restart three ways - real saved direction data, omitted, replaced with
garbage - and getting byte-identical results every time); for a
mesh-family restart, the opposite is true and confirmed just as
directly (a periodic-orbit restart with the direction block zeroed
converges to a different, wrong point) - so
:func:`~bifpy.auto._parsing.write_restart_record` may omit it, but
every mesh-family writer never does. Do not infer one restart format's
own optionality rules from the other's.

``fort.9``: eigenvalues and Floquet/map multipliers
-----------------------------------------------------------

``fort.9`` holds Auto-07p's own diagnostic log, written whenever
``settings["iid"] >= 1`` (bifpy's own default, matching the manual's
own recommended value, is ``iid=2``) - the two genuinely structured,
valuable things in it are eigenvalue and Floquet/map-multiplier
blocks, parsed by :func:`~bifpy.auto._parsing.parse_fort9_eigenvalues`/
:func:`~bifpy.auto._parsing.parse_fort9_floquet_multipliers` and
attached to *every* computed point (not just labeled ones - this data
is gated only on ``iid``, never on whether a point is labeled, matched
exactly by :func:`~bifpy.auto._parsing.attach_fort9_data`). Higher
``iid`` levels add unstructured Newton/linear-solver debug text the
manual itself says "should normally be suppressed" - not parsed, only
skipped over harmlessly.

The one real trap in this file: **a given (branch, point) key can
legitimately appear more than once**, and not always with data that
should overwrite the earlier occurrence.
:func:`~bifpy.auto._parsing._parse_fort9_blocks` (the shared block
reader both eigenvalue and multiplier parsing build on) keeps the
*last*-written value for a given index - correct for the common case,
where Auto-07p prints this diagnostic block once per Newton/step
attempt at a point, and only the final, accepted attempt should win.
But a map continuation that triggers Auto-07p's own automatic
branch-switching can *reopen* an already-finalized key much later in
the file, as a side effect of exploring a different, automatically
discovered branch entirely - naively keeping "the last match anywhere
in the file" then silently picks up this unrelated later data instead
of the correct, original value (caught originally because a
period-doubling point's own multiplier came back positive instead of
the closed-form-required exactly ``-1``). The fix, already
implemented, is to scope "last write wins" to one *contiguous* run of
blocks sharing a key: once a different key is seen, the current one is
treated as closed, and a later reappearance starts a fresh, separately
tracked entry rather than overwriting the closed value. Keep this
scoping if this parser is ever touched again - "just keep the last
match" is a regression, not a simplification.

Parsing Auto-07p's own text output robustly
--------------------------------------------------

Two format quirks recur across all three files, both handled by
shared helpers rather than patched at individual call sites:

- Auto-07p's own fixed-width ``ESw.d`` numeric format drops the ``"E"``
  before a 3-digit exponent when a value is extremely small
  (denormalized, near ``~1e-308``) and the field has no room for both -
  producing text like ``"2.22507-308"``, which :func:`float` cannot
  parse directly. Every float bifpy reads out of Auto-07p's own text
  output (a ``fort.7`` point line, a ``fort.8`` mesh/tangent/parameter
  block, a ``fort.9`` eigenvalue/multiplier line) goes through
  :func:`~bifpy.auto._parsing._parse_fortran_float` for exactly this
  reason - use it for any new parsing code touching Auto-07p's own
  numeric text, rather than a bare ``float()`` call that happens to
  work until it meets a small enough number.
- A labeled point's own raw type code is not drawn from a small,
  fixed, enumerable set: continuing the *locus* of a special point
  (a fold, a branch point, ...) produces codes offset by a multiple of
  ten from the ordinary ones (an ordinary endpoint is code 9; an
  endpoint on a locus is 29). Auto-07p's own ``LBTYPE``
  (``auto/src/support.f90``) handles this via ``MOD(itp, 10)`` for any
  code outside its own small table of genuine exceptions;
  :func:`~bifpy.auto._parsing._point_type_for_code` replicates that
  same reduction as a fallback, rather than trying to enumerate every
  possible offset a locus-of-a-locus could in principle produce.

Point classification itself (:class:`~bifpy.results.PointType`, its 22
members) was built by reading ``LBTYPE`` directly and cross-checking
against the manual's own "Output Files" chapter tables - not adapted
from Auto-07p's own Python front end (``python/auto/parseB.py`` and
siblings, in the upstream repository, unused here), which is
GPL-licensed against a BSD-3-Clause core and, independently, not
written to this project's own readability standard (see
:doc:`../preface`). Any new file-format parsing code in this project
follows the same rule: read the vendored Fortran source directly for
ground truth, never Auto-07p's own Python front end, even as a
reference to check understanding against.

Continue to :doc:`native_execution_architecture` for the
``transpile=True`` fast path (which reuses this same file-based
result-capture seam - see its own "Orchestration" section), or to
:doc:`testing_conventions` for how correctness here is verified.
