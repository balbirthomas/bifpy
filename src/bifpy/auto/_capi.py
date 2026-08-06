"""Low-level ctypes bindings between bifpy and the compiled Auto-07p
engine (libbifpy.so/.dylib/.dll - see _library_path()).

This module is deliberately a close mirror of the C/Fortran boundary:
its structures and callback signatures match auto/capi/bifpy_capi.f90
and auto/src/user_c.f90 field for field, and are not meant to be
used directly by end users of bifpy - see bifpy.auto for the public,
curated API built on top of this.

Because Auto-07p can terminate its whole process on certain
unrecoverable errors (see auto/patches/support.f90.patch), nothing
in this module should ever be used in the process bifpy's caller is
running in - only inside the dedicated subprocess started by
bifpy.auto._process.run.
"""

import ctypes
import pathlib
import re
import sys

# Matches PARAMETER (NPARX=36) in auto/include/auto.h: the number
# of parameter slots Auto-07p always allocates, regardless of how many
# a given model actually uses.
NPARX = 36

# Auto-07p's own numeric codes for the problem types bifpy currently
# supports (its AUTOPARAMETERS%IPS field), matching the IPS_* constants
# in auto/capi/bifpy_capi.f90 - use these rather than the bare
# numbers when building a BifpySettings.
IPS_TIME_INTEGRATION = -2
IPS_MAP = -1
IPS_ALGEBRAIC_SYSTEM = 0
IPS_EQUILIBRIUM = 1
IPS_PERIODIC_ORBIT = 2
IPS_GENERAL_BVP = 4
IPS_OPTIMIZATION = 5
IPS_HOMCONT = 9
IPS_PARABOLIC_WAVES = 11
IPS_PARABOLIC_WAVE_TRAIN = 12
IPS_PARABOLIC_TIME_EVOLUTION_PERIODIC = 14
IPS_PARABOLIC_TIME_EVOLUTION = 16
IPS_PARABOLIC_STATIONARY_STATE = 17

# IPS_GENERAL_BVP_WITH_FLOQUET_MULTIPLIERS (IPS=7): a boundary value
# problem (same bcnd/icnd/nbc/nint conventions as IPS_GENERAL_BVP) for
# which Auto-07p also computes and reports Floquet multipliers (see
# bifpy.results.SolutionPoint.floquet_multipliers, populated the same
# way as for IPS_PERIODIC_ORBIT). Despite outward appearances (its own
# manual entry sits right next to IPS_GENERAL_BVP's, and
# auto/src/toolboxbv.f90's AUTOBVP driver comments even say "Two-
# Parameter Continuation for IPS=4 or IPS=7"), IPS=7 is NOT driven by
# AUTOBVP for ordinary continuation: auto/src/main.f90's own top-level
# dispatch reads "IF(IPS==2.OR.(IPS==7.AND.ABS(ISW)<=1)) THEN CALL
# AUTOPS(...) ELSE CALL AUTOBVP(...)". For the ordinary case
# (ABS(ISW)<=1), IPS=7 is driven by AUTOPS (auto/src/periodic.f90) -
# the *same* driver IPS_PERIODIC_ORBIT uses - which already has full,
# correct Floquet-multiplier handling for IPS=7 built in (its own
# "IF(IPS/=7)" branches throughout). AUTOBVP is only reached for a
# genuine locus-of-a-special-point restart (ABS(ISW)>1) - see
# auto/capi/bifpy_capi.f90's own dispatch, which mirrors main.f90's
# condition exactly. Do not add Floquet-multiplier-computing code to
# AUTOBVP's own driver for the ordinary case - it is never reached
# there, so any such addition would simply never run; route dispatch
# to AUTOPS instead, with zero changes to any vendored Auto-07p
# source. Per the manual's own "Description of AUTO-Constants" PAR
# reservation table, IPS=7 shares IPS=2's own advisory reservation of
# PAR(11) (see PERIOD_INDEX) for a period value, relevant if Auto-07p's
# own bifurcation-detection/branch-switching logic (shared code paths
# between IPS=2/7/12) needs somewhere to read or write one - a
# general-BVP recast of a genuinely periodic problem should therefore
# store its own period there rather than at an arbitrary parameter
# index, even though (unlike IPS_PERIODIC_ORBIT) nothing writes to it
# unconditionally, so no defensive npar floor is needed here the way
# IPS_MAP/IPS_TIME_INTEGRATION/IPS_HOMCONT/IPS_OPTIMIZATION/the
# parabolic sub-modes need (see auto/capi/bifpy_capi.f90's
# build_autoparameters).
IPS_GENERAL_BVP_WITH_FLOQUET_MULTIPLIERS = 7

# IPS_OPTIMIZATION_OF_PERIODIC_SOLUTIONS (IPS=15): "Optimization of
# periodic solutions" (Auto-07p manual, "Description of AUTO-
# Constants", IPS=15's own entry) - extremizes an integral objective
# functional (the same fopt callback bifpy.auto._worker already wires up
# for IPS_OPTIMIZATION, unchanged - see its own docstring) along a
# family of periodic orbits, by extending the periodic-orbit BVP
# system with an adjoint/costate system Auto-07p builds and
# differentiates automatically (auto/src/optimization.f90's own FNPO/
# ICPO/FFPO/FIPO, all built from func/fopt via finite differences -
# bifpy needs no new callback type for this).
#
# COLD START IS NOT POSSIBLE for this problem type: auto/src/optimization.f90's
# own STPNPO unconditionally calls READBV (a restart-file reader)
# regardless of AP%IRS, unlike every other stpnt-equivalent routine
# bifpy drives. Only bifpy.auto._process.restart supports it
# (see _RESTART_SUPPORTED_IPS_VALUES); run deliberately
# rejects it. The manual's own "ops" demo uses this same pattern -
# IPS=15 always restarts from an existing IPS_PERIODIC_ORBIT solution
# (source_ips=IPS_PERIODIC_ORBIT).
#
# icu has a DUAL meaning here (see AUTOOP, auto/src/optimization.f90) -
# positive entries are genuine
# free parameters (auto-appended internally with 3 reserved slots,
# [10, 13, 14], so do not include those yourself - unlike
# IPS_OPTIMIZATION/IPS=5's own OBJECTIVE_FUNCTION_INDEX, which the
# caller must include explicitly); negative entries instead ACTIVATE
# monitoring of a parameter's own optimality functional, decoded as
# -(20 + <1-based parameter index>) (e.g. -21 activates monitoring
# for parameter 1, -31 for the period at PERIOD_INDEX=11) - not a
# parameter index shifted or continued at all, a completely different
# meaning bifpy passes through unchanged along with everything else
# icu carries (see the CONVENTION comment below - this is exactly the
# kind of Auto-07p-native use a straight pass-through icu supports for
# free, with no bifpy-side special-casing needed).
#
# settings["npar"] must be at least 31 regardless of what the model
# itself needs - see auto/capi/bifpy_capi.f90's build_autoparameters,
# which enforces this floor defensively, the same protection every
# other reserved-slot problem type above needs (the manual's own PAR
# reservation table: PAR(10)=objective value, PAR(11)=period,
# PAR(12)=adjoint-variable norm, PAR(13)/PAR(14)=internal optimality
# variables, PAR(21-29)/PAR(31)=per-parameter/period optimality
# monitors - "only PAR(1-9) should be used for problem parameters").
#
# Restarting FROM a point this problem type itself produces (needed
# for the manual's own "ops" demo Runs 4-6: branch-switching at a
# located extremum onto the family with nonzero adjoint variables,
# then continuing a multi-parameter extremum locus) needs the extremum
# point's own full (primal, adjoint) shape and tangent data - see
# bifpy.results.OptimalityOrbit/OptimalityOrbitTangent, attached by
# bifpy.auto._parsing.attach_optimality_orbits, the same way every other
# AUTOBV-family problem type's own restart support works. What IS
# verified end to end: locating a single-parameter extremum of the
# objective functional along an existing periodic-orbit family (Run
# 3), and branch-switching onto the family with nonzero adjoint
# variables from that extremum (Run 4). Continuing the resulting
# locus further (Runs 5-6) is expected to work through
# the same restart machinery but was not itself verified.
IPS_OPTIMIZATION_OF_PERIODIC_SOLUTIONS = 15

# CONVENTION: icu (bifpy.auto._process.run/restart's
# own argument), and every *_INDEX constant below, is always a
# 1-based index into Auto-07p's own PAR array - the same array
# bifpy's own parameters/state/all_parameters mirror position-for-
# position as plain, 0-based Python lists. Subtract 1 from any of
# them to index one of those lists directly
# (parameters[PERIOD_INDEX - 1], not parameters[PERIOD_INDEX]).
#
# This is deliberate, not an inconsistency with the rest of bifpy's
# own 0-based Python API, for two reasons:
#
#   - There is only one array here, Auto-07p's own PAR - bifpy's
#     parameters list is a direct positional mirror of it, not an
#     independent, "client-relative" list of just the model's own
#     parameters. Its length and layout are decided by Auto-07p's own
#     Fortran (see build_autoparameters in auto/capi/bifpy_capi.f90,
#     and every *_INDEX constant below), which reserves specific
#     slots for its own internal bookkeeping (a periodic orbit's own
#     period, an optimization run's own objective value, ...)
#     wherever it needs them - not necessarily past the end of a
#     model's own parameters, sometimes ahead of or between them - so
#     there is no alternative "index relative to the model's own
#     parameters" that a 0-based icu could even consistently mean.
#   - Auto-07p's own manual and its own runtime diagnostics (visible,
#     for example, in a raised AutoError's own message, or in a kept
#     run's own stdout.txt - see bifpy.auto._process's keep_output) always
#     refer to PAR slots using this same 1-based numbering. Keeping
#     icu and these constants 1-based means a number bifpy reports
#     matches the same number Auto-07p's own output and manual use,
#     with nothing to mentally translate.
#
# Auto-07p's reserved parameter index for a map's iteration count (see
# auto/src/maps.f90's STPNDS, which writes PAR(11)=1 whenever it is
# still zero): how many times func's map is composed with itself
# before its result is treated as the state to hold fixed - 1 for
# plain fixed points (the default, and the only case bifpy has been
# tested against so far), 2 for period-2 points, and so on. A map
# model's settings dict must set settings["npar"] to at least
# MAP_ITERATION_COUNT_INDEX even if the model itself
# has fewer problem parameters of its own - see
# auto/capi/bifpy_capi.f90's build_autoparameters, which enforces this
# floor defensively regardless, since Auto-07p writes PAR(11)
# unconditionally for this problem type.
MAP_ITERATION_COUNT_INDEX = 11

# Auto-07p's reserved parameter index for a periodic orbit's period
# (see auto/src/periodic.f90's FNPS, which reads PAR(11)). A
# periodic-orbit model's stpnt callback must set
# parameters[PERIOD_INDEX - 1] to its guessed period, and icu must
# include PERIOD_INDEX for the period to vary during continuation,
# which it does in almost every periodic-orbit run - see
# bifpy.auto._process.run's own docstring for what leaving it out of
# icu instead does (holds the period fixed, not an error and not some
# other default).
PERIOD_INDEX = 11

# Auto-07p's reserved parameter index for the current integration time
# in a time integration run (IPS_TIME_INTEGRATION) - see the manual's
# "Description of AUTO-Constants", PAR reservation table, IPS=-2's own
# entry ("the integration time is stored in PAR(14)"), and
# auto/src/timeint.f90's AUTOTI, which unconditionally sets ICP(1)=14
# itself regardless of what icu the caller passes in - so a time-
# integration model's icu must be exactly [TIME_INDEX],
# and settings["npar"] must be at least this value even if the model
# itself has fewer problem parameters of its own (see
# auto/capi/bifpy_capi.f90's build_autoparameters, which enforces this
# floor defensively regardless, the same protection
# MAP_ITERATION_COUNT_INDEX above needs).
TIME_INDEX = 14

# Auto-07p's reserved parameter indices for a HomCont continuation
# (IPS_HOMCONT), a homoclinic or heteroclinic orbit truncated to a
# finite time interval - see auto/src/homcont.f90's INHO/STPNHO
# (specifically EIGHO's own call site, CALL EIGHO(AP,1,RR,RI,VT,
# PAR(12),ICP,PAR,NDM), confirming the exact slots directly rather
# than only from the manual's own, slightly looser wording). A HomCont
# model's stpnt callback must set:
#
#   - parameters[HOMCONT_ORBIT_LENGTH_INDEX - 1]
#     (PAR(11)) to a guess of the truncated orbit's own length in
#     time (how far the truncated interval extends from the
#     equilibrium and back, not the orbit's true, infinite duration)
#   - parameters[HOMCONT_EQUILIBRIUM_STATE_INDEX - 1]
#     through that plus ndim - 1 (PAR(12) through PAR(11+NDIM)) to the
#     coordinates of the saddle equilibrium the orbit leaves from and
#     returns to - required both when settings["iequib"] is 0 (the
#     equilibrium held fixed, via a pvls callback, rather than itself
#     continued) and when it is 1 (Auto-07p's own default: these are
#     then only this module's own initial guess, and the equilibrium's
#     own coordinates become genuine continuation unknowns solved for
#     alongside the orbit - see
#     examples/auto/fitzhugh_nagumo_shilnikov_branch_switching_continuation.py's
#     own docstring for a worked iequib=1 example, verified end-to-end
#     against the real installed Auto-07p)
#
# and settings["npar"] must be at least
# HOMCONT_EQUILIBRIUM_STATE_INDEX - 1 + ndim even if
# the model itself has fewer problem parameters of its own (see
# auto/capi/bifpy_capi.f90's build_autoparameters, which enforces this
# floor defensively regardless, the same protection
# MAP_ITERATION_COUNT_INDEX/TIME_INDEX
# above need).
HOMCONT_ORBIT_LENGTH_INDEX = 11
HOMCONT_EQUILIBRIUM_STATE_INDEX = 12

# Auto-07p's reserved parameter index for the objective function's own
# value in an optimization run (IPS_OPTIMIZATION) - see
# auto/src/optimization.f90's AUTOOP, which unconditionally sets
# ICP(1)=10 itself regardless of what icu the caller passes in, and
# FNC1, which drives PAR(10) to equal fopt's own returned value (a
# fold in PAR(10), reported the same way any other fold is, is
# exactly an extremum of the objective function - see the manual's
# "Free Parameters" chapter, "Optimization problems" section). An
# optimization model's icu must include both this index and its own
# free equation parameter's index, in that order (matching the
# manual's own documented convention, ICP=[10, <parameter>]) - listing
# 10 explicitly, even though AUTOOP would force it into icp(1) anyway,
# is what makes bifpy fill in icp(2) with the model's own free
# parameter correctly. settings["npar"] must be at least this value
# even if the model itself has fewer problem parameters of its own
# (see auto/capi/bifpy_capi.f90's build_autoparameters, which enforces
# this floor defensively regardless, the same protection every other
# reserved-parameter constant above needs).
OBJECTIVE_FUNCTION_INDEX = 10

# Auto-07p's reserved parameter indices for a parabolic-wave
# continuation (IPS_PARABOLIC_WAVES) - see auto/src/parabolic.f90's
# FNWS, which reads both unconditionally:
#
#   - parameters[WAVE_SPEED_INDEX - 1] (PAR(10)) is
#     the travelling wave's own speed - a model may hold this fixed
#     (set once in stpnt, never included in icu) or continue it, since
#     unlike every other reserved parameter above, AUTOPE never forces
#     this into icp itself.
#   - parameters[WAVE_DIFFUSION_COEFFICIENT_INDEX - 1]
#     through that plus ndim - 1 (PAR(15) through PAR(14+ndim)) are
#     the model's own diffusion coefficients, one per state variable,
#     always fixed (never continued).
#
# settings["npar"] must be at least
# WAVE_DIFFUSION_COEFFICIENT_INDEX - 1 + ndim even if
# the model itself has fewer problem parameters of its own (see
# auto/capi/bifpy_capi.f90's build_autoparameters, which enforces this
# floor defensively regardless, the same protection every other
# reserved-parameter constant above needs).
#
# A related, real asymmetry worth knowing about (documented at length
# in bifpy.auto._worker's own docstring): AUTOPE internally doubles the
# state Auto-07p's own machinery works with, to build the associated
# travelling-wave ODE (state, and its own derivative with respect to
# the wave's own travelling coordinate) - stpnt is called with this
# doubled dimension (and must supply a guess for both halves), while
# func continues to see the model's own true, undoubled dimension,
# unchanged.
WAVE_SPEED_INDEX = 10
WAVE_DIFFUSION_COEFFICIENT_INDEX = 15

# Auto-07p's reserved parameter indices for the other parabolic-PDE
# sub-modes sharing auto/src/parabolic.f90's own AUTOPE
# (IPS_PARABOLIC_WAVE_TRAIN, IPS_PARABOLIC_TIME_EVOLUTION_PERIODIC,
# IPS_PARABOLIC_TIME_EVOLUTION, IPS_PARABOLIC_STATIONARY_STATE) - see
# FNSP/FNPE/FNWP, all of which read PAR(11) directly, though for a
# different quantity each time (bifpy names each meaning separately
# below, even though they share the identical PAR slot, the same
# limited-slot-budget reuse HomCont's own truncated-orbit-length and a
# periodic orbit's own period already share with these):
#
#   - PARABOLIC_DOMAIN_LENGTH_INDEX (FNSP,
#     IPS_PARABOLIC_STATIONARY_STATE): the spatial domain's own
#     length.
#   - WAVE_TRAIN_WAVELENGTH_INDEX (FNWP,
#     IPS_PARABOLIC_WAVE_TRAIN): the periodic wave train's own
#     spatial period (wavelength) - continued the same way a periodic
#     orbit's own period is (see PERIOD_INDEX): auto/src/parabolic.f90's
#     IPS=12 dispatch reuses periodic.f90's own BCPS/ICPS/STPNPS/FNCSPS
#     verbatim -
#     the exact same periodicity boundary condition, phase condition,
#     starting-point convention and test-function dispatcher a
#     periodic orbit continuation (IPS_PERIODIC_ORBIT) uses, just
#     with FNWP (which wraps FNWS, the same wave-ODE equations
#     IPS_PARABOLIC_WAVES already builds) in place of FUNI.
#
# WAVE_DIFFUSION_COEFFICIENT_INDEX above applies to
# every parabolic-PDE sub-mode, not just IPS_PARABOLIC_WAVES.
#
# For IPS_PARABOLIC_TIME_EVOLUTION_PERIODIC/IPS_PARABOLIC_TIME_EVOLUTION
# specifically (genuine time evolution of the full PDE, via implicit
# Euler in time combined with collocation in space), AUTOPE also
# unconditionally sets ICP(1)=14 itself (bifpy.auto.TIME_INDEX
# - the identical reserved slot IPS_TIME_INTEGRATION uses, for a
# genuinely different purpose - a real footgun if the two problem
# types were ever combined carelessly, though nothing currently stops
# it) for the current simulation time, and reads
# parameters[PARABOLIC_PREVIOUS_TIME_INDEX - 1]
# (PAR(12)) for the previous time step, needed to form the implicit-
# Euler difference quotient.
PARABOLIC_DOMAIN_LENGTH_INDEX = 11
WAVE_TRAIN_WAVELENGTH_INDEX = 11
PARABOLIC_PREVIOUS_TIME_INDEX = 12

# Auto-07p's own "ISW" AUTO-constant (see its manual, "Description of
# AUTO-Constants", section "ISW"), relevant to
# bifpy.auto._process.restart. Only the values bifpy has
# actually driven end-to-end are named here - Auto-07p's manual
# documents other values (for example, ISW=3 for a locus of branch
# points in a system with no relevant symmetry) that
# restart's isw argument accepts as a plain integer, but
# which bifpy has not itself exercised.
ISW_SPECIAL_POINT_LOCUS = 2
"""Continues the *locus* of the same kind of special point a restart
is starting from (for example, a curve of folds in two parameters,
rather than a plain solution branch in one) - the most common kind of
restart, and the first one bifpy.auto._process.restart was
verified against (see tests/test_restart.py).
Requires one more free parameter in the restart's icu than was used
to find the point being restarted from - see the Auto-07p manual's
"Free Parameters" chapter, "Folds and Hopf bifurcations" section."""

ISW_HOPF_TO_PERIODIC_ORBIT = 1
"""Branch-switches from a Hopf bifurcation, found while continuing an
equilibrium, directly onto the family of periodic orbits that
bifurcate from it - a genuinely different kind of restart from
ISW_SPECIAL_POINT_LOCUS above (this synthesizes the bifurcating
orbit's own initial shape from the equilibrium's Jacobian, rather than
continuing a locus of the same kind of point), and the one case where
bifpy.auto._process.restart's settings["ips"] argument
deliberately differs from the restart point's own problem type (see
that function's docstring and its source_ips argument).

Despite the name, this is numerically the same value (1) Auto-07p
calls its "normal" ISW, used implicitly for every cold start - not a
distinct restart mode in Auto-07p's own ISW numbering. Auto-07p's own
setup code (INITPS, auto/src/periodic.f90) recognises this specific
situation - restarting at a Hopf-bifurcation-type point while
targeting a periodic-orbit continuation - automatically from the
restart point itself, rather than from a dedicated ISW value; this
name exists so a call site reads as what it does ("switch onto the
bifurcating periodic orbits") rather than the numerically-identical
but semantically unrelated "nothing special is happening here" a bare
isw=1 would suggest."""



# Auto-07p's own fixed set of special-point type codes its STOP AND SP
# AUTO-constants both accept (see the manual's "STOP" and "SP"
# sections), each mapped to its own ITP-family index - support.f90's
# own private ATYPES(-9:14) PARAMETER array, duplicated here the same
# way this module already duplicates every other Auto-07p-internal
# constant it needs but cannot import directly (support.f90 does not
# export ATYPES). Matching Auto-07p's own case-sensitive string
# comparison exactly - "hb3" is not "HB3". Used by
# bifpy.auto._process._check_stop_entries/_check_sp_entries
# (validation, before any subprocess starts) and
# bifpy.auto._worker._flatten_stop/_flatten_sp (turning a validated
# stop/sp list into the same flat (count, indices, values) shape
# uzr/thl/thu already use, rather than marshalling raw strings across
# the ctypes boundary). STOP and SP share this one table because both
# read the exact same ATYPES array on the Fortran side (support.f90's
# own INITSTOPCNTS loops over STOPS and SP identically, one after the
# other - see auto/capi/bifpy_capi.f90's own populate_ac_stop and
# populate_ac_sp).
#
# "BP" and "LP" each map to two indices: the algebraic/equilibrium
# family and the BVP family use the same short code for what
# bifpy.results.SolutionPoint.point_type_code already treats as two
# raw codes for one conceptual PointType. Auto-07p's own
# INITSTOPCNTS (support.f90) sets both indices' own stop-counters from
# a single matching STOP/SP entry, not just one - bifpy mirrors that
# exactly rather than trying to guess which family a caller means.
STOP_TYPE_INDICES = {
    "MX": (-9,), "R4": (-8,), "R3": (-7,), "R2": (-6,), "R1": (-5,),
    "UZ": (-4,), "ZH": (-3,), "CP": (-2,), "BT": (-1,),
    "BP": (1, 6), "LP": (2, 5), "HB": (3,),
    "PD": (7,), "TR": (8,), "EP": (9,),
    "GH": (10,), "LPD": (11,), "LTR": (12,), "PTR": (13,), "TTR": (14,),
}

# Splits one stop entry (e.g. "HB3") into its own type-code prefix and
# trailing occurrence count, e.g. ("HB", "3") - see STOP_TYPE_INDICES
# above for the valid prefixes. The prefix group is bounded to 2-3
# letters, matching every ATYPES entry's own actual length exactly (no
# valid code is shorter or longer) - not left unbounded, since an
# unbounded prefix would still ultimately be rejected by the
# STOP_TYPE_INDICES membership check in _check_stop_entries, but only
# after silently mis-describing a malformed entry (e.g. "HELLO3") as
# an "unrecognized type code" rather than the real problem, that it
# does not look like a stop entry's own format at all. The count group
# deliberately accepts a leading "-" even though the manual requires
# "a number n greater than zero": rejecting a negative count needs its
# own specific error message (see _check_stop_entries), which needs
# the malformed-entry check (this pattern not matching at all) to stay
# a separate, distinct failure from the wrong-sign check.
STOP_ENTRY_PATTERN = re.compile(r"^([A-Za-z]{2,3})(-?[0-9]+)$")

# Splits one sp entry into its own type-code prefix and optional
# trailing count, e.g. "HB3" -> ("HB", "3"), "LP0" -> ("LP", "0"),
# "LP" -> ("LP", None) - see the manual's own "SP" section: unlike a
# STOP entry, the trailing count may be omitted entirely (meaning
# "turn detection on, with no stop condition") or exactly 0 (meaning
# "turn detection off"), not only a positive occurrence count. The
# count group deliberately accepts a leading "-" even though the
# manual gives no meaning to a negative count for SP at all - the same
# reason STOP_ENTRY_PATTERN's own docstring gives: rejecting a
# negative count needs its own specific error message (see
# _check_sp_entries), which needs the malformed-entry check (this
# pattern not matching at all) to stay a separate, distinct failure
# from the wrong-sign check.
SP_ENTRY_PATTERN = re.compile(r"^([A-Za-z]{2,3})(-?[0-9]+)?$")

# Sentinel bifpy.auto._worker._flatten_sp uses, in the flattened
# integer values array bifpy_run/bifpy_restart take, for an sp entry
# whose own trailing count was omitted entirely (e.g. "LP", not
# "LP0"/"HB3") - "turn detection on, with no stop condition attached"
# (see the manual's own "SP" section). Chosen as -1 because every
# legitimate explicit count is >= 0 (0 turns detection off; a positive
# n stops at the nth occurrence - see SP_ENTRY_PATTERN above and
# bifpy.auto._process._check_sp_entries), so -1 can never collide with
# a real, caller-supplied value. auto/capi/bifpy_capi.f90's own
# populate_ac_sp checks for this same sentinel (sp_values(i) < 0) to
# decide whether to WRITE the type code alone or the type code
# immediately followed by the count.
SP_NO_COUNT = -1

# Every 3-letter code Auto-07p's own GETP function (auto/src/support.f90)
# recognizes - see bifpy.auto._worker.PvlsExtras.getp's own docstring for
# what each one means and which need a mesh (rather than a single point)
# to be meaningful. Validated case-insensitively in Python before ever
# calling into Fortran (getp_c/GETP expect exactly 3 characters - a
# shorter caller-supplied code would make Fortran read past the end of
# that buffer, a real memory-safety concern, not just a nicety - see
# _worker.PvlsExtras.getp), matching real Auto-07p's own SELECT CASE,
# which accepts both cases for every one of these identically.
GETP_CODES = frozenset((
    "NRM", "INT", "MAX", "MIN", "MXT", "MNT", "DTM", "WIN", "BV0", "BV1",
    "STP", "FLD", "STA", "EIG", "NDI", "NDX", "NTS", "NCO", "NBC", "NIN",
    "HBF", "BIF", "SPB",
))


def _library_path():
    """Returns the path to the compiled Auto-07p shared library bundled
    with this package - libbifpy.so on Linux, libbifpy.dylib on macOS,
    libbifpy.dll on Windows (matching setup.py's own per-platform build
    step, and auto/Makefile's SOEXT).
    """
    if sys.platform == "darwin":
        name = "libbifpy.dylib"
    elif sys.platform == "win32":
        name = "libbifpy.dll"
    else:
        name = "libbifpy.so"
    return pathlib.Path(__file__).parent / "_lib" / name


def load_library():
    """Loads and returns libbifpy.so as a fresh ctypes.CDLL.

    Every call to this function loads a new, independent copy of the
    library. bifpy relies on this for correctness: each continuation
    run happens in its own subprocess, which must be the first and
    only thing in that process to load libbifpy.so, so that
    Auto-07p's module-level Fortran state (open file units,
    allocatable arrays, ...) never carries over from a previous run.
    """
    lib = ctypes.CDLL(str(_library_path()))

    # getp_c (auto/src/user_c.f90 - upstream, vendored, already a
    # bind(c) wrapper around Auto-07p's own real GETP function,
    # auto/src/support.f90 - no bifpy-side Fortran wrapper needed at
    # all) is bifpy's first ctypes-bound function that returns an
    # actual value rather than void - ctypes assumes a C int return
    # by default, so restype must be set explicitly here or every
    # call would silently misinterpret the returned double.
    lib.getp_c.argtypes = [
        ctypes.c_char_p,  # code(3), in - a 3-letter code, e.g. b"NRM"
        ctypes.c_int,  # ic, in - by value
        ctypes.POINTER(ctypes.c_double),  # u(*), in - the same state/mesh data pvls itself received
    ]
    lib.getp_c.restype = ctypes.c_double

    return lib


class BifpySettings(ctypes.Structure):
    """Mirrors the bind(c) derived type `bifpy_settings` in
    auto/capi/bifpy_capi.f90. Field names, order and types must
    match that definition exactly - see it for what each field means.

    **Which AUTO-constants belong here, vs. their own separate keyword
    argument on bifpy.auto.run/restart**: a scalar (int/double)
    AUTO-constant set once per run belongs here, as a plain ctypes
    struct field.
    Anything variable-length or dict-shaped instead (icu, uzr, uzstop,
    thl, thu, ifixed, ipsi, irev, stop, parnames, unames) gets its own
    run()/restart() keyword argument, flattened via its own
    count+array marshaling, because a ctypes struct cannot hold a
    variable-length array. A callback (func, stpnt, bcnd, icnd, fopt,
    pvls, and the ``*_jac`` analytic-derivative variants) likewise gets
    its own keyword argument, becoming a ctypes function-pointer
    trampoline - a struct cannot hold a Python function either. A
    handful of keyword arguments (dat, restart_point, source_ips, isw,
    keep_output) are bifpy's own inventions with no direct Auto-07p
    AUTO-constant equivalent at all, needed only because bifpy's own
    Python-callable, no-file-system-labels calling convention differs
    from Auto-07p's own (see AGENTS.md's "Literal port compatibility"
    section). nicu/use_dat are this struct's own one documented
    exception to "every field here is caller-facing": both are always
    derived automatically (from len(icu) and dat is not None
    respectively, by bifpy.auto._process/_worker) and never set
    directly by a bifpy.auto caller.

    Every field here defaults, when omitted from a settings dict passed
    to bifpy.auto.run/restart, to exactly the value Auto-07p's own
    manual gives in its "Default AUTO Constants file" listing
    (doc/auto.tex, "Description of AUTO-Constants" chapter, "The
    AUTO-Constants File" section) - see _SETTINGS_DEFAULTS below,
    merged into settings by bifpy.auto._process.run/restart before this
    struct is ever constructed. No field is exempted from this,
    including ones (ndim, npar, ips) whose own default value is rarely
    useful in practice - the goal is behaving the same as a real c.*
    file that omits the same key, not curating which omissions are
    "sensible" to allow.
    """

    _fields_ = [
        ("ips", ctypes.c_int),
        ("ndim", ctypes.c_int),
        ("nicu", ctypes.c_int),  # always set from len(icu) by bifpy.auto._worker's own run/restart, never by a caller - see bifpy.auto._process._check_no_nicu
        ("npar", ctypes.c_int),
        ("nbc", ctypes.c_int),
        ("nint", ctypes.c_int),
        ("nmx", ctypes.c_int),
        ("npr", ctypes.c_int),
        ("ntst", ctypes.c_int),
        ("ncol", ctypes.c_int),
        ("iad", ctypes.c_int),
        ("ilp", ctypes.c_int),
        ("isp", ctypes.c_int),
        ("mxbf", ctypes.c_int),
        ("iads", ctypes.c_int),
        ("itmx", ctypes.c_int),
        ("itnw", ctypes.c_int),
        ("nwtn", ctypes.c_int),
        ("jac", ctypes.c_int),
        ("iid", ctypes.c_int),
        ("iplt", ctypes.c_int),
        ("nunstab", ctypes.c_int),
        ("nstab", ctypes.c_int),
        ("iequib", ctypes.c_int),
        ("itwist", ctypes.c_int),
        ("istart", ctypes.c_int),
        ("use_dat", ctypes.c_int),
        ("ds", ctypes.c_double),
        ("dsmin", ctypes.c_double),
        ("dsmax", ctypes.c_double),
        ("rl0", ctypes.c_double),
        ("rl1", ctypes.c_double),
        ("a0", ctypes.c_double),
        ("a1", ctypes.c_double),
        ("epsl", ctypes.c_double),
        ("epsu", ctypes.c_double),
        ("epss", ctypes.c_double),
        ("iis", ctypes.c_int),
        ("ibr", ctypes.c_int),  # initial branch number BR - 0 (default) means Auto-07p determines it automatically
        ("lab", ctypes.c_int),  # initial label number LAB - 0 (default) means Auto-07p determines it automatically
    ]


# Every BifpySettings field's own default value, exactly matching
# Auto-07p's own manual ("Default AUTO Constants file", doc/auto.tex,
# "Description of AUTO-Constants" chapter) - see BifpySettings's own
# class docstring above for the policy this implements. Merged into a
# caller's own settings dict (caller-supplied values always win) by
# bifpy.auto._process.run/restart, once, before any other code reads
# settings[...] - never applied here directly, since this module is
# not itself where a caller's settings dict is first seen.
#
# rl0/rl1/a0/a1 use sys.float_info.max (Python's own exact equivalent
# of Fortran's HUGE(1.0D0)) rather than an approximation like 1e300 -
# the two behave identically for every real result (nothing legitimate
# ever continues anywhere near either bound), but bifpy.auto's own
# stated compatibility goal calls for the exact value Auto-07p itself
# uses as a default, not merely a numerically-close stand-in.
_SETTINGS_DEFAULTS = {
    "ips": IPS_EQUILIBRIUM,
    "ndim": 2,
    "npar": NPARX,
    "nbc": 0,
    "nint": 0,
    "nmx": 0,
    "npr": 0,
    "ntst": 20,
    "ncol": 4,
    "iad": 3,
    "ilp": 1,
    "isp": 2,
    "mxbf": 10,
    "iads": 1,
    "itmx": 9,
    "itnw": 5,
    "nwtn": 3,
    "jac": 0,
    "iid": 2,
    "iplt": 0,
    "nunstab": -1,
    "nstab": -1,
    "iequib": 1,
    "itwist": 0,
    "istart": 5,
    "ds": 0.01,
    "dsmin": 0.005,
    "dsmax": 0.1,
    "rl0": -sys.float_info.max,
    "rl1": sys.float_info.max,
    "a0": -sys.float_info.max,
    "a1": sys.float_info.max,
    "epsl": 1e-7,
    "epsu": 1e-7,
    "epss": 1e-5,
    "iis": 3,
    "ibr": 0,
    "lab": 0,
}


class UserFunctionList(ctypes.Structure):
    """Mirrors the bind(c) derived type `user_function_list` in
    auto/src/user_c.f90: the struct Auto-07p reads its model
    callbacks from. bifpy points its fields at the trampoline
    functions built by bifpy.auto._worker for the current run.
    """

    _fields_ = [
        ("func", ctypes.c_void_p),
        ("stpnt", ctypes.c_void_p),
        ("bcnd", ctypes.c_void_p),
        ("icnd", ctypes.c_void_p),
        ("fopt", ctypes.c_void_p),
        ("pvls", ctypes.c_void_p),
        ("uses_fortran", ctypes.c_int),
    ]


# Callback signatures, matching the abstract interfaces in
# auto/src/user_c.f90 argument for argument. The first argument to
# CFUNCTYPE is the return type; None means "returns nothing", matching
# a Fortran SUBROUTINE. Scalar arguments declared with the Fortran
# VALUE attribute upstream (ndim, ijac, t, nbc, nint) are passed by
# value here too, which is ctypes' default for plain (non-POINTER)
# argtypes.
#
# Every array/pointer dummy argument is declared c_void_p, not
# ctypes.POINTER(ctypes.c_double)/POINTER(ctypes.c_int) - deliberately:
# ctypes then hands the Python trampoline a plain int address rather
# than a POINTER instance. bifpy.auto._worker's own _as_array/
# _as_fortran_matrix build a numpy view from that address via
# ctypes.Array.from_address, never via ctypes.cast(pointer,
# derived_type).contents (what np.ctypeslib.as_array does internally
# for a POINTER argument) - the latter, called on a pointer *received
# as a callback argument*, sets up a genuine ctypes-internal reference
# cycle (confirmed directly via gc.garbage inspection: a
# POINTER-to-c_double instance and its own keep-alive dict, holding
# each other alive) between the new derived view and the source
# pointer object, on every single call. With this subprocess's own
# cyclic GC permanently disabled (see _worker.py's own gc.disable()
# call and its docstring - a separate, unrelated, already-documented
# SIGSEGV risk), such a cycle is never reclaimed until the subprocess
# exits - harmless for every demo needing thousands to low millions of
# calls, but a real, confirmed ~1KB-per-call leak that exhausted
# memory and swap for examples/auto/plant_bursting_nerve_cell_continuation.py's
# own ~100 million calls. A c_void_p argument never constructs a
# POINTER instance in the first place, so there is nothing for this
# cycle to form around - confirmed leak-free over 8 million calls in
# isolation, with the exact same zero-copy numpy view semantics.

FUNC_C = ctypes.CFUNCTYPE(
    None,
    ctypes.c_int,  # ndim
    ctypes.c_void_p,  # u(ndim), in
    ctypes.c_void_p,  # icp(*), in
    ctypes.c_void_p,  # par(*), in
    ctypes.c_int,  # ijac
    ctypes.c_void_p,  # f(ndim), out
    ctypes.c_void_p,  # dfdu(ndim,ndim), inout
    ctypes.c_void_p,  # dfdp(ndim,*), inout
)

STPNT_C = ctypes.CFUNCTYPE(
    None,
    ctypes.c_int,  # ndim
    ctypes.c_double,  # t
    ctypes.c_void_p,  # u(ndim), inout
    ctypes.c_void_p,  # par(*), inout
)

PVLS_C = ctypes.CFUNCTYPE(
    None,
    ctypes.c_int,  # ndim
    ctypes.c_void_p,  # u(ndim), in
    ctypes.c_void_p,  # par(*), inout
)

BCND_C = ctypes.CFUNCTYPE(
    None,
    ctypes.c_int,  # ndim
    ctypes.c_void_p,  # par(*), in
    ctypes.c_void_p,  # icp(*), in
    ctypes.c_int,  # nbc
    ctypes.c_void_p,  # u0(ndim), in
    ctypes.c_void_p,  # u1(ndim), in
    ctypes.c_int,  # ijac
    ctypes.c_void_p,  # fb(nbc), out
    ctypes.c_void_p,  # dbc(nbc,*), inout
)

ICND_C = ctypes.CFUNCTYPE(
    None,
    ctypes.c_int,  # ndim
    ctypes.c_void_p,  # par(*), in
    ctypes.c_void_p,  # icp(*), in
    ctypes.c_int,  # nint
    ctypes.c_void_p,  # u(ndim), in
    ctypes.c_void_p,  # uold(ndim), in
    ctypes.c_void_p,  # udot(ndim), in
    ctypes.c_void_p,  # upold(ndim), in
    ctypes.c_int,  # ijac
    ctypes.c_void_p,  # fi(nint), out
    ctypes.c_void_p,  # dint(nint,*), inout
)

FOPT_C = ctypes.CFUNCTYPE(
    None,
    ctypes.c_int,  # ndim
    ctypes.c_void_p,  # u(ndim), in
    ctypes.c_void_p,  # icp(*), in
    ctypes.c_void_p,  # par(*), in
    ctypes.c_int,  # ijac
    ctypes.c_void_p,  # fs, out
    ctypes.c_void_p,  # dfdu(ndim), inout
    ctypes.c_void_p,  # dfdp(*), inout
)
