! Fortran entry point bifpy's Python ctypes layer calls into.
!
! Auto-07p's own front end (upstream's PROGRAM AUTO, vendored here as
! bin/auto.f90) reads an AUTO constants file (c.xxx or fort.2), builds
! an AUTOPARAMETERS value from it, and dispatches to the driver
! subroutine for the requested problem type (AUTOAEP for algebraic
! systems, AUTOEQ for equilibria of ODEs, and so on). That
! reading-a-text-file step, and the dispatch itself, live inside
! PROGRAM AUTO as internal subroutines (AUTOI, INIT, INIT1), which
! Fortran does not allow other program units to call - so this module
! reimplements the small part of that logic needed to go directly
! from a set of settings supplied by Python to a running continuation,
! without ever writing or reading a constants file.
!
! bifpy_settings mirrors a subset of Auto-07p's own "AUTO constants"
! (see the Auto-07p manual, chapter "Description of AUTO-Constants")
! - only the ones relevant to the problem types bifpy currently
! supports (Auto-07p's IPS=-2, time integration; IPS=-1, fixed points
! of discrete dynamical systems (maps); IPS=0, algebraic systems;
! IPS=1, equilibria of ODEs; IPS=2, periodic orbits of ODEs; IPS=4,
! general boundary value problems; IPS=5, optimization; IPS=9,
! HomCont; and IPS=11, spatially-homogeneous solutions of parabolic
! PDEs, written as their own associated travelling-wave ODE) are
! exposed; everything else uses the same defaults Auto-07p's own front
! end uses for a fresh (non restart) run. This will grow as bifpy adds
! support for more of Auto-07p's problem types.
!
! Two entry points are provided: bifpy_run, a cold start (see its own
! docstring), and bifpy_restart, which resumes from a point a
! previous run already found (Auto-07p's own "IRS" restart mechanism
! - see bifpy_restart's docstring for which problem types this
! supports and a periodic-orbit-specific wrinkle in how it must be
! used).
!
! THE parnames/unames FEATURE. Real Auto-07p's own c.* files can name
! individual PAR/U slots (the manual's own "Parameter Names" section:
! "parnames = {1:'alpha', ...}", "unames = {...}"), after which every
! other AUTO-constant that references a parameter or state variable -
! ICP/icu, UZR, UZSTOP, THL, THU - may use that name in place of a
! plain number, anywhere. Auto-07p's own real front end resolves every
! one of these through a single function, NAMEIDX (auto/src/support.f90,
! vendored here unmodified) - a name-or-number string is looked up
! against a TYPE(INDEXSTR) name table (AUTO_CONSTANTS::parnames/
! unames), with its own "PERIOD" special case (falls back to index 11,
! Auto-07p's own reserved period slot, needing no table entry at all)
! and leading "-" sign convention (UZR/UZSTOP's own "stop here"
! marker), and a plain numeric-string fallback when the name is not in
! the table at all (an ordinary "3" resolves to 3 directly). This
! module reuses that same real NAMEIDX for every one of icu/UZR/
! UZSTOP/THL/THU, rather than reimplementing name resolution
! separately in Python - see resolve_icu, populate_ac_uzr,
! populate_ac_thl and populate_ac_thu below, all of which now take a
! *textual* (13-character, space-padded) form of their own index
! argument for exactly this reason, and bifpy_resolve_icu, exposed
! separately so bifpy.auto._worker can resolve icu on the Python side
! before a run even starts (needed for building analytic-derivative
! callback trampolines - see that subroutine's own docstring).
! parnames/unames themselves must be populated (populate_ac_parnames/
! populate_ac_unames below) before any of this other resolution
! happens, mirroring how a real Auto-07p c.* file's own top-level
! parnames/unames dict is read before anything that might reference it.
module bifpy_capi

  use, intrinsic :: iso_c_binding
  use auto_constants, only: autoparameters, ac_icu => icu, &
       ivuzr, ivuzstop, ivthu, ivthl, parnames, unames, sp, stops, &
       uvals, parvals, ty, efile, sfile, svfile, datfile, newcfile, &
       ndim, ips, irs, ilp, ntst, ncol, iad, isp, isw, iplt, nbc, nint, &
       nmx, rl0, rl1, a0, a1, npr, mxbf, iis, iid, itmx, itnw, nwtn, jac, &
       epsl, epsu, epss, ds, dsmin, dsmax, iads, npar, ibr, lab
  use toolboxae, only: autoaep
  use equilibrium, only: autoeq
  use periodic, only: autops
  use maps, only: autods
  use toolboxbv, only: autobvp
  use timeint, only: autoti
  use homcont, only: autoho, instrho
  use optimization, only: autoop
  use parabolic, only: autope
  use io, only: findlb
  ! ap => av: bifpy_run/bifpy_restart's own "ap" is deliberately not a
  ! private local variable - it is support.f90's own module-level AV,
  ! renamed on import, mirroring upstream Auto-07p's own real front end
  ! exactly (main.f90, not vendored here, does the identical
  ! "USE SUPPORT, ONLY: AP=>AV"). GETP (support.f90) reads AV directly
  ! and has no other way to learn anything about the run in progress -
  ! without this alias, AV would stay at Fortran's zero-initialized
  ! default for the whole run (nothing else ever writes to it), making
  ! GETP silently take its own "single point" code path regardless of
  ! problem type. Aliasing ap to AV from its very first assignment
  ! instead means every subroutine ap is later passed to by reference
  ! (init1, the driver dispatch, findlb, ...) is - exactly as in real
  ! Auto-07p - already updating the same memory GETP reads, with no
  ! separate re-synchronization step needed anywhere, at any point
  ! during the run.
  use support, only: ap => av, autostop, nameidx, lbtype

  implicit none
  private
  public :: bifpy_settings, bifpy_run, bifpy_restart, bifpy_resolve_icu

  ! Auto-07p's own numeric code for each problem type bifpy supports
  ! (its AUTOPARAMETERS%IPS field) - see the Auto-07p manual, chapter
  ! "Description of AUTO-Constants", section "IPS".
  integer, parameter :: IPS_TIME_INTEGRATION = -2
  integer, parameter :: IPS_MAP = -1
  integer, parameter :: IPS_ALGEBRAIC_SYSTEM = 0
  integer, parameter :: IPS_EQUILIBRIUM = 1
  integer, parameter :: IPS_PERIODIC_ORBIT = 2
  integer, parameter :: IPS_GENERAL_BVP = 4
  integer, parameter :: IPS_GENERAL_BVP_WITH_FLOQUET_MULTIPLIERS = 7
  integer, parameter :: IPS_OPTIMIZATION = 5
  integer, parameter :: IPS_OPTIMIZATION_OF_PERIODIC_SOLUTIONS = 15
  integer, parameter :: IPS_HOMCONT = 9
  integer, parameter :: IPS_PARABOLIC_WAVES = 11
  integer, parameter :: IPS_PARABOLIC_WAVE_TRAIN = 12
  integer, parameter :: IPS_PARABOLIC_TIME_EVOLUTION_PERIODIC = 14
  integer, parameter :: IPS_PARABOLIC_TIME_EVOLUTION = 16
  integer, parameter :: IPS_PARABOLIC_STATIONARY_STATE = 17

  ! bifpy's own copy of support.f90's own private ATYPES(-9:14)
  ! PARAMETER array - not importable directly (support.f90 keeps it
  ! out of its own PUBLIC list), so duplicated here the same way this
  ! whole module already duplicates every other Auto-07p-internal
  ! constant it needs but cannot import (e.g. the IPS_* parameters
  ! above). Declared once, at module scope, and shared by
  ! populate_ac_stop and populate_ac_sp below (both build a STOP/SP-
  ! format string from the exact same (type index, count) shape) -
  ! not two separate local copies - so there is only ever one place to
  ! keep in sync with upstream if support.f90's own array is ever
  ! reordered or extended.
  character(len=3), parameter :: atypes_mirror(-9:14) = &
       (/ 'MX ','R4 ','R3 ','R2 ','R1 ','UZ ','ZH ','CP ','BT ','   ', &
          'BP ','LP ','HB ','   ','LP ','BP ','PD ','TR ','EP ', &
          'GH ','LPD','LTR','PTR','TTR' /)

  type, bind(c) :: bifpy_settings
     integer(c_int) :: ips       ! which kind of problem this is - one of the IPS_* parameters above
     integer(c_int) :: ndim      ! number of state variables
     integer(c_int) :: nicu      ! number of entries in icu (below) - always len(icu) itself, set by bifpy's own Python layer (bifpy.auto._worker), never a caller-facing value; mirrors upstream main.f90's own "AP%NICP=SIZE(ICU)" exactly - real Auto-07p has no user-settable NICP AUTO-constant either
     integer(c_int) :: npar      ! number of problem parameters
     integer(c_int) :: nbc       ! number of boundary conditions (periodic orbits and general BVPs only; 0 otherwise)
     integer(c_int) :: nint      ! number of integral constraints (periodic orbits and general BVPs only; 0 otherwise)
     integer(c_int) :: nmx       ! max number of continuation steps
     integer(c_int) :: npr       ! save the current solution every npr steps, in addition to special/labeled points - 0 disables this entirely (manual, "Description of AUTO-Constants" chapter, "Output Control" section, NPR)
     integer(c_int) :: ntst      ! number of mesh intervals (periodic orbits and general BVPs only)
     integer(c_int) :: ncol      ! collocation points per mesh interval, 2-7 (periodic orbits and general BVPs only)
     integer(c_int) :: iad       ! mesh adaption frequency, 0: fixed mesh (periodic orbits and general BVPs only)
     integer(c_int) :: ilp       ! detect folds (limit points)? 1/0
     integer(c_int) :: isp       ! detect special points (branch points...)? 0,1,2
     integer(c_int) :: mxbf      ! algebraic/equilibrium problems only (ae.f90): max number of branch points to trace bifurcating families from - positive traces the first mxbf in both directions, negative traces the first abs(mxbf) in one direction only (manual, "Description of AUTO-Constants" chapter, "Computation Constants" section, MXBF)
     integer(c_int) :: iads      ! step size adaption frequency (0: fixed step)
     integer(c_int) :: itmx      ! max iterations while locating a special point
     integer(c_int) :: itnw      ! max Newton/Chord iterations per step
     integer(c_int) :: nwtn      ! Newton steps before switching to chord
     integer(c_int) :: jac       ! 1 if the model supplies its own Jacobian, 0 to difference it
     integer(c_int) :: iid       ! diagnostic detail written to fort.9: 0 none, 1 minimal, 2 regular (recommended), 3-5 increasingly verbose solver debug output
     integer(c_int) :: iplt      ! redefines the principal solution measure; 0 uses the default (L2-norm) - see the manual's IPLT section
     integer(c_int) :: nunstab   ! HomCont only: dimension of the unstable manifold at the equilibrium, -1 to detect automatically
     integer(c_int) :: nstab     ! HomCont only: dimension of the stable manifold at the equilibrium, -1 to detect automatically
     integer(c_int) :: iequib    ! HomCont only: how the equilibrium itself is handled - 0: fixed (read from PAR(12)..PAR(11+NDIM), not continued); other values continue it too - see the manual's HomCont chapter
     integer(c_int) :: itwist    ! HomCont only: 1 to also compute the torsion of a twisted homoclinic orbit, 0 otherwise
     integer(c_int) :: istart    ! HomCont only: how to start the continuation - Auto-07p's own real default (5) resolves to 1, or to 4 when restarting from a point whose own original problem type is neither homoclinic nor algebraic (auto/src/homcont.f90's own INHO); 2 is what every HomCont demo bifpy has been tested against uses explicitly (an orbit guess supplied via stpnt/dat) - see the manual's HomCont chapter for the others
     integer(c_int) :: use_dat   ! 1 if the caller supplied starting-orbit data via a file (Auto-07p's own AUTO_CONSTANTS::DATFILE) instead of stpnt alone - see bifpy_run's own comment
     real(c_double) :: ds        ! initial arclength step size
     real(c_double) :: dsmin     ! minimum arclength step size
     real(c_double) :: dsmax     ! maximum arclength step size
     real(c_double) :: rl0       ! lower bound on the continuation parameter
     real(c_double) :: rl1       ! upper bound on the continuation parameter
     real(c_double) :: a0        ! lower bound on the principal solution measure
     real(c_double) :: a1        ! upper bound on the principal solution measure
     real(c_double) :: epsl      ! convergence criterion for parameters
     real(c_double) :: epsu      ! convergence criterion for solution components
     real(c_double) :: epss      ! convergence criterion for special points
     integer(c_int) :: iis       ! controls whether a saved point's own restart record includes its own branch-direction data (support.f90's own DIRECTION function): 0 never, 1 only for certain point types, 2 every point except REGULAR, anything else (3, Auto-07p's own default) always - no known real demo needs a non-default value, but Auto-07p itself exposes it as an ordinary AUTO-constant, so bifpy does too
     integer(c_int) :: ibr       ! initial branch number BR - 0 (the default) means Auto-07p determines it automatically: auto/src/io.f90's own NEWLAB sets it to one past the highest branch number already in use ("AP%IBR=MBR+1", 1 for a fresh run since MBR starts at 0) unless this is already nonzero, in which case NEWLAB leaves it alone and, for a restart, FINDLB does too ("IF(AP%IBR==0)AP%IBR=IBR" only copies the restart record's own BR when this was still 0)
     integer(c_int) :: lab       ! initial label number LAB - 0 (the default) means Auto-07p determines it automatically (auto/src/io.f90's own INIT2: "IF(AP%LAB.EQ.0)AP%LAB=MLAB+1", one past the highest label already seen); a nonzero value avoids the need to relabel after a non-appended continuation (manual, "Description of AUTO-Constants" chapter, "LAB" section)
  end type bifpy_settings

contains

  ! Runs a continuation of the problem type named by settings%ips
  ! (one of the IPS_* parameters above) using the model callbacks
  ! already registered in user_c's `user` struct (see
  ! auto/src/user_c.f90), and writes its results using Auto-07p's
  ! normal output files (fort.7, fort.8, fort.9) in the current
  ! working directory.
  !
  ! icu is the array of 1-based parameter indices to continue in, the
  ! first being the primary (active) continuation parameter; its
  ! length must match settings%nicu. For a periodic orbit
  ! (IPS_PERIODIC_ORBIT), icu must include 11, Auto-07p's reserved
  ! parameter index for the orbit's period, if the period is to vary
  ! (as it does in almost every periodic-orbit continuation). Passed
  ! straight through, unmodified, from bifpy's own Python-side icu -
  ! see the CONVENTION comment atop bifpy.auto._capi's reserved-index
  ! constants (src/bifpy/_capi.py) for why bifpy's own Python API
  ! keeps this 1-based rather than translating it to a 0-based
  ! convention the way it does for parameters/state themselves.
  !
  ! Every run this subroutine performs is what Auto-07p calls a "cold
  ! start": settings%ips, together with the model callbacks, is all
  ! that is needed - there is no dependency on a previous run, and no
  ! restart file is read. In particular, for periodic orbits, this
  ! means the model's stpnt callback must supply an approximate guess
  ! for the whole shape of the orbit itself (see auto/src/user_c.f90
  ! and bifpy.auto._worker for how stpnt's "t" argument sweeps across one
  ! period for this problem type) - bifpy does not yet support
  ! Auto-07p's other way of starting a periodic orbit continuation,
  ! automatically switching onto one from a previously-computed Hopf
  ! bifurcation point.
  !
  ! This subroutine returns normally (status = 0) if and only if the
  ! run completed without Auto-07p reaching an unrecoverable error. On
  ! an unrecoverable error, Auto-07p calls AUTOSTOP(), which
  ! terminates the process immediately (see
  ! auto/patches/support.f90.patch) - bifpy always runs this
  ! library in its own subprocess so this cannot affect the caller,
  ! and treats a non-zero exit status from that subprocess as such an
  ! error.
  !
  ! settings%use_dat: if nonzero, sets AUTO_CONSTANTS::DATFILE to a
  ! fixed name ("bifpy.dat", expected already written into the current
  ! working directory by the caller - see bifpy.auto._process.run's
  ! own docstring) before dispatching to the driver below. This is
  ! Auto-07p's own "Starting Strategies" mechanism (ii) in the manual -
  ! reading a starting orbit's shape from a plain data file instead of
  ! computing it in stpnt: STPNUB (auto/src/toolboxbv.f90) reads the
  ! file's own (T, U(1:NDIM)) rows when DATFILE is set, rescales T to
  ! [0,1] itself regardless of the file's own raw time units, and
  ! resamples onto Auto-07p's own mesh - stpnt is still called
  ! afterwards (for PAR values only; the state it computes is
  ! discarded) exactly the same way it always is, so no special no-op
  ! stpnt is ever needed. Applies to IPS_GENERAL_BVP directly (STPNUB
  ! is its own STPNBV's cold-start path) and to IPS_HOMCONT (STPNHO,
  ! auto/src/homcont.f90, calls the same STPNBV for its own cold
  ! start) - no other problem type's own starting-point routine reads
  ! DATFILE at all, so use_dat is only meaningful for these two.
  subroutine bifpy_run(settings, icu_text, uzr_count, uzr_indices_text, uzr_values, &
       ifixed_count, ifixed_values, ipsi_count, ipsi_values, irev_count, irev_values, &
       thl_count, thl_indices_text, thl_values, thu_count, thu_indices_text, thu_values, &
       stop_count, stop_indices, stop_values, sp_count, sp_indices, sp_values, &
       parnames_count, parnames_indices, parnames_text, &
       unames_count, unames_indices, unames_text, status) &
       bind(c, name="bifpy_run")
    type(bifpy_settings), intent(in) :: settings
    character(c_char), intent(in) :: icu_text(13, settings%nicu)
    integer(c_int), intent(in), value :: uzr_count
    character(c_char), intent(in) :: uzr_indices_text(13, uzr_count)
    real(c_double), intent(in) :: uzr_values(uzr_count)
    integer(c_int), intent(in), value :: ifixed_count
    integer(c_int), intent(in) :: ifixed_values(ifixed_count)
    integer(c_int), intent(in), value :: ipsi_count
    integer(c_int), intent(in) :: ipsi_values(ipsi_count)
    integer(c_int), intent(in), value :: irev_count
    integer(c_int), intent(in) :: irev_values(irev_count)
    integer(c_int), intent(in), value :: thl_count
    character(c_char), intent(in) :: thl_indices_text(13, thl_count)
    real(c_double), intent(in) :: thl_values(thl_count)
    integer(c_int), intent(in), value :: thu_count
    character(c_char), intent(in) :: thu_indices_text(13, thu_count)
    real(c_double), intent(in) :: thu_values(thu_count)
    integer(c_int), intent(in), value :: stop_count
    integer(c_int), intent(in) :: stop_indices(stop_count)
    integer(c_int), intent(in) :: stop_values(stop_count)
    integer(c_int), intent(in), value :: sp_count
    integer(c_int), intent(in) :: sp_indices(sp_count)
    integer(c_int), intent(in) :: sp_values(sp_count)
    integer(c_int), intent(in), value :: parnames_count
    integer(c_int), intent(in) :: parnames_indices(parnames_count)
    character(c_char), intent(in) :: parnames_text(13, parnames_count)
    integer(c_int), intent(in), value :: unames_count
    integer(c_int), intent(in) :: unames_indices(unames_count)
    character(c_char), intent(in) :: unames_text(13, unames_count)
    integer(c_int), intent(out) :: status

    ! ap itself is support.f90's own module-level AV (see this module's
    ! own "use support, only: ap => av" above) - not declared locally
    ! here on purpose.
    integer, allocatable :: icp(:)
    integer :: icu(settings%nicu)

    call init_constants_module
    if (settings%use_dat /= 0) datfile = 'bifpy.dat'
    ! parnames/unames must be populated before icu is resolved (via
    ! NAMEIDX) and before build_autoparameters/init1 dispatch to a
    ! driver that resolves UZR/UZSTOP/THL/THU itself, deep inside the
    ! vendored call chain (see populate_ac_parnames's own docstring).
    call populate_ac_parnames(parnames_count, parnames_indices, parnames_text)
    call populate_ac_unames(unames_count, unames_indices, unames_text)
    icu = resolve_icu(icu_text, settings%nicu)
    call populate_ac_icu(settings%nicu, icu_text)
    call populate_ac_uzr(uzr_count, uzr_indices_text, uzr_values)
    call populate_ac_thl(thl_count, thl_indices_text, thl_values)
    call populate_ac_thu(thu_count, thu_indices_text, thu_values)
    call populate_ac_stop(stop_count, stop_indices, stop_values)
    call populate_ac_sp(sp_count, sp_indices, sp_values)
    ap = build_autoparameters(settings, icu, irs=0, isw=1)
    ap%nuzr = uzr_count
    call init1(ap)
    call sync_constants_scalars(ap)
    call allocate_icp(ap, settings%nicu, icu, icp)

    ! This mirrors the relevant part of the SELECT CASE in AUTOI
    ! (bin/auto.f90) - only the three cases bifpy currently implements
    ! are here. bifpy.auto._process validates settings["ips"] itself before
    ! ever starting this subprocess, so CASE DEFAULT below should be
    ! unreachable in practice; it is a defensive fallback, not the
    ! primary way an unsupported problem type is reported to a caller.
    select case (settings%ips)
    case (IPS_ALGEBRAIC_SYSTEM)
       call autoaep(ap, icp, icu)
    case (IPS_EQUILIBRIUM)
       call autoeq(ap, icp, icu)
    case (IPS_PERIODIC_ORBIT)
       call autops(ap, icp, icu)
    case (IPS_MAP)
       call autods(ap, icp, icu)
    case (IPS_GENERAL_BVP)
       call autobvp(ap, icp, icu)
    case (IPS_GENERAL_BVP_WITH_FLOQUET_MULTIPLIERS)
       ! Mirrors upstream Auto-07p's own top-level dispatch exactly
       ! (auto/src/main.f90: "IF(IPS==2.OR.(IPS==7.AND.ABS(ISW)<=1))
       ! THEN CALL AUTOPS(...) ELSE CALL AUTOBVP(...)") - for the
       ! ordinary case (ABS(ISW)<=1; bifpy_run always has isw=1, so
       ! this branch is always taken here), IPS=7 is driven by AUTOPS
       ! (auto/src/periodic.f90), the *same* driver IPS=2 uses - not
       ! AUTOBVP. periodic.f90 already has full, correct
       ! Floquet-multiplier handling for IPS=7 built in (its own
       ! "IF(IPS/=7)" branches throughout). Do not add
       ! Floquet-multiplier-computing code to AUTOBVP's own driver
       ! instead - Auto-07p's own real dispatch never reaches AUTOBVP
       ! for this case at all, so any such addition would simply never
       ! run; this call to AUTOPS is the correct route, with zero
       ! changes to any vendored Auto-07p algorithm.
       call autops(ap, icp, icu)
    case (IPS_TIME_INTEGRATION)
       call autoti(ap, icp, icu)
    case (IPS_HOMCONT)
       call setup_and_call_autoho(ap, icp, icu, settings, ifixed_count, ifixed_values, &
            ipsi_count, ipsi_values, irev_count, irev_values)
    case (IPS_OPTIMIZATION, IPS_OPTIMIZATION_OF_PERIODIC_SOLUTIONS)
       ! AUTOOP (auto/src/optimization.f90) already branches on AP%IPS
       ! itself (5 vs 15) internally - IPS=15 drives an entirely
       ! different, BVP-family extended system (AUTOBV, doubled state
       ! for the adjoint/costate variables) than IPS=5's own algebraic
       ! one (AUTOAE) - both reachable through this one call.
       call autoop(ap, icp, icu)
    case (IPS_PARABOLIC_WAVES, IPS_PARABOLIC_WAVE_TRAIN, IPS_PARABOLIC_TIME_EVOLUTION_PERIODIC, &
          IPS_PARABOLIC_TIME_EVOLUTION, IPS_PARABOLIC_STATIONARY_STATE)
       ! AUTOPE (auto/src/parabolic.f90) dispatches internally on
       ! settings%ips (already copied into ap%ips by build_autoparameters
       ! below) across all five of its own sub-modes - one call here
       ! covers all of them.
       call autope(ap, icp, icu)
    case default
       status = 1
       deallocate(icp)
       return
    end select

    deallocate(icp)
    status = 0

  end subroutine bifpy_run

  ! Restarts a continuation from a previously computed, labeled point
  ! (Auto-07p's own "IRS" restart mechanism - see the manual's
  ! "Description of AUTO-Constants" chapter, sections "IRS" and
  ! "ISW"), instead of starting cold from the model's stpnt callback.
  ! The most common use is continuing the *locus* of a special point
  ! (for example, a fold) in one more free parameter than was used to
  ! find it in the first place (isw = 2 - see the manual's "Free
  ! Parameters" chapter, "Folds and Hopf bifurcations" section).
  !
  ! Supports IPS_ALGEBRAIC_SYSTEM, IPS_EQUILIBRIUM (which share the
  ! restart file format bifpy.auto._parsing.write_restart_record writes -
  ! see that function's docstring for the format itself, matching
  ! WRTSP8 in auto/src/ae.f90) and IPS_PERIODIC_ORBIT (a different,
  ! unrelated restart file format, written by
  ! bifpy.auto._parsing.write_periodic_orbit_restart_record, matching
  ! WRTBV8 in auto/src/bvp.f90) - see its own docstring for a
  ! periodic-orbit-specific wrinkle: Auto-07p forces
  ! a short "generating starting data" sub-run for a fresh restart at
  ! a plain, just-found special point, so tracing an actual locus of
  ! periodic-orbit special points needs bifpy.auto._process.restart
  ! called twice - once from the original point, then again from that
  ! first call's own labeled output point - not once, unlike the
  ! other two problem types). Auto-07p's own STPNT is never called for
  ! a restart of any of these three - the starting point is read back
  ! from the restart file instead - so bifpy.auto._worker.restart does not
  ! wire one up.
  !
  ! irs is the label to restart from; the caller (bifpy.auto._process.restart)
  ! is responsible for having already written a restart file (named
  ! fort.3 in the current working directory) containing a record for
  ! that exact label, via bifpy.auto._parsing.write_restart_record or
  ! write_periodic_orbit_restart_record as appropriate.
  !
  ! Fails via Auto-07p's own AUTOSTOP() (see bifpy_run's docstring for
  ! what that means for bifpy's subprocess-per-run design) if no
  ! record for label irs is found in fort.3.
  subroutine bifpy_restart(settings, icu_text, irs, isw, has_ty, ty_text, uzr_count, uzr_indices_text, uzr_values, &
       ifixed_count, ifixed_values, ipsi_count, ipsi_values, irev_count, irev_values, &
       thl_count, thl_indices_text, thl_values, thu_count, thu_indices_text, thu_values, &
       stop_count, stop_indices, stop_values, sp_count, sp_indices, sp_values, &
       parnames_count, parnames_indices, parnames_text, &
       unames_count, unames_indices, unames_text, status) &
       bind(c, name="bifpy_restart")
    type(bifpy_settings), intent(in) :: settings
    character(c_char), intent(in) :: icu_text(13, settings%nicu)
    integer(c_int), intent(in), value :: irs
    integer(c_int), intent(in), value :: isw
    integer(c_int), intent(in), value :: has_ty
    character(c_char), intent(in) :: ty_text(13)
    integer(c_int), intent(in), value :: uzr_count
    character(c_char), intent(in) :: uzr_indices_text(13, uzr_count)
    real(c_double), intent(in) :: uzr_values(uzr_count)
    integer(c_int), intent(in), value :: ifixed_count
    integer(c_int), intent(in) :: ifixed_values(ifixed_count)
    integer(c_int), intent(in), value :: ipsi_count
    integer(c_int), intent(in) :: ipsi_values(ipsi_count)
    integer(c_int), intent(in), value :: irev_count
    integer(c_int), intent(in) :: irev_values(irev_count)
    integer(c_int), intent(in), value :: thl_count
    character(c_char), intent(in) :: thl_indices_text(13, thl_count)
    real(c_double), intent(in) :: thl_values(thl_count)
    integer(c_int), intent(in), value :: thu_count
    character(c_char), intent(in) :: thu_indices_text(13, thu_count)
    real(c_double), intent(in) :: thu_values(thu_count)
    integer(c_int), intent(in), value :: stop_count
    integer(c_int), intent(in) :: stop_indices(stop_count)
    integer(c_int), intent(in) :: stop_values(stop_count)
    integer(c_int), intent(in), value :: sp_count
    integer(c_int), intent(in) :: sp_indices(sp_count)
    integer(c_int), intent(in) :: sp_values(sp_count)
    integer(c_int), intent(in), value :: parnames_count
    integer(c_int), intent(in) :: parnames_indices(parnames_count)
    character(c_char), intent(in) :: parnames_text(13, parnames_count)
    integer(c_int), intent(in), value :: unames_count
    integer(c_int), intent(in) :: unames_indices(unames_count)
    character(c_char), intent(in) :: unames_text(13, unames_count)
    integer(c_int), intent(out) :: status

    ! ap itself is support.f90's own module-level AV (see this module's
    ! own "use support, only: ap => av" above) - not declared locally
    ! here on purpose.
    integer, allocatable :: icp(:)
    integer :: icu(settings%nicu)
    integer :: irs_found, nfpr_found, npar_found
    logical :: found

    call init_constants_module
    call populate_ac_parnames(parnames_count, parnames_indices, parnames_text)
    call populate_ac_unames(unames_count, unames_indices, unames_text)
    icu = resolve_icu(icu_text, settings%nicu)
    call populate_ac_icu(settings%nicu, icu_text)
    call populate_ac_ty(has_ty, ty_text)
    call populate_ac_uzr(uzr_count, uzr_indices_text, uzr_values)
    call populate_ac_thl(thl_count, thl_indices_text, thl_values)
    call populate_ac_thu(thu_count, thu_indices_text, thu_values)
    call populate_ac_stop(stop_count, stop_indices, stop_values)
    call populate_ac_sp(sp_count, sp_indices, sp_values)
    ap = build_autoparameters(settings, icu, irs=irs, isw=isw)
    ap%nuzr = uzr_count
    call init1(ap)
    call sync_constants_scalars(ap)

    ! FINDLB (auto/src/io.f90) reads fort.3, locates the record whose
    ! label matches irs, and - as a side effect - sets ap%itp, ap%ibr
    ! and ap%itpst from it, which is what drives the problem-type
    ! driver below (via INITAE, called from autoaep/autoeq) into its
    ! restart-specific behaviour rather than a cold start. Unit 3 is
    ! Auto-07p's own hardcoded restart-file unit for a plain (unnamed)
    ! restart file - see FINDLB's own source.
    irs_found = irs
    call findlb(ap, 3, irs_found, nfpr_found, npar_found, found)

    ! Mirrors upstream Auto-07p's own FINDLB_OR_STOP (auto/src/main.f90:
    ! "AP%NFPR=NFPR", run unconditionally right after its own FINDLB
    ! call, same place as here, even before checking FOUND) - some
    ! problem-type drivers below (AUTOOP in particular) need to know
    ! the restart point's own real NFPR, not just this call's icu, to
    ! decide how to restart: AUTOOP's own NFPRPREV<6 check (choosing
    ! between STPNPO, for a first-ever entry into this problem type,
    ! and STPNBV, for restarting an existing extended-system point
    ! with possibly-reconfigured active parameters) reads AP%NFPR
    ! before AUTOOP's own override runs, so it must already hold the
    ! restart point's real value here, not the ap%nfpr=1 default
    ! build_autoparameters set for a cold start.
    ap%nfpr = nfpr_found
    if (.not. found) then
       write(6, '(A,I0,A)') &
            'bifpy_restart: no point labeled ', irs, ' was found in fort.3.'
       call autostop()
    end if

    ! Mirrors upstream Auto-07p's own FINDLB_OR_STOP (auto/src/main.f90:
    ! "AP%NPAR=MAX(NPARR,AP%NPAR)", run immediately after its own FINDLB
    ! call, same place as here) - the restart label's own point may have
    ! been computed by a run that needed more parameter slots than this
    ! call's own settings%npar declares (for example, extra branch-
    ! switching bookkeeping data Auto-07p itself writes past a caller-
    ! declared NPAR), and widening here, before PAR is ever allocated by
    ! the autoXXX driver dispatched to below, is what avoids a spurious
    ! "NPAR should be at least" stop (auto/src/interfaces.f90's PVLSI)
    ! once that extra data is written. Safe to do after init1 above -
    ! init1 does not allocate anything npar-sized itself.
    ap%npar = max(ap%npar, npar_found)

    call allocate_icp(ap, settings%nicu, icu, icp)

    select case (settings%ips)
    case (IPS_ALGEBRAIC_SYSTEM)
       call autoaep(ap, icp, icu)
    case (IPS_EQUILIBRIUM)
       call autoeq(ap, icp, icu)
    case (IPS_PERIODIC_ORBIT)
       call autops(ap, icp, icu)
    case (IPS_MAP)
       call autods(ap, icp, icu)
    case (IPS_GENERAL_BVP)
       call autobvp(ap, icp, icu)
    case (IPS_GENERAL_BVP_WITH_FLOQUET_MULTIPLIERS)
       ! Mirrors upstream Auto-07p's own top-level dispatch exactly
       ! (auto/src/main.f90: "IF(IPS==2.OR.(IPS==7.AND.ABS(ISW)<=1))
       ! THEN CALL AUTOPS(...) ELSE CALL AUTOBVP(...)") - see
       ! bifpy_run's own identical branch above for the full
       ! explanation. Here, unlike bifpy_run, isw is a genuine
       ! caller-supplied value (a restart can use isw=2 - Auto-07p's
       ! own ISW_SPECIAL_POINT_LOCUS - to continue the *locus* of a
       ! special point in one more parameter), so both branches are
       ! reachable: ABS(isw)<=1 still goes through AUTOPS, matching
       ! ordinary Auto-07p behaviour; a genuine locus restart
       ! (ABS(isw)>1) goes through AUTOBVP, same as IPS_GENERAL_BVP's
       ! own restart already does.
       if (abs(isw) <= 1) then
          call autops(ap, icp, icu)
       else
          call autobvp(ap, icp, icu)
       end if
    case (IPS_TIME_INTEGRATION)
       call autoti(ap, icp, icu)
    case (IPS_HOMCONT)
       call setup_and_call_autoho(ap, icp, icu, settings, ifixed_count, ifixed_values, &
            ipsi_count, ipsi_values, irev_count, irev_values)
    case (IPS_OPTIMIZATION, IPS_OPTIMIZATION_OF_PERIODIC_SOLUTIONS)
       ! AUTOOP (auto/src/optimization.f90) already branches on AP%IPS
       ! itself (5 vs 15) internally - IPS=15 drives an entirely
       ! different, BVP-family extended system (AUTOBV, doubled state
       ! for the adjoint/costate variables) than IPS=5's own algebraic
       ! one (AUTOAE) - both reachable through this one call.
       call autoop(ap, icp, icu)
    case (IPS_PARABOLIC_WAVES, IPS_PARABOLIC_WAVE_TRAIN, IPS_PARABOLIC_TIME_EVOLUTION_PERIODIC, &
          IPS_PARABOLIC_TIME_EVOLUTION, IPS_PARABOLIC_STATIONARY_STATE)
       ! AUTOPE (auto/src/parabolic.f90) dispatches internally on
       ! settings%ips (already copied into ap%ips by build_autoparameters
       ! below) across all five of its own sub-modes - one call here
       ! covers all of them.
       call autope(ap, icp, icu)
    case default
       status = 1
       deallocate(icp)
       return
    end select

    deallocate(icp)
    status = 0

  end subroutine bifpy_restart

  ! Resolves icu_text against parnames (see resolve_icu's own docstring
  ! below) and returns the result via resolved_icu - exposed at the
  ! bind(c) boundary as its own entry point, separate from
  ! bifpy_run/bifpy_restart, so bifpy.auto._worker can obtain icu's own
  ! real, resolved 1-based PAR indices *before* calling bifpy_run/
  ! bifpy_restart. This is needed to build the numpy-array scatter
  ! columns an analytic-derivative callback's own return value is
  ! written into (see bifpy.auto._worker._make_func_trampoline's own
  ! icu_columns) - those trampolines are built, and must already know
  ! every icu entry's real integer index, before bifpy_run/bifpy_restart
  ! itself is ever called (bifpy_run's own internal resolve_icu call
  ! happens too late for that purpose - after the run has already
  ! started). Reuses Auto-07p's own real NAMEIDX (via resolve_icu/
  ! populate_ac_parnames, unmodified) rather than reimplementing name
  ! resolution in Python - see this module's own docstring section on
  ! the parnames/unames feature. Harmless to call again here even
  ! though bifpy_run/bifpy_restart will re-populate parnames themselves
  ! moments later - populate_ac_parnames simply deallocates and
  ! reallocates, with no state left over between calls.
  subroutine bifpy_resolve_icu(icu_text, nicu, parnames_count, parnames_indices, parnames_text, resolved_icu) &
       bind(c, name="bifpy_resolve_icu")
    integer(c_int), intent(in), value :: nicu
    character(c_char), intent(in) :: icu_text(13, nicu)
    integer(c_int), intent(in), value :: parnames_count
    integer(c_int), intent(in) :: parnames_indices(parnames_count)
    character(c_char), intent(in) :: parnames_text(13, parnames_count)
    integer(c_int), intent(out) :: resolved_icu(nicu)

    call populate_ac_parnames(parnames_count, parnames_indices, parnames_text)
    resolved_icu = resolve_icu(icu_text, nicu)
  end subroutine bifpy_resolve_icu

  ! Injects HomCont's own AUTO-constants (auto/src/homcont.f90's INHO
  ! normally reads these from a fort.12 file, which bifpy never
  ! writes) and calls AUTOHO, the real dispatch target for IPS_HOMCONT.
  !
  ! INHO's own no-file branch (homcont.f90:825-831) only proceeds
  ! without a fort.12 - rather than calling AUTOSTOP() outright - when
  ! auto_constants's NEWCFILE is true, in which case it simply uses
  ! whatever NUNSTAB/NSTAB/IEQUIB/ITWIST/ISTART are already set at
  ! module scope. INSTRHO (also in homcont.f90) is the same string-
  ! keyed setter Auto-07p's own C/Python front ends use to populate
  ! that module state from a "new-style" constants file - called here
  ! directly instead, once per HomCont setting, translating each
  ! integer field of settings into the string INSTRHO itself expects.
  ! ifixed/ipsi are HomCont's own IFIXED/IPSI AUTO-constants (see the
  ! manual's HomCont chapter): IFIXED names extra defining conditions
  ! (auto/src/homcont.f90's own PSIHO test functions) to hold fixed
  ! during a continuation - e.g. IFIXED=[15] fixes psi_15=0, matching a
  ! real demo's own codimension-2 point; IPSI activates the
  ! corresponding test functions for monitoring/detection without
  ! fixing them. Both are lists of test-function indices, of whatever
  ! length the caller provides (ifixed_count/ipsi_count, 0 for
  ! "none", the default) - unlike the five scalar HomCont settings
  ! above, INSTRHO needs a single, whitespace-separated VALSTR holding
  ! every value at once for these two keys (its own IFIXED/IPSI cases
  ! do one list-directed READ across the whole string), built here
  ! from the flat integer arrays bifpy_run/bifpy_restart pass through.
  ! irev is different in kind: one entry per state variable (not a
  ! list of test-function indices), each 0 or nonzero, giving the
  ! model's own reversor symmetry's parity for that component -
  ! INSTRHO's own IREV case (auto/src/homcont.f90) both stores it and
  ! sets AP%NREV to 1, enabling HomCont's own reversible-system
  ! boundary conditions; irev_count=0 (the default, no IREV at all)
  ! leaves NREV at its own default of 0, ordinary HomCont.
  subroutine setup_and_call_autoho(ap, icp, icu, settings, ifixed_count, ifixed_values, &
       ipsi_count, ipsi_values, irev_count, irev_values)
    type(autoparameters), intent(inout) :: ap
    integer, intent(inout) :: icp(:)
    integer, intent(in) :: icu(:)
    type(bifpy_settings), intent(in) :: settings
    integer(c_int), intent(in) :: ifixed_count
    integer(c_int), intent(in) :: ifixed_values(ifixed_count)
    integer(c_int), intent(in) :: ipsi_count
    integer(c_int), intent(in) :: ipsi_values(ipsi_count)
    integer(c_int), intent(in) :: irev_count
    integer(c_int), intent(in) :: irev_values(irev_count)

    character(len=32) :: value_string
    character(len=512) :: list_string
    integer :: ierr, i, pos

    newcfile = .true.

    write(value_string, '(I0)') settings%nunstab
    call instrho('NUNSTAB', trim(value_string), 1, ierr)
    write(value_string, '(I0)') settings%nstab
    call instrho('NSTAB', trim(value_string), 1, ierr)
    write(value_string, '(I0)') settings%iequib
    call instrho('IEQUIB', trim(value_string), 1, ierr)
    write(value_string, '(I0)') settings%itwist
    call instrho('ITWIST', trim(value_string), 1, ierr)
    write(value_string, '(I0)') settings%istart
    call instrho('ISTART', trim(value_string), 1, ierr)

    if (ifixed_count > 0) then
       list_string = ''
       pos = 1
       do i = 1, ifixed_count
          write(value_string, '(I0)') ifixed_values(i)
          list_string(pos:) = trim(value_string) // ' '
          pos = pos + len_trim(value_string) + 1
       end do
       call instrho('IFIXED', trim(list_string), ifixed_count, ierr)
    end if

    if (ipsi_count > 0) then
       list_string = ''
       pos = 1
       do i = 1, ipsi_count
          write(value_string, '(I0)') ipsi_values(i)
          list_string(pos:) = trim(value_string) // ' '
          pos = pos + len_trim(value_string) + 1
       end do
       call instrho('IPSI', trim(list_string), ipsi_count, ierr)
    end if

    if (irev_count > 0) then
       list_string = ''
       pos = 1
       do i = 1, irev_count
          write(value_string, '(I0)') irev_values(i)
          list_string(pos:) = trim(value_string) // ' '
          pos = pos + len_trim(value_string) + 1
       end do
       call instrho('IREV', trim(list_string), irev_count, ierr)
    end if

    call autoho(ap, icp, icu)
  end subroutine setup_and_call_autoho

  ! Builds the AUTOPARAMETERS value shared by bifpy_run and
  ! bifpy_restart, differing only in irs and isw (0 and 1 - Auto-07p's
  ! own "no restart" values - for bifpy_run; the caller's chosen
  ! restart label and ISW mode for bifpy_restart).
  function build_autoparameters(settings, icu, irs, isw) result(ap)
    type(bifpy_settings), intent(in) :: settings
    integer(c_int), intent(in) :: icu(settings%nicu)
    integer, intent(in) :: irs, isw
    type(autoparameters) :: ap

    ap%ndim = settings%ndim
    ap%ips = settings%ips
    ap%irs = irs
    ap%ilp = settings%ilp
    ap%ntst = settings%ntst
    ap%ncol = settings%ncol
    ap%iad = settings%iad
    ap%iads = settings%iads
    ap%isp = settings%isp
    ap%isw = isw
    ap%iplt = settings%iplt
    ap%nbc = settings%nbc
    ap%nint = settings%nint
    ap%nmx = settings%nmx
    ap%nuzr = 0
    ap%npr = settings%npr
    ap%mxbf = settings%mxbf
    ap%iis = settings%iis
    ap%iid = settings%iid
    ap%itmx = settings%itmx
    ap%itnw = settings%itnw
    ap%nwtn = settings%nwtn
    ap%jac = settings%jac
    ap%npar = max(maxval(abs(icu)), settings%npar)
    ! Every floor below conforms exactly to the manual's own
    ! "Restrictions on the Use of PAR" section (doc/auto.tex:5850,
    ! upstream repository: https://github.com/auto-07p/auto-07p) - the
    ! one place Auto-07p documents which PAR indices a given problem
    ! type reserves for its own internal use, so a model's own
    ! parameters never collide with them. A real Auto-07p user is
    ! expected to have read that section and to declare NPAR big
    ! enough themselves in their own c.* constants file; bifpy's own
    ! Python API only asks a caller for the model's own real parameter
    ! count (npar=), so bifpy_capi.f90 takes over, silently, the
    ! responsibility the manual otherwise assigns to a human.
    !
    ! IPS_MAP's own reservation (the manual's "IPS=-1,1,2,7" entry:
    ! "AUTO reserves PAR(11) to store the period...") needs no floor
    ! here at all: Auto-07p's own INIT2 (auto/src/support.f90,
    ! vendored, unmodified) already widens AP%NPAR to at least 11 for
    ! this exact IPS value (IF(ABS(IPS)==1.OR.IPS==2.OR.IPS>=7)) before
    ! PAR is ever allocated (INIT2 runs before ALLOCATE(PAR(...)) in
    ! both auto/src/ae.f90 and auto/src/bvp.f90) - setting it again
    ! here would only duplicate what INIT2 already guarantees, for the
    ! same reason equilibria (IPS=1), periodic orbits (IPS=2) and
    ! general BVP with Floquet multipliers (IPS=7) - the other three
    ! IPS values this same manual entry covers - need no floor here
    ! either.
    ! IPS_TIME_INTEGRATION: the manual's own "IPS=-2" entry reserves
    ! only PAR(14) ("The integration time is stored in PAR(14)"). IPS=-2
    ! satisfies none of INIT2's own three conditions, so INIT2 provides
    ! no coverage here at all - without this floor, AUTOTI's own
    ! unconditional ICP(1)=14 write (auto/src/timeint.f90) would run
    ! past the end of the PAR array.
    if (settings%ips == IPS_TIME_INTEGRATION) ap%npar = max(ap%npar, 14)
    ! IPS_HOMCONT: the manual's own "IPS=9" entry reserves PAR(10) (the
    ! adjoint variational equations), PAR(11) through PAR(11+NDIM-1)
    ! for a homoclinic orbit's own equilibrium or PAR(11) through
    ! PAR(11+2*NDIM-1) for a heteroclinic orbit's own two equilibria,
    ! PAR(20) and higher for branch-switching time intervals/gap
    ! sizes, and PAR(21) through PAR(36) for test function values.
    ! IPS=9 does satisfy INIT2's own IPS>=7 condition, so INIT2 alone
    ! floors NPAR to 11 regardless - but that covers only the first of
    ! these five reserved ranges, so bifpy must still widen NPAR
    ! itself to the manual's own full documented maximum (PAR(36), or
    ! PAR(10+2*NDIM) for a large enough NDIM) to avoid an out-of-bounds
    ! write into whichever of the other four ranges a given HomCont run
    ! actually uses.
    if (settings%ips == IPS_HOMCONT) ap%npar = max(ap%npar, 36, 10 + 2 * settings%ndim)
    ! IPS_OPTIMIZATION: the manual's own "IPS=5" entry reserves only
    ! PAR(10) ("The value of the objective functional is stored in
    ! PAR(10)"). IPS=5 satisfies none of INIT2's own three conditions,
    ! so INIT2 provides no coverage here either - without this floor,
    ! AUTOOP's own unconditional ICP(1)=10 write
    ! (auto/src/optimization.f90) would run past the end of the array.
    if (settings%ips == IPS_OPTIMIZATION) ap%npar = max(ap%npar, 10)
    ! IPS_OPTIMIZATION_OF_PERIODIC_SOLUTIONS: the manual's own "IPS=15"
    ! entry reserves PAR(10) (the objective functional), PAR(11) (the
    ! period), PAR(12) (the norm of the adjoint variables), PAR(14)/
    ! PAR(15) (internal optimality variables), and PAR(21-29)/PAR(31)
    ! (monitoring the optimality functionals of the problem parameters
    ! and the period) - "only PAR(1-9) should be used for problem
    ! parameters". IPS=15 does satisfy INIT2's own IPS>=7 condition, so
    ! INIT2 alone floors NPAR to 11 regardless - but that covers only
    ! three of these six reserved slots/ranges, so bifpy must still
    ! widen NPAR itself to the manual's own full documented maximum,
    ! PAR(31).
    if (settings%ips == IPS_OPTIMIZATION_OF_PERIODIC_SOLUTIONS) ap%npar = max(ap%npar, 31)
    ! IPS_PARABOLIC_WAVES/WAVE_TRAIN/TIME_EVOLUTION(_PERIODIC)/
    ! STATIONARY_STATE (IPS=11,12,14,16,17): the manual's own entries
    ! for each of these five reserve PAR(10) (wave speed, IPS=11/12),
    ! PAR(11) (period), PAR(12) (previous time step, IPS=14/16),
    ! PAR(14) (current time, IPS=14/16), and PAR(15) through
    ! PAR(14+NDIM) (one diffusion coefficient per state variable, every
    ! one of the five). All five IPS values satisfy INIT2's own
    ! IPS>=7 condition, so INIT2 alone floors NPAR to 11 regardless -
    ! but the diffusion range alone already exceeds that for any
    ! NDIM>=1, so bifpy must still widen NPAR itself to the manual's
    ! own full documented maximum, PAR(14+NDIM). Uses settings%ndim,
    ! not AP%NDIM, deliberately: this runs before AUTOPE doubles
    ! AP%NDIM internally to build the extended (u, du/dxi)
    ! travelling-wave state, so settings%ndim here is still the
    ! model's own true, undoubled dimension - the same one FNWS's own
    ! local "NDM=AP%NDM/2" recovers before indexing PAR.
    if (settings%ips == IPS_PARABOLIC_WAVES .or. settings%ips == IPS_PARABOLIC_WAVE_TRAIN .or. &
        settings%ips == IPS_PARABOLIC_TIME_EVOLUTION_PERIODIC .or. &
        settings%ips == IPS_PARABOLIC_TIME_EVOLUTION .or. &
        settings%ips == IPS_PARABOLIC_STATIONARY_STATE) then
       ap%npar = max(ap%npar, 14 + settings%ndim)
    end if
    ap%nrev = 0
    ap%ibr = settings%ibr
    ap%lab = settings%lab
    ap%nicp = settings%nicu
    ap%ntest = 2

    ap%ndm = ap%ndim
    ap%npari = 0
    ap%itp = 0
    ap%itpst = 0
    ap%nfpr = 1
    ap%ntot = 0
    ap%nins = 0

    ap%ds = settings%ds
    ap%dsmin = abs(settings%dsmin)
    ap%dsmax = abs(settings%dsmax)
    ap%rds = settings%ds
    ap%rl0 = settings%rl0
    ap%rl1 = settings%rl1
    ap%a0 = settings%a0
    ap%a1 = settings%a1

    ap%epsl = settings%epsl
    ap%epsu = settings%epsu
    ap%epss = settings%epss
    ap%det = 0.d0
    ap%fldf = 0.d0
    ap%hbff = 0.d0
    ap%biff = 0.d0
    ap%spbf = 0.d0
  end function build_autoparameters

  ! Allocates and fills icp, the padded-with-zeros working array
  ! AUTOAEP/AUTOEQ/AUTOPS themselves need (bigger than icu itself -
  ! Auto-07p's own drivers use the extra room past nicp entries as
  ! scratch space), shared by bifpy_run and bifpy_restart.
  subroutine allocate_icp(ap, nicu, icu, icp)
    type(autoparameters), intent(in) :: ap
    integer, intent(in) :: nicu
    integer(c_int), intent(in) :: icu(nicu)
    integer, allocatable, intent(out) :: icp(:)
    integer :: nnicp

    ! Exactly Auto-07p's own AUTOI (upstream src/main.f90's own
    ! NNICP=MAX(5*(NBC+NINT-NDIM+1)+NDIM+NINT+3,5*SIZE(ICU)+NDIM+3)) -
    ! not a bifpy-specific formula. AP%NBC/NINT/NDIM here are this
    ! run's own pre-restart values, the same ones AUTOI itself would
    ! use at this same point (any locus-continuation extension, e.g.
    ! INITPS/INITBVP, only runs later, inside AUTOPS/AUTOBV, after this
    ! array is already allocated - identically true of real Auto-07p's
    ! own AUTOI).
    nnicp = max(5*(ap%nbc + ap%nint - ap%ndim + 1) + ap%ndim + ap%nint + 3, &
                5*nicu + ap%ndim + 3)
    allocate(icp(nnicp))
    icp(:nicu) = icu(:)
    icp(nicu+1:) = 0
  end subroutine allocate_icp

  ! Converts one fixed-width, 13-individual-c_char entry (the shape
  ! every name/index argument below arrives in - see this module's own
  ! docstring section on the parnames/unames feature for why: a
  ! CHARACTER(LEN=13) dummy argument is not itself guaranteed
  ! C-interoperable, but an array of 13 separate, individually
  ! C-interoperable length-1 c_char elements is - the same convention
  ! populate_ac_stop's own existing code (and getp_c, auto/src/user_c.f90,
  ! for its own 3-character code) already uses) into a real Fortran
  ! CHARACTER(13) value nameidx/direct assignment can use directly.
  ! Space-padding (not NUL-padding) is required on the Python side that
  ! builds these buffers - Fortran's own CHARACTER comparisons and
  ! assignments are always blank-padded, matching NAMEIDX's own
  ! TRIM/exact-match semantics against parnames/unames.
  function char13(buf) result(text)
    character(c_char), intent(in) :: buf(13)
    character(len=13) :: text
    integer :: k

    do k = 1, 13
       text(k:k) = buf(k)
    end do
  end function char13

  ! Resolves every entry of icu_text (bifpy_run/bifpy_restart's own
  ! textual icu argument - see this module's own docstring section on
  ! the parnames/unames feature) against AUTO_CONSTANTS::parnames via
  ! Auto-07p's own real NAMEIDX (auto/src/support.f90) - the same
  ! function INIT3 already calls, unmodified, for every UZR/UZSTOP/THL
  ! entry today, just reused here directly rather than reimplemented,
  ! so a name resolves with exactly Auto-07p's own real semantics
  ! (including its own leading "-" sign convention and "PERIOD"
  ! fallback) with no separate bifpy-side implementation of that logic
  ! to keep in sync. parnames must already be populated (see
  ! populate_ac_parnames) before this is called.
  function resolve_icu(icu_text, nicu) result(icu)
    integer, intent(in) :: nicu
    character(c_char), intent(in) :: icu_text(13, nicu)
    integer :: icu(nicu)
    integer :: i

    do i = 1, nicu
       icu(i) = nameidx(char13(icu_text(:, i)), parnames)
    end do
  end function resolve_icu

  ! Populates AUTO_CONSTANTS::parnames/unames - Auto-07p's own name
  ! tables for parameters/state variables respectively (real Auto-07p's
  ! own c.* files set these via their own top-level "parnames = {...}"/
  ! "unames = {...}" dict syntax - see the manual's "Parameter Names"
  ! section). Every other AUTO-constant that can reference a parameter
  ! or state variable by name (icu, and UZR/UZSTOP/THL/THU's own
  ! indices) resolves against these same two tables, via Auto-07p's own
  ! real NAMEIDX (auto/src/support.f90) - never a separate bifpy-side
  ! name-resolution implementation. Must be called before
  ! populate_ac_icu/resolve_icu and before build_autoparameters
  ! dispatches to a driver that calls INIT3 (which resolves
  ! UZR/UZSTOP/THL/THU itself, deep inside the vendored call chain -
  ! see populate_ac_uzr's own docstring).
  subroutine populate_ac_parnames(parnames_count, parnames_indices, parnames_text)
    integer(c_int), intent(in) :: parnames_count
    integer(c_int), intent(in) :: parnames_indices(parnames_count)
    character(c_char), intent(in) :: parnames_text(13, parnames_count)
    integer :: i

    if (allocated(parnames)) deallocate(parnames)
    allocate(parnames(parnames_count))
    do i = 1, parnames_count
       parnames(i)%index = parnames_indices(i)
       parnames(i)%str = char13(parnames_text(:, i))
    end do
  end subroutine populate_ac_parnames

  subroutine populate_ac_unames(unames_count, unames_indices, unames_text)
    integer(c_int), intent(in) :: unames_count
    integer(c_int), intent(in) :: unames_indices(unames_count)
    character(c_char), intent(in) :: unames_text(13, unames_count)
    integer :: i

    if (allocated(unames)) deallocate(unames)
    allocate(unames(unames_count))
    do i = 1, unames_count
       unames(i)%index = unames_indices(i)
       unames(i)%str = char13(unames_text(:, i))
    end do
  end subroutine populate_ac_unames

  ! Populates AUTO_CONSTANTS::ICU, the *textual* form of the
  ! continuation parameter list some of Auto-07p's own reporting code
  ! (STHD, which writes the run's header to fort.7) reads directly
  ! rather than going through the resolved integer icu array
  ! bifpy_run/bifpy_restart build via resolve_icu above - see
  ! bifpy_run's own original comment on this (now shared, since both
  ! subroutines need it identically). icu_text is stored exactly as
  ! given (a name or a formatted number, whichever the caller supplied)
  ! - not reformatted - matching what a real Auto-07p c.* file's own
  ! ICP entry would look like verbatim, name or number.
  subroutine populate_ac_icu(nicu, icu_text)
    integer, intent(in) :: nicu
    character(c_char), intent(in) :: icu_text(13, nicu)
    integer :: i

    allocate(ac_icu(nicu))
    do i = 1, nicu
       ac_icu(i) = char13(icu_text(:, i))
    end do
  end subroutine populate_ac_icu

  ! Populates AUTO_CONSTANTS::IVUZR - the manual's own UZR AUTO-
  ! constant (see the manual's "Description of AUTO-Constants",
  ! section "UZR"): "the setting of parameter values at which labeled
  ! plotting and restart information is to be written... [and]
  ! optionally... the computation to terminate". uzr_indices/uzr_values
  ! are a flattened (index, target value) pair list - the caller
  ! (bifpy.auto._worker) flattens a Python dict of {parameter_index:
  ! value_or_list_of_values} into this shape itself, one entry per
  ! value regardless of how many parameters or values-per-parameter
  ! were in the original dict, since AUTO_CONSTANTS::INIT3
  ! (auto/src/support.f90) flattens IVUZR into its own internal IUZ/VUZ
  ! arrays the exact same way regardless of how they were grouped here
  ! - grouping would add complexity for no behavioural difference.
  !
  ! A uzr_indices(i) entry whose own text starts with "-" means "stop
  ! the run here" (the manual's own "preceded by a minus sign"
  ! convention): NAMEIDX (auto/src/support.f90, called from INIT3, not
  ! here - see this module's own docstring section on the parnames/
  ! unames feature) parses a leading "-" in the index string itself and
  ! returns a correspondingly negative index, which INIT3 then copies
  ! unchanged into IUZ - bifpy.auto._worker writes that sign directly
  ! into the text passed here (rather than a separate IVUZSTOP entry -
  ! Auto-07p's own alternative, always-stop mechanism, not exposed
  ! separately here since a negative UZR index already covers
  ! stopping), whether the entry is a plain number or a name.
  subroutine populate_ac_uzr(uzr_count, uzr_indices_text, uzr_values)
    integer(c_int), intent(in) :: uzr_count
    character(c_char), intent(in) :: uzr_indices_text(13, uzr_count)
    real(c_double), intent(in) :: uzr_values(uzr_count)
    integer :: i

    if (allocated(ivuzr)) deallocate(ivuzr)
    allocate(ivuzr(uzr_count))
    do i = 1, uzr_count
       ivuzr(i)%index = char13(uzr_indices_text(:, i))
       allocate(ivuzr(i)%var(1))
       ivuzr(i)%var(1) = uzr_values(i)
    end do
  end subroutine populate_ac_uzr

  ! Populates AUTO_CONSTANTS::IVTHL - the manual's own THL AUTO-
  ! constant ("Description of AUTO-Constants", section "THL"): per-
  ! parameter weights for the pseudo-arclength stepsize metric (every
  ! entry defaults to 1.0; an entry here overrides just that one
  ! parameter's own weight - see the manual's own recommended
  ! THL={11: 0.0} for excluding a periodic orbit's own period from
  ! that metric). thl_indices/thl_values are a flattened (parameter
  ! index, weight) pair list, one entry per key in the caller's
  ! (bifpy.auto._worker's) own Python dict - unlike IVUZR's own %VAR
  ! (an array, since one UZR parameter can have several target
  ! values), IVTHL's %VAR is a single scalar (auto/src/auto_constants.f90's
  ! own INDEXVAR type, not INDEXMVAR), matching THL's own simpler
  ! one-weight-per-parameter semantics: auto/src/support.f90's INIT3
  ! reads THL(I) (I indexing an entry's *position* in ICP, not its own
  ! absolute parameter number) by scanning IVTHL for a matching ICP(I),
  ! one weight per match, no per-parameter list at all.
  subroutine populate_ac_thl(thl_count, thl_indices_text, thl_values)
    integer(c_int), intent(in) :: thl_count
    character(c_char), intent(in) :: thl_indices_text(13, thl_count)
    real(c_double), intent(in) :: thl_values(thl_count)
    integer :: i

    if (allocated(ivthl)) deallocate(ivthl)
    allocate(ivthl(thl_count))
    do i = 1, thl_count
       ivthl(i)%index = char13(thl_indices_text(:, i))
       ivthl(i)%var = thl_values(i)
    end do
  end subroutine populate_ac_thl

  ! Populates AUTO_CONSTANTS::IVTHU - the manual's own THU AUTO-
  ! constant ("Description of AUTO-Constants", section "THU"): the
  ! same per-entry weighting THL provides, but for state variables
  ! (indexed directly by their own absolute 1-based position, not by
  ! a position within ICP the way THL's own indices are - confirmed
  ! from INIT3's own "THU(NAMEIDX(IVTHU(I)%INDEX,unames))=IVTHU(I)%VAR",
  ! which writes directly at the named state index, unlike THL's own
  ! scan-for-a-matching-ICP-entry loop). thu_indices/thu_values follow
  ! the same flattened (index, weight) pair convention as THL's own
  ! populate_ac_thl above.
  subroutine populate_ac_thu(thu_count, thu_indices_text, thu_values)
    integer(c_int), intent(in) :: thu_count
    character(c_char), intent(in) :: thu_indices_text(13, thu_count)
    real(c_double), intent(in) :: thu_values(thu_count)
    integer :: i

    if (allocated(ivthu)) deallocate(ivthu)
    allocate(ivthu(thu_count))
    do i = 1, thu_count
       ivthu(i)%index = char13(thu_indices_text(:, i))
       ivthu(i)%var = thu_values(i)
    end do
  end subroutine populate_ac_thu

  ! Populates AUTO_CONSTANTS::STOPS - the manual's own STOP AUTO-
  ! constant (see the manual's "Diagram Limits" chapter, "STOP"
  ! section): a list of type-code-plus-count entries (e.g. "HB3") that
  ! stop the run as soon as the Nth special point of that kind is
  ! found. bifpy.auto._process._check_stop_entries validates every
  ! entry's own text on the Python side before this ever runs, so
  ! stop_indices/stop_values arrive here already as plain (ATYPES
  ! index, count) integer pairs, not raw strings - see
  ! bifpy.auto._capi.STOP_TYPE_INDICES's own docstring for why a
  ! string is never marshalled across this boundary at all, and
  ! bifpy.auto._worker._flatten_stop for how a "BP"/"LP" entry becomes
  ! two pairs, one per index.
  !
  ! atypes_mirror (module scope, above) is bifpy's own copy of
  ! support.f90's own private ATYPES(-9:14) PARAMETER array - not
  ! importable directly (support.f90 keeps it out of its own PUBLIC
  ! list), so duplicated here the same way this whole module already
  ! duplicates every other Auto-07p-internal constant it needs but
  ! cannot import (e.g. the IPS_* parameters above). Writing the
  ! trimmed type code immediately followed by the count, with no
  ! separator, into a fixed CHARACTER(13) slot reproduces exactly what
  ! a real Auto-07p c.* file itself writes into fort.2/c.* and what
  ! INITSTOPCNTS's own SCAN-then-list-directed-READ (support.f90)
  ! expects back - Fortran's own WRITE to a fixed-length CHARACTER
  ! variable left-justifies and blank-pads the remainder automatically,
  ! exactly matching that.
  subroutine populate_ac_stop(stop_count, stop_indices, stop_values)
    integer(c_int), intent(in) :: stop_count
    integer(c_int), intent(in) :: stop_indices(stop_count)
    integer(c_int), intent(in) :: stop_values(stop_count)
    integer :: i

    if (allocated(stops)) deallocate(stops)
    allocate(stops(stop_count))
    do i = 1, stop_count
       write(stops(i), '(A,I0)') trim(atypes_mirror(stop_indices(i))), stop_values(i)
    end do
  end subroutine populate_ac_stop

  ! Populates AUTO_CONSTANTS::SP - the manual's own SP AUTO-constant
  ! (see the manual's "Computation Constants" chapter, "SP" section): a
  ! list of type-code entries that, unlike STOP above, controls
  ! whether Auto-07p detects a given special-point type at all, not
  ! just when to stop once it does - support.f90's own CHECKSP checks
  ! this same SP array directly (INITSTOPCNTS also reads it, alongside
  ! STOPS, for the count-to-stop-at part SP and STOP share - see the
  ! manual's own "SP is for backwards compatibility but STOP is
  ! preferred" comment there for entries that only need the stopping
  ! behavior, not the detection override). Each entry is one of three
  ! forms, distinguished here by sp_values(i):
  !
  !   - a bare type code (e.g. "LP", forces detection on regardless of
  !     ILP/ISP's own default) - sp_values(i) is negative, a sentinel
  !     bifpy.auto._worker._flatten_sp uses for "no trailing count was
  !     given" (Auto-07p's own manual: "if [the number] is missing then
  !     the detection is turned on"), since a real trailing count is
  !     never negative.
  !   - a type code followed by 0 (e.g. "LP0", forces detection off).
  !   - a type code followed by a positive count (e.g. "HB3", forces
  !     detection on and stops at the Nth occurrence).
  !
  ! See populate_ac_stop's own docstring immediately above for why
  ! sp_indices holds ATYPES(-9:14) indices rather than raw strings, why
  ! a "BP"/"LP" entry expands into two (index, value) pairs, and why a
  ! fixed CHARACTER(13) slot can simply be WRITE-en into directly.
  subroutine populate_ac_sp(sp_count, sp_indices, sp_values)
    integer(c_int), intent(in) :: sp_count
    integer(c_int), intent(in) :: sp_indices(sp_count)
    integer(c_int), intent(in) :: sp_values(sp_count)
    integer :: i

    if (allocated(sp)) deallocate(sp)
    allocate(sp(sp_count))
    do i = 1, sp_count
       if (sp_values(i) < 0) then
          write(sp(i), '(A)') trim(atypes_mirror(sp_indices(i)))
       else
          write(sp(i), '(A,I0)') trim(atypes_mirror(sp_indices(i))), sp_values(i)
       end if
    end do
  end subroutine populate_ac_sp

  ! Populates AUTO_CONSTANTS::TY - the manual's own "TY" AUTO-constant
  ! (doc/auto.tex, section TY): "modifies the type from the restart
  ! solution". This alone only makes the raw string available to two
  ! separate downstream consumers, both needed together for a restart
  ! whose own native point type is not already Hopf (the r3b demo's
  ! own scenario - see init1's own docstring for the other half):
  !
  !   - init1 (this module) reads TY's own two-letter prefix ("HB") to
  !     override AP%ITP itself, mirroring upstream's own INIT1
  !     (src/main.f90) - "declaring a regular point to be a Hopf
  !     bifurcation point", the manual's own words.
  !   - auto/src/equilibrium.f90's FFHBX
  !     ("IF(LEN_TRIM(TY)>2) THEN; READ(TY(3:),'(I5)')I; PAR(11)=PAR(I)")
  !     reads TY's own optional trailing digits as a literal PAR(*)
  !     index, copying that PAR's own value into PAR(11) (the period
  !     slot) before Auto-07p's own Hopf-to-periodic-orbit branch
  !     switch builds its own starting guess - letting a caller pick
  !     which of several simultaneously near-zero eigenvalue pairs at
  !     one restart point to use (the manual's own worked example is
  !     exactly this: a genuine codimension-2 double-Hopf point in the
  !     r3b demo, whose own PVLS precomputes each candidate period
  !     into its own PAR slot).
  !
  ! has_ty is 0 when the caller supplied no ty at all - AUTO_CONSTANTS::TY
  ! is left at init_constants_module's own blank reset in that case
  ! (already the correct "no override" default for both consumers
  ! above), rather than risking a ctypes buffer whose own padding
  ! bytes are not guaranteed blank when unused.
  subroutine populate_ac_ty(has_ty, ty_text)
    integer(c_int), intent(in) :: has_ty
    character(c_char), intent(in) :: ty_text(13)

    if (has_ty /= 0) then
       ty = char13(ty_text)
    end if
  end subroutine populate_ac_ty

  ! Allocates and initializes the AUTO_CONSTANTS module state that
  ! Auto-07p's internals expect to already be set up, mirroring what
  ! Auto-07p's own front end (PROGRAM AUTO's internal INIT subroutine)
  ! does when reading a fresh (non-restart) constants file. Everything
  ! here is set to "none of these are in use" by default - ty's own
  ! blank reset is the one exception a caller can then turn back on,
  ! via populate_ac_ty, called separately for bifpy_restart only (see
  ! that subroutine's own docstring); bifpy does not use any of
  ! Auto-07p's own restart-file features (efile/sfile/svfile/datfile)
  ! at all.
  subroutine init_constants_module
    if (allocated(ac_icu)) deallocate(ac_icu)
    if (allocated(ivuzr)) deallocate(ivuzr)
    if (allocated(ivuzstop)) deallocate(ivuzstop)
    if (allocated(ivthu)) deallocate(ivthu)
    if (allocated(parnames)) deallocate(parnames)
    if (allocated(unames)) deallocate(unames)
    if (allocated(sp)) deallocate(sp)
    if (allocated(stops)) deallocate(stops)
    if (allocated(uvals)) deallocate(uvals)
    if (allocated(parvals)) deallocate(parvals)
    allocate(ivuzr(0), ivuzstop(0), ivthu(0), parnames(0), unames(0), sp(0))
    allocate(stops(0), uvals(0), parvals(0))
    if (allocated(ivthl)) deallocate(ivthl)
    ty = ''
    efile = ''
    sfile = ''
    svfile = ''
    datfile = ''
  end subroutine init_constants_module

  ! Some of Auto-07p's own routines read settings directly from
  ! AUTO_CONSTANTS's plain module-level scalars (e.g. NDIM, IPS)
  ! rather than from the AUTOPARAMETERS value being passed around
  ! (AP%NDIM, AP%IPS, ...) - both exist because Auto-07p's own front
  ! end (PROGRAM AUTO) always sets the module-level scalars first,
  ! while reading a constants file, and only copies them into an
  ! AUTOPARAMETERS value afterwards, so both are normally always in
  ! sync. bifpy instead builds an AUTOPARAMETERS value directly and
  ! never touches the module-level scalars at all - without this
  ! subroutine keeping them in sync with ap, they would stay at their
  ! default of 0 instead of the actual problem being run, for every
  ! field STHD (auto/src/io.f90) and WRTBV8 (auto/src/bvp.f90) read
  ! this way - for example, fort.8's own header line (written by
  ! WRTBV8) reads NDIM and IPS directly from these module-level
  ! scalars.
  subroutine sync_constants_scalars(ap)
    type(autoparameters), intent(in) :: ap

    ndim = ap%ndim
    ips = ap%ips
    irs = ap%irs
    ilp = ap%ilp
    ntst = ap%ntst
    ncol = ap%ncol
    iad = ap%iad
    isp = ap%isp
    isw = ap%isw
    iplt = ap%iplt
    nbc = ap%nbc
    nint = ap%nint
    nmx = ap%nmx
    rl0 = ap%rl0
    rl1 = ap%rl1
    a0 = ap%a0
    a1 = ap%a1
    npr = ap%npr
    mxbf = ap%mxbf
    iis = ap%iis
    iid = ap%iid
    itmx = ap%itmx
    itnw = ap%itnw
    nwtn = ap%nwtn
    jac = ap%jac
    epsl = ap%epsl
    epsu = ap%epsu
    epss = ap%epss
    ds = ap%ds
    dsmin = ap%dsmin
    dsmax = ap%dsmax
    iads = ap%iads
    npar = ap%npar
    ibr = ap%ibr
    lab = ap%lab
  end subroutine sync_constants_scalars

  ! Mirrors Auto-07p's own front end's internal INIT1 subroutine
  ! (redefinition of constants after reading them, before dispatching
  ! to a problem-type driver). See PROGRAM AUTO in upstream's
  ! src/main.f90 (bin/auto.f90 here) for the original this is based on.
  subroutine init1(ap)
    double precision, parameter :: hmach = 1.0d-7
    type(autoparameters), intent(inout) :: ap
    double precision :: ds, dsmin, fc
    integer :: i

    ds = ap%ds
    dsmin = ap%dsmin

    if (ds == 0.d0) ds = 0.1d0
    if (dsmin == 0.d0) dsmin = 1.0d-4 * abs(ds)
    fc = 1.d0 + hmach
    ap%ds = fc * ds
    ap%dsmin = dsmin / fc
    ap%dsmax = fc * ap%dsmax
    ap%npari = 0
    if (.not. allocated(ivthl)) allocate(ivthl(0))

    ! Translate TY constant to typecode in AP%ITP - mirrors upstream's
    ! own INIT1 (src/main.f90) exactly. This is the other half of the
    ! manual's own "TY" AUTO-constant (see populate_ac_ty's own
    ! docstring for the rest): TY='HB' (or 'HB<n>') declares the
    ! restart point to *be* a Hopf-bifurcation-type point regardless
    ! of what it was natively labeled as (for example, a plain UZ
    ! point that also happens to sit exactly on a Hopf crossing - the
    ! r3b demo's own restart scenario). Without this, FINDLB's own
    ! "IF(AP%ITP==0)AP%ITP=ITP" (auto/src/io.f90) would leave AP%ITP at
    ! the point's own native type instead, and FFHBX's own
    ! "IF(AP%ITP==3)" gate (equilibrium.f90) would never even run -
    ! this must happen before FINDLB, not after, so that FINDLB's own
    ! zero-check sees AP%ITP already set and leaves it alone.
    if (len_trim(ty) >= 2) then
       do i = -9, 9
          if (lbtype(i) == ty(1:2)) then
             ap%itp = i
             exit
          end if
       end do
       if (ty(1:2) == 'GH') ap%itp = -32
       if (.not. (ap%ips <= 1 .or. ap%ips == 5 .or. ap%ips == 11)) then
          if (ap%itp == 1) then
             ap%itp = 6
          else if (ap%itp == 2) then
             ap%itp = 5
          end if
       end if
    end if
  end subroutine init1

end module bifpy_capi
