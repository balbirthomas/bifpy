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
  use support, only: autostop

  implicit none
  private
  public :: bifpy_settings, bifpy_run, bifpy_restart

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

  type, bind(c) :: bifpy_settings
     integer(c_int) :: ips       ! which kind of problem this is - one of the IPS_* parameters above
     integer(c_int) :: ndim      ! number of state variables
     integer(c_int) :: nicu      ! number of entries in icu (below)
     integer(c_int) :: npar      ! number of problem parameters
     integer(c_int) :: nbc       ! number of boundary conditions (periodic orbits and general BVPs only; 0 otherwise)
     integer(c_int) :: nint      ! number of integral constraints (periodic orbits and general BVPs only; 0 otherwise)
     integer(c_int) :: nmx       ! max number of continuation steps
     integer(c_int) :: ntst      ! number of mesh intervals (periodic orbits and general BVPs only)
     integer(c_int) :: ncol      ! collocation points per mesh interval, 2-7 (periodic orbits and general BVPs only)
     integer(c_int) :: iad       ! mesh adaption frequency, 0: fixed mesh (periodic orbits and general BVPs only)
     integer(c_int) :: ilp       ! detect folds (limit points)? 1/0
     integer(c_int) :: isp       ! detect special points (branch points...)? 0,1,2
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
     integer(c_int) :: istart    ! HomCont only: how to start the continuation - 2: an explicit orbit guess is supplied via stpnt (the only mode bifpy has been tested against); see the manual's HomCont chapter for others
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
  ! see the CONVENTION comment atop bifpy._capi's reserved-index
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
  ! and bifpy._worker for how stpnt's "t" argument sweeps across one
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
  ! working directory by the caller - see bifpy._process.run_continuation's
  ! own docstring) before dispatching to the driver below. This is
  ! Auto-07p's own "Starting Strategies" mechanism (ii) in the manual -
  ! reading a starting orbit's shape from a plain data file instead of
  ! computing it in stpnt - confirmed by reading STPNUB directly
  ! (auto/src/toolboxbv.f90): when DATFILE is set, it reads the file's
  ! own (T, U(1:NDIM)) rows, rescales T to [0,1] itself regardless of
  ! the file's own raw time units, and resamples onto Auto-07p's own
  ! mesh - stpnt is still called afterwards (for PAR values only; the
  ! state it computes is discarded) exactly the same way it always is,
  ! so no special no-op stpnt is ever needed. Confirmed to apply to
  ! IPS_GENERAL_BVP directly (STPNUB is its own STPNBV's cold-start
  ! path) and to IPS_HOMCONT (STPNHO, auto/src/homcont.f90, calls the
  ! same STPNBV for its own cold start) - no other problem type's own
  ! starting-point routine reads DATFILE at all (confirmed by grepping
  ! every driver directly), so use_dat is only meaningful for these two.
  subroutine bifpy_run(settings, icu, uzr_count, uzr_indices, uzr_values, &
       ifixed_count, ifixed_values, ipsi_count, ipsi_values, &
       thl_count, thl_indices, thl_values, thu_count, thu_indices, thu_values, status) &
       bind(c, name="bifpy_run")
    type(bifpy_settings), intent(in) :: settings
    integer(c_int), intent(in) :: icu(settings%nicu)
    integer(c_int), intent(in), value :: uzr_count
    integer(c_int), intent(in) :: uzr_indices(uzr_count)
    real(c_double), intent(in) :: uzr_values(uzr_count)
    integer(c_int), intent(in), value :: ifixed_count
    integer(c_int), intent(in) :: ifixed_values(ifixed_count)
    integer(c_int), intent(in), value :: ipsi_count
    integer(c_int), intent(in) :: ipsi_values(ipsi_count)
    integer(c_int), intent(in), value :: thl_count
    integer(c_int), intent(in) :: thl_indices(thl_count)
    real(c_double), intent(in) :: thl_values(thl_count)
    integer(c_int), intent(in), value :: thu_count
    integer(c_int), intent(in) :: thu_indices(thu_count)
    real(c_double), intent(in) :: thu_values(thu_count)
    integer(c_int), intent(out) :: status

    type(autoparameters) :: ap
    integer, allocatable :: icp(:)

    call init_constants_module
    if (settings%use_dat /= 0) datfile = 'bifpy.dat'
    call populate_ac_icu(icu)
    call populate_ac_uzr(uzr_count, uzr_indices, uzr_values)
    call populate_ac_thl(thl_count, thl_indices, thl_values)
    call populate_ac_thu(thu_count, thu_indices, thu_values)
    ap = build_autoparameters(settings, icu, irs=0, isw=1)
    ap%nuzr = uzr_count
    call init1(ap)
    call sync_constants_scalars(ap)
    call allocate_icp(ap, settings%nicu, icu, icp)

    ! This mirrors the relevant part of the SELECT CASE in AUTOI
    ! (bin/auto.f90) - only the three cases bifpy currently implements
    ! are here. bifpy._process validates settings["ips"] itself before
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
       ! Floquet-multiplier handling for IPS=7 (its own "IF(IPS/=7)"
       ! branches throughout) - confirmed by reading the source, and
       ! independently by cross-checking against the real installed
       ! Auto-07p (auto-07p Debian package), which reproduces this
       ! exact behaviour byte-for-byte. A previous local patch
       ! (auto/patches/toolboxbv.f90.patch, since reverted) added a
       ! new subroutine to AUTOBVP's own driver to compute these
       ! independently - unnecessary, since Auto-07p's own real
       ! dispatch never reaches AUTOBVP for this case at all; this
       ! call to AUTOPS is the correct fix, not a change to any
       ! vendored Auto-07p algorithm. See docs/TODO.md.
       call autops(ap, icp, icu)
    case (IPS_TIME_INTEGRATION)
       call autoti(ap, icp, icu)
    case (IPS_HOMCONT)
       call setup_and_call_autoho(ap, icp, icu, settings, ifixed_count, ifixed_values, &
            ipsi_count, ipsi_values)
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
  ! restart file format bifpy._parsing.write_restart_record writes -
  ! see that function's docstring for the format itself,
  ! reverse-engineered from WRTSP8 in auto/src/ae.f90) and
  ! IPS_PERIODIC_ORBIT (a different, unrelated restart file format,
  ! written by bifpy._parsing.write_periodic_orbit_restart_record,
  ! reverse-engineered from WRTBV8 in auto/src/bvp.f90 - see its own
  ! docstring for a periodic-orbit-specific wrinkle: Auto-07p forces
  ! a short "generating starting data" sub-run for a fresh restart at
  ! a plain, just-found special point, so tracing an actual locus of
  ! periodic-orbit special points needs bifpy._process.restart_continuation
  ! called twice - once from the original point, then again from that
  ! first call's own labeled output point - not once, unlike the
  ! other two problem types). Auto-07p's own STPNT is never called for
  ! a restart of any of these three - the starting point is read back
  ! from the restart file instead - so bifpy._worker.restart does not
  ! wire one up.
  !
  ! irs is the label to restart from; the caller (bifpy._process.restart_continuation)
  ! is responsible for having already written a restart file (named
  ! fort.3 in the current working directory) containing a record for
  ! that exact label, via bifpy._parsing.write_restart_record or
  ! write_periodic_orbit_restart_record as appropriate.
  !
  ! Fails via Auto-07p's own AUTOSTOP() (see bifpy_run's docstring for
  ! what that means for bifpy's subprocess-per-run design) if no
  ! record for label irs is found in fort.3.
  subroutine bifpy_restart(settings, icu, irs, isw, uzr_count, uzr_indices, uzr_values, &
       ifixed_count, ifixed_values, ipsi_count, ipsi_values, &
       thl_count, thl_indices, thl_values, thu_count, thu_indices, thu_values, status) &
       bind(c, name="bifpy_restart")
    type(bifpy_settings), intent(in) :: settings
    integer(c_int), intent(in) :: icu(settings%nicu)
    integer(c_int), intent(in), value :: irs
    integer(c_int), intent(in), value :: isw
    integer(c_int), intent(in), value :: uzr_count
    integer(c_int), intent(in) :: uzr_indices(uzr_count)
    real(c_double), intent(in) :: uzr_values(uzr_count)
    integer(c_int), intent(in), value :: ifixed_count
    integer(c_int), intent(in) :: ifixed_values(ifixed_count)
    integer(c_int), intent(in), value :: ipsi_count
    integer(c_int), intent(in) :: ipsi_values(ipsi_count)
    integer(c_int), intent(in), value :: thl_count
    integer(c_int), intent(in) :: thl_indices(thl_count)
    real(c_double), intent(in) :: thl_values(thl_count)
    integer(c_int), intent(in), value :: thu_count
    integer(c_int), intent(in) :: thu_indices(thu_count)
    real(c_double), intent(in) :: thu_values(thu_count)
    integer(c_int), intent(out) :: status

    type(autoparameters) :: ap
    integer, allocatable :: icp(:)
    integer :: irs_found, nfpr_found, npar_found
    logical :: found

    call init_constants_module
    call populate_ac_icu(icu)
    call populate_ac_uzr(uzr_count, uzr_indices, uzr_values)
    call populate_ac_thl(thl_count, thl_indices, thl_values)
    call populate_ac_thu(thu_count, thu_indices, thu_values)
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
    if (.not. found) then
       write(6, '(A,I0,A)') &
            'bifpy_restart: no point labeled ', irs, ' was found in fort.3.'
       call autostop()
    end if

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
            ipsi_count, ipsi_values)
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
  ! every value at once for these two keys (confirmed by reading
  ! INSTRHO directly: its own IFIXED/IPSI cases do one list-directed
  ! READ across the whole string), built here from the flat integer
  ! arrays bifpy_run/bifpy_restart pass through.
  subroutine setup_and_call_autoho(ap, icp, icu, settings, ifixed_count, ifixed_values, &
       ipsi_count, ipsi_values)
    type(autoparameters), intent(inout) :: ap
    integer, intent(inout) :: icp(:)
    integer, intent(in) :: icu(:)
    type(bifpy_settings), intent(in) :: settings
    integer(c_int), intent(in) :: ifixed_count
    integer(c_int), intent(in) :: ifixed_values(ifixed_count)
    integer(c_int), intent(in) :: ipsi_count
    integer(c_int), intent(in) :: ipsi_values(ipsi_count)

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
    ap%npr = 0
    ap%mxbf = 10
    ap%iis = 3
    ap%iid = settings%iid
    ap%itmx = settings%itmx
    ap%itnw = settings%itnw
    ap%nwtn = settings%nwtn
    ap%jac = settings%jac
    ap%npar = max(maxval(abs(icu)), settings%npar)
    ! For maps, STPNDS (auto/src/maps.f90) always writes PAR(11) (a
    ! reserved slot counting how many times FUNC's map is composed
    ! with itself, defaulting to a single iteration), whether or not
    ! icu or settings%npar ever mention parameter 11 - unlike periodic
    ! orbits, where the caller is required to include 11 in icu
    ! themselves. The PAR array below is allocated to hold exactly
    ! ap%npar entries (auto/src/ae.f90's ALLOCATE(PAR(MAX(AP%NPAR,NPARX)))
    ! only pads further using NPARX, which bifpy's own reimplementation
    ! of Auto-07p's front end never initializes, so it is always 0
    ! here) - so, for maps only, ap%npar must be widened to at least
    ! 11 itself, or that write would run past the end of the array.
    if (settings%ips == IPS_MAP) ap%npar = max(ap%npar, 11)
    ! Same reasoning as the IPS_MAP case just above, for a different
    ! reserved slot: AUTOTI (auto/src/timeint.f90) unconditionally
    ! sets ICP(1)=14 itself, overwriting whatever icu the caller
    ! passed in - Auto-07p's own reserved "integration time" parameter
    ! for this problem type (see the manual's "Description of AUTO-
    ! Constants", PAR reservation table, IPS=-2's own entry) - so
    ! ap%npar must be widened to at least 14 regardless of what icu
    ! itself contains, the same out-of-bounds-write risk maps have.
    if (settings%ips == IPS_TIME_INTEGRATION) ap%npar = max(ap%npar, 14)
    ! Same reasoning again, but the reserved range is NDIM-dependent
    ! here rather than a fixed slot: HomCont (auto/src/homcont.f90)
    ! reserves PAR(11) for the truncated orbit's own length in time,
    ! and - confirmed by reading EIGHO's actual call site in STPNHO,
    ! CALL EIGHO(AP,1,RR,RI,VT,PAR(12),ICP,PAR,NDM) - PAR(12) through
    ! PAR(11+NDIM) for the equilibrium's own state coordinates
    ! (settings["iequib"]=0, an equilibrium fixed rather than itself
    ! continued, the only mode bifpy has been tested against, still
    ! needs these written by stpnt). ap%npar must be widened to at
    ! least 11+NDIM regardless of what icu/settings%npar contain, the
    ! same out-of-bounds-write risk maps/time-integration have.
    if (settings%ips == IPS_HOMCONT) ap%npar = max(ap%npar, 11 + settings%ndim)
    ! Same reasoning once more, back to a fixed slot: AUTOOP
    ! (auto/src/optimization.f90) unconditionally sets ICP(1)=10
    ! itself - Auto-07p's own reserved slot for the objective
    ! function's own value (see the manual's "Description of AUTO-
    ! Constants", PAR reservation table, IPS=5's own entry) - so
    ! ap%npar must be widened to at least 10 regardless of what
    ! icu/settings%npar contain, the same out-of-bounds-write risk
    ! maps/time-integration/HomCont have.
    if (settings%ips == IPS_OPTIMIZATION) ap%npar = max(ap%npar, 10)
    ! AUTOOP's own IPS=15 branch reserves a much larger, fixed range
    ! than IPS=5's own single PAR(10) slot - PAR(10) the objective
    ! functional's own value, PAR(11) the period, PAR(12) the norm of
    ! the adjoint variables, PAR(13)/PAR(14) internal optimality
    ! variables (confirmed directly: AUTOOP's own ICP(NFPR+1..+3)=
    ! [10,13,14] construction), and PAR(21-29)/PAR(31) to monitor the
    ! optimality functionals associated with up to 9 problem
    ! parameters and the period (see the manual's own "Description of
    ! AUTO-Constants" PAR reservation table, IPS=15's own entry - "only
    ! PAR(1-9) should be used for problem parameters"). ap%npar must be
    ! widened to at least 31 regardless of what icu/settings%npar
    ! contain, the same out-of-bounds-write risk every reserved-slot
    ! problem type above has.
    if (settings%ips == IPS_OPTIMIZATION_OF_PERIODIC_SOLUTIONS) ap%npar = max(ap%npar, 31)
    ! Different again: FNWS (auto/src/parabolic.f90), the equation
    ! generator for IPS_PARABOLIC_WAVES, reads PAR(10) (the travelling
    ! wave's own speed) and PAR(15) through PAR(14+NDIM) (one diffusion
    ! coefficient per state variable, confirmed directly from FNWS's
    ! own PAR(14+I) divisor terms) unconditionally - unlike every
    ! floor above, AUTOPE never forces any of these into icp itself
    ! (a model may leave the wave speed fixed rather than continuing
    ! it), but the PAR slots still have to exist for FNWS to safely
    ! read/write them regardless of whether they are ever free. Uses
    ! settings%ndim, not AP%NDIM, deliberately: this runs before
    ! AUTOPE doubles AP%NDIM internally to build the extended
    ! (u, du/dxi) travelling-wave state, so settings%ndim here is
    ! still the model's own true, undoubled dimension - the same one
    ! FNWS's own local "NDM=AP%NDM/2" recovers before indexing PAR.
    ! The same floor covers every other parabolic-PDE sub-mode too:
    ! FNSP/FNPE (auto/src/parabolic.f90) read PAR(11) (the spatial
    ! domain's own length) and the same PAR(15..14+NDIM) diffusion
    ! range unconditionally; FNPE additionally reads PAR(12) (the
    ! previous time step) and PAR(14) (the current time, via ICP(1),
    ! forced by AUTOPE itself for IPS=14/16 - Auto-07p's own reserved
    ! slot for a genuinely different purpose than
    ! IPS_TIME_INTEGRATION's own use of it, a real footgun worth
    ! knowing about if the two problem types were ever combined
    ! carelessly) - all comfortably below 14+NDIM for any NDIM>=1.
    if (settings%ips == IPS_PARABOLIC_WAVES .or. settings%ips == IPS_PARABOLIC_WAVE_TRAIN .or. &
        settings%ips == IPS_PARABOLIC_TIME_EVOLUTION_PERIODIC .or. &
        settings%ips == IPS_PARABOLIC_TIME_EVOLUTION .or. &
        settings%ips == IPS_PARABOLIC_STATIONARY_STATE) then
       ap%npar = max(ap%npar, 14 + settings%ndim)
    end if
    ap%nrev = 0
    ap%ibr = 0
    ap%lab = 0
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
    integer :: nnicp, extended_ndim, extended_nbc, extended_nint

    ! For bifpy_restart continuing a periodic-orbit-family locus,
    ! AP%NBC/NINT/NDIM here are still this run's *pre-restart* values
    ! - INITPS (auto/src/periodic.f90), which extends them for the
    ! larger augmented system such a continuation solves, only runs
    ! later, inside AUTOPS/AUTOBV, after this array is already
    ! allocated. The one extension actually exercised and confirmed
    ! (a fold of periodic orbits, INITPS's ITP==5 branch) sets
    ! NDIM=2*NDIM, NBC=NDIM (post-extension), NINT=3; other kinds of
    ! periodic-orbit-family restart this module does not implement yet
    ! (a branch point or torus bifurcation of periodic orbits) could
    ! need more. This array is small and cheap, so size it generously
    ! for that known case plus extra headroom, rather than requiring
    ! every future extended system's exact size to be re-derived here
    ! by hand - bifpy_run's own (never-extended) case is included too,
    ! via the plain max() below, so this is safe for both callers.
    extended_ndim = 2 * ap%ndim
    extended_nbc = extended_ndim
    extended_nint = 10
    ! General BVP's own branch-point-of-BVP locus continuation
    ! (auto/src/toolboxbv.f90's INITBVP, ITP==6 - Dercole's own BPCONT
    ! algorithm) needs far more headroom than the fold-locus case
    ! above: its own auto-appended ICP indices (ICP(NXP+I+2), ICP(2*NXP+
    ! NDIM+I+1), etc. - confirmed by reading INITBVP directly) can
    ! reach roughly 3-5x AP%NPAR for a *restart* of an already-once-
    ! extended locus (confirmed empirically: a small 2-state model
    ! needed AP%NPAR>=29 and crashed - SIGSEGV, an out-of-bounds ICP
    ! write, not an Auto-07p-reported error - with only the fold-
    ! locus-sized headroom above). AP%NPAR itself is already sized by
    ! the caller to fit whatever a given run's own auto-appended
    ! parameters need (Auto-07p's own AUTOSTOP reports the exact
    ! minimum required, same as every other reserved-parameter-range
    ! problem type in this module), so it is a reliable, already-
    ! available proxy for how large ICP might need to be too - unlike
    ! extended_ndim/extended_nbc/extended_nint above, which assume the
    ! much smaller fold-locus-style doubling.
    nnicp = max(5*(extended_nbc + extended_nint - extended_ndim + 1) + extended_ndim + extended_nint + 3, &
                5*(ap%nbc + ap%nint - ap%ndim + 1) + ap%ndim + ap%nint + 3, &
                5*nicu + ap%ndim + 3, &
                5*ap%npar + ap%ndim + 20)
    allocate(icp(nnicp))
    icp(:nicu) = icu(:)
    icp(nicu+1:) = 0
  end subroutine allocate_icp

  ! Populates AUTO_CONSTANTS::ICU, the *textual* form of the
  ! continuation parameter list some of Auto-07p's own reporting code
  ! (STHD, which writes the run's header to fort.7) reads directly
  ! rather than going through the plain integer icu argument
  ! bifpy_run/bifpy_restart take - see bifpy_run's own original
  ! comment on this (now shared, since both subroutines need it
  ! identically).
  subroutine populate_ac_icu(icu)
    integer(c_int), intent(in) :: icu(:)
    integer :: i

    allocate(ac_icu(size(icu)))
    do i = 1, size(icu)
       write(ac_icu(i), '(I0)') icu(i)
    end do
  end subroutine populate_ac_icu

  ! Populates AUTO_CONSTANTS::IVUZR - the manual's own UZR AUTO-
  ! constant (see the manual's "Description of AUTO-Constants",
  ! section "UZR"): "the setting of parameter values at which labeled
  ! plotting and restart information is to be written... [and]
  ! optionally... the computation to terminate". uzr_indices/uzr_values
  ! are a flattened (index, target value) pair list - the caller
  ! (bifpy._worker) flattens a Python dict of {parameter_index:
  ! value_or_list_of_values} into this shape itself, one entry per
  ! value regardless of how many parameters or values-per-parameter
  ! were in the original dict, since AUTO_CONSTANTS::INIT3
  ! (auto/src/support.f90) flattens IVUZR into its own internal IUZ/VUZ
  ! arrays the exact same way regardless of how they were grouped here
  ! - grouping would add complexity for no behavioural difference.
  !
  ! A negative uzr_indices(i) means "stop the run here" (the manual's
  ! own "preceded by a minus sign" convention) - confirmed by reading
  ! INIT3 and NAMEIDX (auto/src/support.f90) directly: NAMEIDX parses a
  ! leading "-" in the index string itself and returns a correspondingly
  ! negative index, which INIT3 then copies unchanged into IUZ, so
  ! writing the sign directly into the formatted index string here
  ! (rather than a separate IVUZSTOP entry - Auto-07p's own alternative,
  ! always-stop mechanism, not exposed separately here since a negative
  ! UZR index already covers stopping) is sufficient - no separate
  ! stop/no-stop flag is needed.
  subroutine populate_ac_uzr(uzr_count, uzr_indices, uzr_values)
    integer(c_int), intent(in) :: uzr_count
    integer(c_int), intent(in) :: uzr_indices(uzr_count)
    real(c_double), intent(in) :: uzr_values(uzr_count)
    integer :: i

    if (allocated(ivuzr)) deallocate(ivuzr)
    allocate(ivuzr(uzr_count))
    do i = 1, uzr_count
       write(ivuzr(i)%index, '(I0)') uzr_indices(i)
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
  ! (bifpy._worker's) own Python dict - unlike IVUZR's own %VAR
  ! (an array, since one UZR parameter can have several target
  ! values), IVTHL's %VAR is a single scalar (auto/src/auto_constants.f90's
  ! own INDEXVAR type, not INDEXMVAR), matching THL's own simpler
  ! one-weight-per-parameter semantics - confirmed directly from
  ! auto/src/support.f90's INIT3, which reads THL(I) (I indexing an
  ! entry's *position* in ICP, not its own absolute parameter number)
  ! by scanning IVTHL for a matching ICP(I), one weight per match, no
  ! per-parameter list at all.
  subroutine populate_ac_thl(thl_count, thl_indices, thl_values)
    integer(c_int), intent(in) :: thl_count
    integer(c_int), intent(in) :: thl_indices(thl_count)
    real(c_double), intent(in) :: thl_values(thl_count)
    integer :: i

    if (allocated(ivthl)) deallocate(ivthl)
    allocate(ivthl(thl_count))
    do i = 1, thl_count
       write(ivthl(i)%index, '(I0)') thl_indices(i)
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
  subroutine populate_ac_thu(thu_count, thu_indices, thu_values)
    integer(c_int), intent(in) :: thu_count
    integer(c_int), intent(in) :: thu_indices(thu_count)
    real(c_double), intent(in) :: thu_values(thu_count)
    integer :: i

    if (allocated(ivthu)) deallocate(ivthu)
    allocate(ivthu(thu_count))
    do i = 1, thu_count
       write(ivthu(i)%index, '(I0)') thu_indices(i)
       ivthu(i)%var = thu_values(i)
    end do
  end subroutine populate_ac_thu

  ! Allocates and initializes the AUTO_CONSTANTS module state that
  ! Auto-07p's internals expect to already be set up, mirroring what
  ! Auto-07p's own front end (PROGRAM AUTO's internal INIT subroutine)
  ! does when reading a fresh (non-restart) constants file. bifpy does
  ! not use any of Auto-07p's named-parameter or restart-file features
  ! yet, so everything here is set to "none of these are in use".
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
  ! never touches the module-level scalars at all - discovered by
  ! finding a real, if mostly cosmetic, bug: fort.8's header line
  ! (written by WRTBV8 in auto/src/bvp.f90) reads NDIM and IPS from
  ! these module-level scalars, which were silently left at their
  ! default of 0 rather than the actual problem being run. This
  ! subroutine keeps them in sync with ap, to avoid this whole class
  ! of bug for every field STHD (auto/src/io.f90) and WRTBV8 read
  ! this way, not just the one that happened to be noticed first.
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
  end subroutine init1

end module bifpy_capi
