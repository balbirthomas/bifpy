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
! supports (Auto-07p's IPS=0, algebraic systems; IPS=1, equilibria of
! ODEs; and IPS=2, periodic orbits of ODEs) are exposed; everything
! else uses the same defaults Auto-07p's own front end uses for a
! fresh (non restart) run. This will grow as bifpy adds support for
! more of Auto-07p's problem types.
module bifpy_capi

  use, intrinsic :: iso_c_binding
  use auto_constants, only: autoparameters, ac_icu => icu, &
       ivuzr, ivuzstop, ivthu, ivthl, parnames, unames, sp, stops, &
       uvals, parvals, ty, efile, sfile, svfile, datfile, &
       ndim, ips, irs, ilp, ntst, ncol, iad, isp, isw, iplt, nbc, nint, &
       nmx, rl0, rl1, a0, a1, npr, mxbf, iis, iid, itmx, itnw, nwtn, jac, &
       epsl, epsu, epss, ds, dsmin, dsmax, iads, npar, ibr, lab
  use toolboxae, only: autoaep
  use equilibrium, only: autoeq
  use periodic, only: autops

  implicit none
  private
  public :: bifpy_settings, bifpy_run

  ! Auto-07p's own numeric code for each problem type bifpy supports
  ! (its AUTOPARAMETERS%IPS field) - see the Auto-07p manual, chapter
  ! "Description of AUTO-Constants", section "IPS".
  integer, parameter :: IPS_ALGEBRAIC_SYSTEM = 0
  integer, parameter :: IPS_EQUILIBRIUM = 1
  integer, parameter :: IPS_PERIODIC_ORBIT = 2

  type, bind(c) :: bifpy_settings
     integer(c_int) :: ips       ! which kind of problem this is - one of the IPS_* parameters above
     integer(c_int) :: ndim      ! number of state variables
     integer(c_int) :: nicu      ! number of entries in icu (below)
     integer(c_int) :: npar      ! number of problem parameters
     integer(c_int) :: nmx       ! max number of continuation steps
     integer(c_int) :: ntst      ! number of mesh intervals (periodic orbits only)
     integer(c_int) :: ncol      ! collocation points per mesh interval, 2-7 (periodic orbits only)
     integer(c_int) :: iad       ! mesh adaption frequency, 0: fixed mesh (periodic orbits only)
     integer(c_int) :: ilp       ! detect folds (limit points)? 1/0
     integer(c_int) :: isp       ! detect special points (branch points...)? 0,1,2
     integer(c_int) :: iads      ! step size adaption frequency (0: fixed step)
     integer(c_int) :: itmx      ! max iterations while locating a special point
     integer(c_int) :: itnw      ! max Newton/Chord iterations per step
     integer(c_int) :: nwtn      ! Newton steps before switching to chord
     integer(c_int) :: jac       ! 1 if the model supplies its own Jacobian, 0 to difference it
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
  ! fortran/src/user_c.f90), and writes its results using Auto-07p's
  ! normal output files (fort.7, fort.8, fort.9) in the current
  ! working directory.
  !
  ! icu is the array of 1-based parameter indices to continue in, the
  ! first being the primary (active) continuation parameter; its
  ! length must match settings%nicu. For a periodic orbit
  ! (IPS_PERIODIC_ORBIT), icu must include 11, Auto-07p's reserved
  ! parameter index for the orbit's period, if the period is to vary
  ! (as it does in almost every periodic-orbit continuation).
  !
  ! Every run this subroutine performs is what Auto-07p calls a "cold
  ! start": settings%ips, together with the model callbacks, is all
  ! that is needed - there is no dependency on a previous run, and no
  ! restart file is read. In particular, for periodic orbits, this
  ! means the model's stpnt callback must supply an approximate guess
  ! for the whole shape of the orbit itself (see fortran/src/user_c.f90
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
  ! fortran/patches/support.f90.patch) - bifpy always runs this
  ! library in its own subprocess so this cannot affect the caller,
  ! and treats a non-zero exit status from that subprocess as such an
  ! error.
  subroutine bifpy_run(settings, icu, status) bind(c, name="bifpy_run")
    type(bifpy_settings), intent(in) :: settings
    integer(c_int), intent(in) :: icu(settings%nicu)
    integer(c_int), intent(out) :: status

    type(autoparameters) :: ap
    integer, allocatable :: icp(:)
    integer :: nnicp, i

    call init_constants_module

    ! Auto-07p's own front end always has a *textual* list of
    ! continuation parameters (AUTO_CONSTANTS::ICU, one entry per
    ! parameter, allowing either a name or a plain number) because it
    ! also supports symbolic parameter names - and some of its
    ! reporting code (STHD, which writes the run's header to fort.7)
    ! reads that list directly rather than going through the plain
    ! integer icu this subroutine takes. bifpy does not support named
    ! parameters yet, so this just gives each entry its integer
    ! index's decimal representation.
    allocate(ac_icu(size(icu)))
    do i = 1, size(icu)
       write(ac_icu(i), '(I0)') icu(i)
    end do

    ap%ndim = settings%ndim
    ap%ips = settings%ips
    ap%irs = 0
    ap%ilp = settings%ilp
    ap%ntst = settings%ntst
    ap%ncol = settings%ncol
    ap%iad = settings%iad
    ap%iads = settings%iads
    ap%isp = settings%isp
    ap%isw = 1
    ap%iplt = 0
    ap%nbc = 0
    ap%nint = 0
    ap%nmx = settings%nmx
    ap%nuzr = 0
    ap%npr = 0
    ap%mxbf = 10
    ap%iis = 3
    ap%iid = 2
    ap%itmx = settings%itmx
    ap%itnw = settings%itnw
    ap%nwtn = settings%nwtn
    ap%jac = settings%jac
    ap%npar = max(maxval(abs(icu)), settings%npar)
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

    call init1(ap)
    call sync_constants_scalars(ap)

    nnicp = max(5*(ap%nbc + ap%nint - ap%ndim + 1) + ap%ndim + ap%nint + 3, &
                5*settings%nicu + ap%ndim + 3)
    allocate(icp(nnicp))
    icp(:settings%nicu) = icu(:)
    icp(settings%nicu+1:) = 0

    ! This mirrors the relevant part of the SELECT CASE in AUTOI
    ! (bin/auto.f90) - only the two cases bifpy currently implements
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
    case default
       status = 1
       deallocate(icp)
       return
    end select

    deallocate(icp)
    status = 0

  end subroutine bifpy_run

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
  ! (written by WRTBV8 in fortran/src/bvp.f90) reads NDIM and IPS from
  ! these module-level scalars, which were silently left at their
  ! default of 0 rather than the actual problem being run. This
  ! subroutine keeps them in sync with ap, to avoid this whole class
  ! of bug for every field STHD (fortran/src/io.f90) and WRTBV8 read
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
