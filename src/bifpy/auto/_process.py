"""Runs an Auto-07p continuation in a dedicated subprocess.

Two entry points are provided: run, a cold start from a
model's own stpnt callback, and restart, which resumes
from a point run (or restart itself) already
found - see restart's own docstring.

Auto-07p can terminate its host process outright on certain
unrecoverable errors (see auto/patches/support.f90.patch), which
would be unacceptable if the compiled Auto-07p library were loaded
directly into a user's own Python session: one mistake in a model
definition could silently end their interactive session, with no
Python exception to catch. Every continuation bifpy runs therefore
happens in a short-lived child process instead - if Auto-07p aborts,
only that child dies, and the caller gets an ordinary, catchable
AutoError.

HOW THAT CHILD PROCESS IS STARTED DIFFERS BY PLATFORM (see
_multiprocessing_context() below) - this is the one place bifpy's own
behaviour genuinely differs by platform, so it is documented here at
length rather than only in scattered comments:

- On Linux, "fork" (multiprocessing.get_context("fork")): the child
  gets a copy-on-write duplicate of the parent's entire memory at the
  moment of the call, including whatever func/stpnt/pvls/bcnd/icnd/
  fopt already are in memory - no serialization of any kind happens.
  This means those six callbacks may be any Python callable at all: a
  plain top-level function, a lambda, a closure over local variables,
  or a function defined interactively in a Jupyter notebook cell -
  all work identically, because "fork" never has to reconstruct them
  from anything, it just clones the process that already has them.

- On macOS and Windows, "spawn" (multiprocessing.get_context("spawn")):
  the child is a genuinely new Python interpreter process that never
  shared memory with the parent, so the parent must instead *pickle*
  everything the child needs - including those same six callbacks -
  and the child unpickles it. Plain pickle can only serialize a
  function *by reference* ("the function named X in module Y",
  reconstructed in the child via import), not by value, so under
  "spawn" func/stpnt/pvls/bcnd/icnd/fopt must each be a plain,
  top-level function defined in an importable module. Lambdas and
  closures are not picklable this way and raise a clear TypeError
  from this module (see _run_process below) rather than a raw pickle
  traceback. A function defined directly in a Jupyter notebook cell
  has the same practical problem for a related but distinct reason:
  spawn's own bootstrap re-imports the process's __main__ module in
  the child to look the function up by name, and a notebook's own
  __main__ is not backed by a re-importable file the way a plain
  script's is - so on macOS/Windows, define a model's callbacks in an
  ordinary .py module and import them, rather than defining them
  directly in a notebook cell.

  Windows has no fork() at the operating-system level at all, so
  "spawn" is mandatory there. macOS still has a working fork(), but
  Apple discourages using it after certain frameworks have
  initialized in a multi-threaded process - a risk "spawn" avoids
  entirely - and Python's own default start method on macOS has been
  "spawn" since 3.8 for that same reason, so this module follows that
  default rather than overriding it back to "fork" (which earlier
  versions of this module did, unconditionally, on every platform).

Building the compiled Auto-07p library (see auto/Makefile and
setup.py) requires gfortran and GNU Make specifically (not just any
POSIX make - see auto/Makefile's own header comment for why) on every
platform - on Windows that in practice means a MinGW-family toolchain
(e.g. MSYS2), since gfortran has no MSVC-based equivalent, and that
same toolchain also provides GNU Make there. The library's own file
extension also differs by platform (.so on Linux, .dylib on macOS,
.dll on Windows - see bifpy.auto._capi._library_path()); ctypes.CDLL loads
each of these identically once the path is right.

The macOS and Windows code paths above have only been exercised on
Linux so far, by forcing "spawn" there (see
tests/test_multiprocessing_context.py) - not yet on a real macOS or
Windows machine. The underlying mechanisms (fork/spawn semantics,
pickle's reference-only function serialization) are standard,
well-documented Python behaviour, not bifpy-specific logic, but this
is worth knowing before relying on this module outside Linux.
"""

import dataclasses
import multiprocessing
import os
import pathlib
import pickle
import shutil
import subprocess
import sys
import tempfile

from bifpy.auto import _capi, _parsing, _transpile, _worker
from bifpy import results


def _multiprocessing_context():
    """Selects "fork" on Linux or "spawn" everywhere else - see this
    module's own docstring for what that means for func/stpnt/pvls/
    bcnd/icnd/fopt on each platform.
    """
    if sys.platform.startswith("linux"):
        return multiprocessing.get_context("fork")
    return multiprocessing.get_context("spawn")


def _run_process(process, output_dir):
    """Starts process and waits for it to finish.

    Only reachable under "spawn" (see _multiprocessing_context above):
    if one of process's own args (func/stpnt/pvls/bcnd/icnd/fopt)
    cannot be pickled, process.start() itself raises before any child
    process is created. That empty output_dir is cleaned up (there is
    nothing in it worth inspecting - unlike an AutoError, this is a
    caller programming error, not an Auto-07p failure), and a clear,
    bifpy-specific TypeError is raised in place of pickle's own
    lower-level one.
    """
    try:
        process.start()
    except (pickle.PicklingError, AttributeError, TypeError) as error:
        shutil.rmtree(output_dir, ignore_errors=True)
        raise TypeError(
            "bifpy could not send one of func/stpnt/pvls/bcnd/icnd/fopt "
            f"to its subprocess ({error}).\n"
            'On this platform, bifpy starts that subprocess with Python\'s '
            '"spawn" method (see the bifpy.auto._process module docstring), '
            "which requires every callback to be a plain, top-level "
            "function defined in an importable module - not a lambda, not "
            "a closure over local variables, and not a function defined "
            "directly in a Jupyter notebook cell (define it in a separate "
            ".py module and import it instead). This restriction does not "
            "apply on Linux."
        ) from error
    process.join()

# The problem types bifpy's Fortran shim (auto/capi/bifpy_capi.f90)
# actually implements. Checked against settings["ips"] before ever
# starting a subprocess, so a typo or an unimplemented problem type is
# reported immediately and clearly, rather than as a less obvious
# failure once a subprocess is already running.
_SUPPORTED_IPS_VALUES = (
    _capi.IPS_MAP, _capi.IPS_ALGEBRAIC_SYSTEM, _capi.IPS_EQUILIBRIUM, _capi.IPS_PERIODIC_ORBIT,
    _capi.IPS_GENERAL_BVP, _capi.IPS_GENERAL_BVP_WITH_FLOQUET_MULTIPLIERS, _capi.IPS_TIME_INTEGRATION,
    _capi.IPS_HOMCONT, _capi.IPS_OPTIMIZATION,
    _capi.IPS_PARABOLIC_WAVES, _capi.IPS_PARABOLIC_STATIONARY_STATE, _capi.IPS_PARABOLIC_WAVE_TRAIN,
    _capi.IPS_PARABOLIC_TIME_EVOLUTION_PERIODIC, _capi.IPS_PARABOLIC_TIME_EVOLUTION,
)

# The problem types restart supports. The first three
# are also the ones run itself supports, split into two
# unrelated restart-file formats (see bifpy.auto._parsing.write_restart_record
# and write_periodic_orbit_restart_record, and bifpy_capi.f90's
# bifpy_restart, which dispatches on this same split).
# IPS_OPTIMIZATION_OF_PERIODIC_SOLUTIONS is different: restart-only,
# with no run counterpart at all - see its own docstring
# in bifpy.auto._capi for why (auto/src/optimization.f90's own STPNPO
# always reads a restart file, never a cold start). IPS_OPTIMIZATION
# itself restarts through the same plain algebraic/equilibrium restart-
# file format as IPS_ALGEBRAIC_SYSTEM/IPS_EQUILIBRIUM (an optimization
# run's own restart point is never a periodic orbit, so
# restart_point.periodic_orbit is always None for it - see this
# function's own call site below, which dispatches on exactly that) -
# bifpy_capi.f90's own bifpy_restart already dispatches
# IPS_OPTIMIZATION to AUTOOP unconditionally (the same call
# IPS_OPTIMIZATION_OF_PERIODIC_SOLUTIONS uses, since AUTOOP itself
# branches on AP%IPS internally) - this tuple omitting it was the only
# actual gap, confirmed directly against
# examples/auto/sphere_optimization_multistage_continuation.py's own
# real Auto-07p demo (Auto-07p's own "opt"), which restarts a plain
# IPS_OPTIMIZATION run three times, widening icu each time.
_RESTART_SUPPORTED_IPS_VALUES = (
    _capi.IPS_ALGEBRAIC_SYSTEM, _capi.IPS_EQUILIBRIUM, _capi.IPS_PERIODIC_ORBIT,
    _capi.IPS_OPTIMIZATION, _capi.IPS_OPTIMIZATION_OF_PERIODIC_SOLUTIONS,
    _capi.IPS_GENERAL_BVP, _capi.IPS_GENERAL_BVP_WITH_FLOQUET_MULTIPLIERS,
    _capi.IPS_MAP, _capi.IPS_HOMCONT,
    # IPS_PARABOLIC_WAVES's own real dispatch (auto/src/parabolic.f90's
    # AUTOPE, CASE(11)) only ever supports FOLD/Hopf loci, not a
    # branch-point locus - no branch-point case exists there at all, so
    # restarting one for this problem type always fails; this is a
    # genuine Auto-07p limitation, not a bifpy one. Of the five
    # parabolic-PDE problem types below, IPS_PARABOLIC_WAVES's own
    # fold-locus and plain-extension restarts, and
    # IPS_PARABOLIC_STATIONARY_STATE's own plain-extension restart, are
    # independently verified against the real, separately-installed
    # Auto-07p; IPS_PARABOLIC_WAVE_TRAIN, IPS_PARABOLIC_TIME_EVOLUTION_PERIODIC
    # and IPS_PARABOLIC_TIME_EVOLUTION are wired the same way (matching
    # general BVP's and IPS=7's own already-established restart
    # pattern) but not yet separately verified.
    _capi.IPS_PARABOLIC_WAVES, _capi.IPS_PARABOLIC_WAVE_TRAIN,
    _capi.IPS_PARABOLIC_STATIONARY_STATE, _capi.IPS_PARABOLIC_TIME_EVOLUTION_PERIODIC,
    _capi.IPS_PARABOLIC_TIME_EVOLUTION,
)


class AutoError(Exception):
    """Raised when an Auto-07p continuation run does not complete
    successfully. str(error) includes whatever Auto-07p printed
    before it stopped, and the path to a directory holding its raw
    output files, left in place for inspection - also available
    directly as this exception's own output_directory attribute
    (unlike bifpy.results.ContinuationResult.output_directory, which
    is only ever set when the caller passes keep_output=True, this is
    always set: a failed run's own output directory is always left in
    place, regardless of keep_output, since it is useful evidence for
    figuring out what went wrong).
    """

    def __init__(self, message, output_directory):
        super().__init__(message)
        self.output_directory = output_directory


# "bifpy.dat" - fixed, not user-chosen: bifpy always writes AUTO_CONSTANTS::DATFILE
# to this exact name (see auto/capi/bifpy_capi.f90's own bifpy_run), so the
# caller's own dat= value never needs to carry a filename of its own, only data.
_DAT_FILENAME = "bifpy.dat"


def _write_dat_input(dat, output_dir):
    """Writes run's own dat= parameter into output_dir,
    in whatever shape Auto-07p's STPNUB (auto/src/toolboxbv.f90)
    expects to find it (see bifpy.auto._parsing.write_dat_file), dispatching
    on dat's own type - see run's own docstring for the
    three shapes accepted. Returns nothing; writes directly.
    """
    destination = pathlib.Path(output_dir) / _DAT_FILENAME
    if isinstance(dat, (str, os.PathLike)):
        shutil.copyfile(dat, destination)
    elif hasattr(dat, "normalized_time") and hasattr(dat, "state"):
        _parsing.write_dat_file(dat.normalized_time, dat.state, destination)
    else:
        times, states = dat
        _parsing.write_dat_file(times, states, destination)


def _check_jac_callbacks(settings, jac, bcnd_jac, icnd_jac, fopt_jac,
                          fopt_required, bcnd_required, icnd_required):
    """Raises ValueError if settings["jac"] (Auto-07p's own JAC
    AUTO-constant) is 1 or -1 while one of jac/bcnd_jac/icnd_jac/fopt_jac
    is missing for a routine the problem type actually uses - see
    bifpy.auto._worker's own module docstring for why each is only needed in
    that case (Auto-07p's own FUNI/BCNI/ICNI/FOPI only ever call the
    corresponding user routine with a nonzero IJAC, expecting analytic
    derivatives back, when JAC != 0). fopt_required/bcnd_required/
    icnd_required are all passed by the caller rather than computed here,
    since run and restart each dispatch differently for
    the same settings["ips"] value - see each one's own call site for
    why (fopt_required: run only ever drives IPS_OPTIMIZATION (its own
    restart-only sibling, IPS_OPTIMIZATION_OF_PERIODIC_SOLUTIONS, has no
    run counterpart at all - see restart's own docstring), while
    restart drives both, so its own fopt_required checks for either;
    bcnd_required/icnd_required: bifpy_capi.f90's own
    ``IPS_GENERAL_BVP_WITH_FLOQUET_MULTIPLIERS`` dispatch depends on
    isw, which only restart ever varies - run always has isw=1).

    Does nothing when settings["jac"] == 0 - jac/bcnd_jac/icnd_jac/fopt_jac
    are never called in that case regardless of whether they were given,
    so there is nothing to check.
    """
    if settings["jac"] == 0:
        return
    missing = []
    if jac is None:
        missing.append("jac")
    # .get, not settings[...]: nbc/nint are commonly left out of a
    # settings dict entirely for a problem type that never uses them,
    # relying on BifpySettings's own ctypes-struct default of 0 for any
    # field a caller omits - matching that same default here. Gated on
    # bcnd_required/icnd_required in addition to nbc/nint themselves:
    # settings["nbc"]/settings["nint"] being positive is not on its own
    # proof that bcnd/icnd are ever actually called - IPS_PERIODIC_ORBIT
    # (bifpy_capi.f90's own AUTOPS dispatch) imposes its own periodicity/
    # phase conditions internally and never calls a user-supplied bcnd/
    # icnd at all, regardless of nbc/nint (see examples/auto/
    # limit_cycle_branch_point_locus_continuation.py, whose own c.lcbp
    # sets NBC=2/NINT=1 for exactly this problem type). Requiring
    # bcnd_jac/icnd_jac there anyway would reject a real, valid Auto-07p
    # usage pattern for no functional reason.
    if settings.get("nbc", 0) > 0 and bcnd_required and bcnd_jac is None:
        missing.append("bcnd_jac")
    if settings.get("nint", 0) > 0 and icnd_required and icnd_jac is None:
        missing.append("icnd_jac")
    if fopt_required and fopt_jac is None:
        missing.append("fopt_jac")
    if missing:
        raise ValueError(
            f'settings["jac"]={settings["jac"]!r} (Auto-07p\'s own JAC AUTO-constant) requires '
            f"analytic derivatives from every user routine this problem type actually uses, but "
            f"{', '.join(missing)} {'was' if len(missing) == 1 else 'were'} not supplied. See "
            "bifpy.auto._worker's own module docstring for each callback's convention."
        )


def _check_no_pvls_with_transpile(transpile, pvls):
    """Raises ValueError immediately if pvls is given together with
    transpile=True - see bifpy.auto._transpile's own module docstring
    for why pvls can never be part of the native-execution fast path
    at all (it inherently needs live runtime access to Auto-07p's own
    solution state via GETP, not a pure function of (state,
    parameters) sympy can trace), not just a currently-missing feature
    the way the ``*_jac`` callbacks once were."""
    if transpile and pvls is not None:
        raise ValueError(
            "pvls cannot be used together with transpile=True - see "
            "bifpy.auto._transpile's own module docstring for why pvls is out of "
            "scope for the native-execution fast path entirely (it needs live "
            "runtime access to Auto-07p's own solution state, which has no "
            "symbolic representation to trace at all), not just a currently-"
            "missing feature. Use transpile=False (the default) for a model that "
            "needs pvls."
        )


def _check_gfortran_available():
    """Raises RuntimeError, before any tracing or compiling work
    starts, if gfortran is not found on PATH - bifpy.auto's
    transpile=True native-execution fast path compiles a generated
    equation file with it directly (see _run_native below), and,
    unlike every other requirement this project has, deliberately
    offers no way to configure a different compiler or a path to one:
    this project already hard-requires gfortran, unconfigurably, for
    its own ordinary build (see AGENTS.md's "Building" section), so
    requiring the exact same thing again here - rather than inventing
    a second, independent compiler-configuration surface - keeps
    bifpy's own gfortran story a single, consistent one."""
    if shutil.which("gfortran") is None:
        raise RuntimeError(
            "transpile=True requires gfortran on PATH, to compile the generated "
            "equation file, but it was not found. Install it the same way this "
            'project\'s own ordinary build already requires (see AGENTS.md\'s '
            '"Building" section) - Linux\'s own default gfortran package, Xcode '
            "Command Line Tools on macOS, or a MinGW/MSYS2 install on Windows."
        )


def _native_build_paths():
    """Returns (main_object, static_library, include_dir): the three
    build artifacts bifpy.auto's own transpile=True native-execution
    fast path needs to compile and link a generated equation file -
    bundled with this installed copy of bifpy the same way
    bifpy.auto._capi._library_path() resolves libbifpy.so (see
    setup.py's own BuildFortranLibrary for where they come from, and
    pyproject.toml's own package-data table for why an installed copy
    of bifpy carries them at all, not just a repository checkout)."""
    lib_dir = pathlib.Path(_capi.__file__).parent / "_lib"
    return lib_dir / "main.o", lib_dir / "libbifpy.a", lib_dir / "include"


def _resolve_icu(icu, parnames):
    """Returns icu with every str entry (a name registered via
    parnames) resolved to its real, 1-based PAR(*) index -
    bifpy.auto._transpile.generate_equation_file's own icu= parameter
    needs every entry already resolved this way (sympy differentiates
    against a real par_<i> Symbol, which no str name would ever match
    - see its own docstring), unlike a real c.<name> file's own ICP
    entry, which Auto-07p's own file reader resolves itself at run
    time (see bifpy.auto._parsing.write_constants_file's own
    docstring) - _run_native below still passes this same, already-
    resolved icu to that function too, purely for simplicity (writing
    the resolved integer is exactly equivalent to writing the original
    name, and avoids carrying two separate versions of icu through
    _run_native for no functional benefit).

    Mirrors auto/capi/bifpy_capi.f90's own resolve_icu/NAMEIDX exactly:
    an int entry passes through unchanged; a str entry matching a
    parnames value resolves to that entry's own index; the one
    built-in name Auto-07p recognizes with no parnames registration at
    all, "PERIOD" (bifpy.auto._capi.PERIOD_INDEX), resolves specially,
    matching auto/src/support.f90's own NAMEIDX. Raises ValueError
    naming the entry if a str entry matches neither.
    """
    names_to_index = {name: index for index, name in (parnames or {}).items()}
    resolved = []
    for entry in icu:
        if not isinstance(entry, str):
            resolved.append(entry)
        elif entry == "PERIOD":
            resolved.append(_capi.PERIOD_INDEX)
        elif entry in names_to_index:
            resolved.append(names_to_index[entry])
        else:
            raise ValueError(
                f"icu entry {entry!r} does not match any name registered via parnames "
                f'(and is not Auto-07p\'s own built-in "PERIOD" name) - transpile=True '
                f"must resolve every icu entry to its real integer index before tracing "
                f"an analytic Jacobian against it"
            )
    return resolved


# Every parabolic-PDE sub-mode Auto-07p's own AUTOPE (auto/src/parabolic.f90)
# doubles NDIM for, unconditionally, before its own per-problem-type
# dispatch even begins ("NDIM = 2*NDIM", confirmed by reading AUTOPE
# directly) - see _stpnt_state_length below for why bifpy.auto._transpile
# needs to know this ahead of time, unlike the ctypes path.
_PARABOLIC_DOUBLED_STPNT_IPS = frozenset((
    _capi.IPS_PARABOLIC_WAVES, _capi.IPS_PARABOLIC_WAVE_TRAIN,
    _capi.IPS_PARABOLIC_TIME_EVOLUTION_PERIODIC, _capi.IPS_PARABOLIC_TIME_EVOLUTION,
    _capi.IPS_PARABOLIC_STATIONARY_STATE,
))


def _stpnt_state_length(settings):
    """Returns the real length of the state array Auto-07p's own
    STPNT dispatch calls stpnt with, for settings["ips"] - not always
    settings["ndim"] itself (func/bcnd/icnd/fopt's own real state
    length, always) - see bifpy.auto._transpile._trace_stpnt_body's
    own docstring for the full explanation of both real, confirmed
    exceptions this accounts for (IPS_OPTIMIZATION: one entry longer;
    every parabolic-PDE sub-mode: exactly double) and why
    bifpy.auto._transpile itself cannot work this out on its own the
    way bifpy.auto._worker's own ctypes trampoline does (it has no
    settings dict, and even if it did, deciding this requires knowing
    which of Auto-07p's own real dispatch paths a given settings["ips"]
    reaches - genuinely _process's own concern, not _transpile's)."""
    ndim = settings["ndim"]
    if settings["ips"] == _capi.IPS_OPTIMIZATION:
        return ndim + 1
    if settings["ips"] in _PARABOLIC_DOUBLED_STPNT_IPS:
        return 2 * ndim
    return ndim


def _run_native(
    func, stpnt, settings, icu, bcnd, icnd, fopt, jac, bcnd_jac, icnd_jac, fopt_jac,
    uzr, uzstop, ifixed, ipsi, irev, thl, thu, stop, sp, parnames, unames, dat,
    output_dir, stdout_path, irs, isw, ty,
):
    """Runs one Auto-07p continuation via bifpy.auto's own
    transpile=True native-execution fast path: generates a real
    Auto-07p equation file from func/stpnt/bcnd/icnd/fopt (and their
    jac/bcnd_jac/icnd_jac/fopt_jac analytic-derivative siblings, if
    given - see bifpy.auto._transpile.generate_equation_file's own
    docstring for exactly what each parameter here means to it),
    compiles and links it directly against this installed copy of
    bifpy's own bundled native/main.o and lib/libbifpy.a (see
    _native_build_paths), and runs the result as a standalone
    subprocess with output_dir as its own working directory - the
    exact same directory run/restart's own interpreted/ctypes path
    already writes fort.7/8/9/stdout.txt into, so every step
    downstream of this function (fort.7/8/9 parsing, keep_output)
    already works completely unchanged regardless of which path
    produced them.

    icu must already be fully resolved (see _resolve_icu) - every
    entry a real 1-based integer, never a str name. irs/isw/ty are
    Auto-07p's own real IRS/ISW/TY AUTO-constants (see
    bifpy.auto._parsing.write_constants_file's own docstring for what
    each means and what to pass for a fresh, non-restart run - 0/1/None
    respectively). restart_point is not itself an argument here: for a
    restart, the real fort.3 file (Auto-07p's own IRS restart file)
    output_dir needs must already exist by the time this function is
    called - see restart's own call site, which writes it via the same
    _parsing.write_*_restart_record call its ctypes path already uses,
    completely unchanged.

    Raises AutoError - the exact same exception type and
    output_directory contract run/restart's own ctypes path already
    uses for an Auto-07p failure - if generating, compiling, linking or
    running the model fails, so a caller catching AutoError never
    needs to know or care which path actually ran. bifpy.auto._transpile.
    TranspileError propagates directly, unwrapped, when tracing itself
    is what failed - a distinct, more specific exception a caller
    genuinely benefits from being able to catch separately (see
    bifpy.auto._transpile's own module docstring) rather than folding
    into AutoError's own "Auto-07p itself failed" contract.
    """
    output_dir = pathlib.Path(output_dir)
    # Written the same way, in the same place, and in the same format
    # _worker._write_resolved_icu already writes it in for the ctypes
    # path (icu is already fully resolved by this point either way -
    # see _resolve_icu) - bifpy.auto._process._apply_names reads this
    # back afterwards to build name-based access on the result, and
    # does not otherwise know or care which path actually produced it.
    (output_dir / _worker.RESOLVED_ICU_FILENAME).write_text(",".join(str(index) for index in icu))
    source = _transpile.generate_equation_file(
        func, stpnt, settings["ndim"], bcnd=bcnd, icnd=icnd, fopt=fopt,
        nbc=settings.get("nbc", 0), nint=settings.get("nint", 0),
        jac=jac, bcnd_jac=bcnd_jac, icnd_jac=icnd_jac, fopt_jac=fopt_jac, icu=icu,
        stpnt_state_length=_stpnt_state_length(settings),
    )
    source_path = output_dir / "model.f90"
    source_path.write_text(source)

    _parsing.write_constants_file(
        output_dir / "fort.2", settings, icu=icu, isw=isw, irs=irs,
        uzr=uzr, uzstop=uzstop, ifixed=ifixed, ipsi=ipsi, irev=irev,
        thl=thl, thu=thu, stop=stop, sp=sp, parnames=parnames, unames=unames,
        dat=(_DAT_FILENAME if dat is not None else None), ty=ty,
    )

    main_object, static_library, include_dir = _native_build_paths()
    object_path = output_dir / "model.o"
    executable_path = output_dir / "model_exe"

    compilation = subprocess.run(
        ["gfortran", "-c", "-I", str(include_dir), "-o", str(object_path), str(source_path)],
        capture_output=True, text=True,
    )
    if compilation.returncode != 0:
        raise AutoError(
            f"transpile=True: compiling the generated equation file failed.\n"
            f"Its raw output files (including the equation file itself, {source_path}) "
            f"were left in {output_dir} for inspection.\n{compilation.stderr}",
            output_directory=str(output_dir),
        )

    linking = subprocess.run(
        ["gfortran", "-o", str(executable_path), str(main_object), str(object_path), str(static_library)],
        capture_output=True, text=True,
    )
    if linking.returncode != 0:
        raise AutoError(
            f"transpile=True: linking the generated equation file failed.\n"
            f"Its raw output files were left in {output_dir} for inspection.\n{linking.stderr}",
            output_directory=str(output_dir),
        )

    execution = subprocess.run([str(executable_path)], cwd=str(output_dir), capture_output=True, text=True)
    pathlib.Path(stdout_path).write_text(execution.stdout + execution.stderr)
    if execution.returncode != 0:
        raise AutoError(
            f"Auto-07p exited with status {execution.returncode}.\n"
            f"Its raw output files were left in {output_dir} for inspection.\n"
            f"{execution.stdout}{execution.stderr}",
            output_directory=str(output_dir),
        )


def _check_name_entries(icu=None, uzr=None, uzstop=None, thl=None, thu=None, parnames=None, unames=None):
    """Raises ValueError immediately, before any subprocess starts, if
    icu or any AUTO-constant dict below contains a str entry that
    cannot possibly be a valid Auto-07p name - longer than 13
    characters (Auto-07p's own fixed CHARACTER(13) name-table slot
    width - auto/src/auto_constants.f90's INDEXSTR) or containing a
    non-ASCII character (bifpy.auto._worker packs every name into a
    plain, single-byte c_char buffer). Does NOT check whether a name
    actually exists in parnames/unames, nor reject Auto-07p's own
    "PERIOD" special case (which needs no table entry at all - see
    NAMEIDX's own fallback, auto/src/support.f90) - existence is
    checked inside Auto-07p's own real NAMEIDX at run time, via its
    own AUTOSTOP() error path (see bifpy.auto._worker's own module
    docstring), the same way an unrecognized name has always failed
    for UZR/UZSTOP/THL/THU. An int entry is always valid here - no
    length/encoding concerns apply to it.
    """
    def check_one(value, where):
        if not isinstance(value, str):
            return
        if len(value) > 13:
            raise ValueError(
                f"{where} entry {value!r} is longer than 13 characters - Auto-07p's own "
                f"name tables (auto/src/auto_constants.f90's INDEXSTR) store each name in "
                f"a fixed CHARACTER(13) slot."
            )
        try:
            value.encode("ascii")
        except UnicodeEncodeError:
            raise ValueError(
                f"{where} entry {value!r} is not ASCII - Auto-07p's own name tables only "
                f"ever hold plain ASCII characters."
            ) from None

    for entry in icu or ():
        check_one(entry, "icu")
    for mapping, where in ((uzr, "uzr"), (uzstop, "uzstop"), (thl, "thl"), (thu, "thu")):
        for key in mapping or {}:
            check_one(key, where)
    for names, where in ((parnames, "parnames"), (unames, "unames")):
        for name in (names or {}).values():
            check_one(name, where)


def _check_no_nicu(settings):
    """Raises ValueError if settings contains "nicu". Real Auto-07p has
    no user-settable NICP AUTO-constant at all - its own real driver
    always derives it from the continuation-parameter list itself
    (auto/src/main.f90's own "AP%NICP=SIZE(ICU)") - so bifpy.auto does
    the same: run/restart always derive settings["nicu"] from len(icu)
    themselves (bifpy.auto._worker's own run/restart), never from this
    dict. A caller-supplied nicu that disagreed with icu's own length
    used to reach Fortran as-is, silently corrupting Auto-07p's own
    internal ICP array construction for an extended system (e.g. a
    torus-locus continuation) - a real, previously-shipped bug (see
    examples/auto/torus_bifurcation_electronic_oscillator.py's own
    module docstring), not a hypothetical one.
    """
    if "nicu" in settings:
        raise ValueError(
            'settings must not include "nicu" - bifpy.auto always derives it from '
            "len(icu) itself, matching Auto-07p's own real AP%NICP=SIZE(ICU) "
            "(auto/src/main.f90). Remove it from settings."
        )


def _check_stop_entries(stop):
    """Raises ValueError if stop (Auto-07p's own STOP AUTO-constant -
    see the manual's "Diagram Limits" chapter, "STOP" section) contains
    anything Auto-07p's own fixed CHARACTER(13) STOPS array
    (auto/src/auto_constants.f90), or its own ATYPES-matching parser
    (INITSTOPCNTS, auto/src/support.f90), cannot represent - or would
    silently accept without ever having any effect. Real Auto-07p
    itself does not validate this at all: an unrecognised type code, or
    an entry with no trailing number, simply never matches anything in
    INITSTOPCNTS's own loop and is silently ignored, with no error and
    no effect on the run. bifpy validates explicitly instead, so a typo
    fails loudly, in plain Python, before any subprocess starts -
    matching _check_jac_callbacks's own "fail fast" precedent above.

    Does nothing if stop is None or empty - matching every other
    AUTO-constant argument's own "not given" convention.
    """
    for entry in stop or ():
        if len(entry) > 13:
            raise ValueError(
                f"stop entry {entry!r} is longer than 13 characters - Auto-07p's own "
                f"STOPS array (auto/src/auto_constants.f90) stores each entry in a "
                f"fixed CHARACTER(13) slot; a longer value would be silently truncated "
                f"by Fortran rather than rejected."
            )
        match = _capi.STOP_ENTRY_PATTERN.match(entry)
        if match is None:
            raise ValueError(
                f"stop entry {entry!r} does not match Auto-07p's own STOP format (a "
                f"type code immediately followed by a whole number, e.g. 'HB3') - see "
                f"the manual's \"STOP\" section."
            )
        code, count_text = match.groups()
        if code not in _capi.STOP_TYPE_INDICES:
            raise ValueError(
                f"stop entry {entry!r} has an unrecognized type code {code!r} - must be "
                f"one of {', '.join(sorted(_capi.STOP_TYPE_INDICES))} (case-sensitive, "
                f"matching Auto-07p's own ATYPES exactly - see the manual's \"STOP\" "
                f"section)."
            )
        if int(count_text) <= 0:
            raise ValueError(
                f"stop entry {entry!r} must use a positive count - Auto-07p's own "
                f"manual requires \"a number n greater than zero\" (see the manual's "
                f"\"STOP\" section)."
            )


def _check_sp_entries(sp):
    """Raises ValueError if sp (Auto-07p's own SP AUTO-constant - see
    the manual's "Computation Constants" chapter, "SP" section)
    contains anything Auto-07p's own fixed CHARACTER(13) SP array
    (auto/src/auto_constants.f90), or its own ATYPES-matching parsers
    (CHECKSP/INITSTOPCNTS, auto/src/support.f90), cannot represent - or
    would silently accept without ever having any effect. See
    _check_stop_entries's own docstring immediately above for why
    bifpy validates this explicitly even though real Auto-07p itself
    does not.

    Does nothing if sp is None or empty - matching every other
    AUTO-constant argument's own "not given" convention. The one
    genuine difference from _check_stop_entries's own checks: an sp
    entry's own trailing count is optional (a bare type code, e.g.
    "LP", is meaningful on its own - see run's own docstring), and,
    when given, may legitimately be 0 (turn detection off), not only a
    positive occurrence count.
    """
    for entry in sp or ():
        if len(entry) > 13:
            raise ValueError(
                f"sp entry {entry!r} is longer than 13 characters - Auto-07p's own "
                f"SP array (auto/src/auto_constants.f90) stores each entry in a "
                f"fixed CHARACTER(13) slot; a longer value would be silently truncated "
                f"by Fortran rather than rejected."
            )
        match = _capi.SP_ENTRY_PATTERN.match(entry)
        if match is None:
            raise ValueError(
                f"sp entry {entry!r} does not match Auto-07p's own SP format (a type "
                f"code, optionally followed by a whole number, e.g. 'LP' or 'HB3') - "
                f"see the manual's \"SP\" section."
            )
        code, count_text = match.groups()
        if code not in _capi.STOP_TYPE_INDICES:
            raise ValueError(
                f"sp entry {entry!r} has an unrecognized type code {code!r} - must be "
                f"one of {', '.join(sorted(_capi.STOP_TYPE_INDICES))} (case-sensitive, "
                f"matching Auto-07p's own ATYPES exactly - see the manual's \"SP\" "
                f"section)."
            )
        if count_text is not None and int(count_text) < 0:
            raise ValueError(
                f"sp entry {entry!r} must use a non-negative count - Auto-07p's own "
                f"manual gives no meaning to a negative one (0 turns detection off, a "
                f"positive n stops at the nth occurrence, and omitting it entirely "
                f"turns detection on - see the manual's \"SP\" section)."
            )


def _named(values, registered_names, prefix, indices=None):
    """Thin wrapper around results.NamedValues.from_registered_names -
    see that method's own docstring."""
    return results.NamedValues.from_registered_names(values, registered_names, prefix, indices=indices)


def _named_tangent(tangent, parnames, unames):
    """Wraps SolutionPoint.tangent's own parameters/state fields as
    results.NamedValues (see _apply_names's own docstring for the full
    picture). Unlike its four mesh-based siblings (see _named_mesh_tangent
    below), plain Tangent.state is a single flat tuple, not one row per
    mesh point - a genuinely different shape from
    PeriodicOrbitTangent/HomoclinicOrbitTangent/OptimalityOrbitTangent/
    BoundaryValueSolutionTangent, even though all five share the same
    three field names. None in, None out - both fields are optional.
    """
    if tangent is None:
        return None
    return dataclasses.replace(
        tangent,
        parameters=_named(tangent.parameters, parnames, "PAR", indices=tangent.active_parameters),
        state=_named(tangent.state, unames, "U"),
    )


def _named_mesh_tangent(tangent, parnames, unames):
    """Wraps one mesh-based tangent dataclass instance's own
    parameters/state fields as results.NamedValues - shared by
    PeriodicOrbitTangent, HomoclinicOrbitTangent,
    OptimalityOrbitTangent and BoundaryValueSolutionTangent, all
    identical in shape (active_parameters, parameters, one
    results.NamedValues per mesh point in state) field for field. See
    _named_tangent above for the single, flat-state Tangent this is
    NOT used for. None in, None out.
    """
    if tangent is None:
        return None
    return dataclasses.replace(
        tangent,
        parameters=_named(tangent.parameters, parnames, "PAR", indices=tangent.active_parameters),
        state=tuple(_named(row, unames, "U") for row in tangent.state),
    )


def _named_orbit(orbit, parnames, unames):
    """Wraps one mesh-based orbit dataclass instance's own state (one
    results.NamedValues per mesh point) and tangent (see
    _named_mesh_tangent) - shared by PeriodicOrbit, HomoclinicOrbit,
    OptimalityOrbit and BoundaryValueSolution, all of which have both
    fields in this same shape. None in, None out."""
    if orbit is None:
        return None
    return dataclasses.replace(
        orbit,
        state=tuple(_named(row, unames, "U") for row in orbit.state),
        tangent=_named_mesh_tangent(orbit.tangent, parnames, unames),
    )


def _read_resolved_icu(output_dir):
    """Reads back icu's own resolved, real integer PAR(*) indices,
    written by _worker._write_resolved_icu inside the subprocess (see
    that function's own docstring for why this crosses the parent/
    subprocess boundary via a file, the same way fort.7/8/9 already
    do, rather than a direct return value: resolving a name against
    parnames can only safely happen inside the subprocess, since a
    name Auto-07p cannot resolve at all terminates the whole host
    process via AUTOSTOP() - see this module's own docstring)."""
    path = pathlib.Path(output_dir) / _worker.RESOLVED_ICU_FILENAME
    return [int(token) for token in path.read_text().split(",")]


def _apply_names(result, icu, parnames, unames):
    """Walks a freshly-parsed ContinuationResult, wrapping every field
    this module documents as "a 0-indexed tuple of numbers" (backed by
    Auto-07p's own PAR(*)/U(*)) as a results.NamedValues instead of a
    plain tuple - see that class's own docstring for what this adds
    (name-based access, via parnames/unames - the parnames=/unames=
    arguments to run/restart - or an automatic placeholder name
    otherwise) and why it changes nothing for existing code that only
    ever indexes with a plain int or iterates.

    Always applied - even when parnames/unames/icu carry no real names
    at all (the every-caller-before-this-feature-existed case) - since
    every position still gets a real, auto-generated placeholder name
    (results.NamedValues.from_registered_names), and the wrapped field
    behaves exactly like the plain tuple it replaces for every purpose
    but name-based indexing.

    icu must be the *resolved* icu (see _read_resolved_icu) - a plain
    list of real, 1-based int PAR(*) indices, never a name - needed on
    its own (not just via parnames) because SolutionPoint.parameters is
    indexed by *position in icu*, not by Auto-07p's own PAR(*)
    numbering directly - parameters[i] is PAR(icu[i]), not PAR(i+1) -
    see that field's own docstring.
    """
    def named_point(point):
        point = dataclasses.replace(
            point,
            parameters=_named(point.parameters, parnames, "PAR", indices=icu),
            state=_named(point.state, unames, "U"),
            tangent=_named_tangent(point.tangent, parnames, unames),
            periodic_orbit=_named_orbit(point.periodic_orbit, parnames, unames),
            homoclinic_orbit=_named_orbit(point.homoclinic_orbit, parnames, unames),
            optimality_orbit=_named_orbit(point.optimality_orbit, parnames, unames),
            boundary_value_solution=_named_orbit(point.boundary_value_solution, parnames, unames),
        )
        if point.all_parameters is not None:
            point = dataclasses.replace(point, all_parameters=_named(point.all_parameters, parnames, "PAR"))
        return point

    branches = tuple(
        dataclasses.replace(branch, points=tuple(named_point(point) for point in branch.points))
        for branch in result.branches
    )
    return dataclasses.replace(result, branches=branches)


def run(func, stpnt, settings, icu=(1,), pvls=None, bcnd=None, icnd=None, fopt=None,
        uzr=None, ifixed=None, ipsi=None, irev=None, dat=None, keep_output=False,
        jac=None, bcnd_jac=None, icnd_jac=None, fopt_jac=None, thl=None, thu=None,
        uzstop=None, stop=None, sp=None, parnames=None, unames=None, transpile=False):
    """Runs one Auto-07p continuation in a dedicated subprocess and
    returns a bifpy.results.ContinuationResult holding its parsed
    results.

    func, stpnt, pvls, bcnd, icnd and fopt are plain Python functions
    following the conventions documented in bifpy.auto._worker - bcnd/icnd
    are only meaningful for a general boundary value problem
    (settings["ips"] == bifpy.auto._capi.IPS_GENERAL_BVP or
    bifpy.auto._capi.IPS_GENERAL_BVP_WITH_FLOQUET_MULTIPLIERS), and fopt
    only for an optimization problem (settings["ips"] ==
    bifpy.auto._capi.IPS_OPTIMIZATION). On Linux these may be any callable
    (including a lambda or a Jupyter-notebook-cell function); on
    macOS/Windows each must be a plain, top-level function defined in
    an importable module - see this module's own docstring for why.
    settings is a dict of bifpy.auto._capi.BifpySettings's own fields
    (settings["ips"] selects which kind of problem this is - see
    bifpy.auto._capi.IPS_*) - not necessarily *every* field: any field
    left out gets Auto-07p's own real default value (see
    bifpy.auto._capi.BifpySettings's own class docstring for the exact
    source and the struct-vs-keyword-argument policy this reflects),
    the same way a real c.* file that omits an AUTO-constant does -
    not a bifpy-invented approximation. icu is the list
    of parameter indices to continue in - always 1-based, matching
    Auto-07p's own PAR/ICP numbering (see the CONVENTION comment atop
    bifpy.auto._capi's reserved-index constants for why); subtract 1 from
    an entry to index parameters/state/all_parameters with it. Each entry
    may also be a str name already registered via parnames below - see
    bifpy.auto._worker.run's own docstring for how names resolve. Like
    settings, icu itself may be omitted entirely, defaulting to (1,) -
    Auto-07p's own real ICP default.

    For settings["ips"] == bifpy.auto._capi.IPS_PERIODIC_ORBIT (or any
    other mesh-based problem type with its own period-like reserved
    slot - a general BVP with Floquet multipliers, or the wave-train/
    time-evolution parabolic-PDE sub-modes), including
    bifpy.auto._capi.PERIOD_INDEX in icu is what makes the period
    itself a free, varying unknown during this continuation - the
    usual case, needed any time the orbit's own period is not already
    fixed by the problem (almost every periodic-orbit run). Leaving it
    out of icu is not an error and does not fall back to some other
    default: Auto-07p simply holds the period fixed, exactly as it was
    at the run's own starting point, and continues only the other
    entries named in icu - genuinely useful in its own right (for
    example, tracing an "isola," a closed loop of periodic orbits at
    one fixed period, in two other model parameters instead - Auto-07p's
    own "tfc" demo does exactly this in its own Run 5).

    parnames/unames are Auto-07p's own parnames/unames AUTO-constants -
    see bifpy.auto._worker.run's own docstring for their convention
    ({index: name} dicts, 1-based, matching PAR(*)/U(*) numbering
    directly). Once given, a name may be used in place of the matching
    number anywhere an index is otherwise accepted here - icu, uzr,
    uzstop, thl, thu - exactly as in a real Auto-07p c.* file.

    uzr is Auto-07p's own UZR AUTO-constant - see bifpy.auto._worker.run's
    own docstring for its convention. Points it labels get
    point_type == bifpy.results.PointType.USER_SPECIFIED_VALUE and
    point.is_labeled == True, the same as any other labeled point - no
    special handling needed to read them back.

    uzstop is Auto-07p's own separate UZSTOP AUTO-constant - see
    bifpy.auto._worker.run's own docstring for its convention (the same
    {parameter_index: value_or_values} shape as uzr's own, but every
    entry always stops the run). Points it labels get the same
    PointType.USER_SPECIFIED_VALUE uzr's own do.

    ifixed/ipsi/irev are only meaningful for HomCont
    (settings["ips"] == bifpy.auto._capi.IPS_HOMCONT) - see
    bifpy.auto._worker.run's own docstring for their conventions.

    dat is only meaningful for settings["ips"] ==
    bifpy.auto._capi.IPS_GENERAL_BVP or IPS_HOMCONT - Auto-07p's own "dat"
    AUTO-constant (manual, "Starting Strategies", mechanism (ii)):
    supplies the whole starting orbit's own shape directly, instead of
    computing it point by point in stpnt. stpnt is still called in
    this case too (for parameter values only - Auto-07p itself
    discards whatever state it computes, in favor of dat's own data -
    see bifpy.auto._worker.run's own docstring), so a model already written
    for a plain stpnt-only cold start needs no changes to also accept
    dat; state can simply be left untouched, or ignored, inside stpnt
    when dat is given. None (the default) means stpnt alone supplies
    the whole orbit, exactly as before this parameter existed. Accepts
    three different shapes, dispatched on by what dat actually is:

    - A path (str or os.PathLike): an existing file already in
      Auto-07p's own plain-text format (time, then that point's own
      state, one mesh point per line - see
      bifpy.auto._parsing.write_dat_file's own docstring for the exact
      format, and Auto-07p's manual for the convention this mirrors).
      Useful for reusing a real Auto-07p demo's own bundled .dat file
      verbatim (see examples/auto/data/mtn.dat) - the file's own bytes
      are copied as-is, byte for byte, into this run's own temporary
      directory; the original is only ever opened for reading, never
      modified.
    - An object with normalized_time and state attributes - every
      orbit type bifpy itself already returns (bifpy.results.
      HomoclinicOrbit, PeriodicOrbit, BoundaryValueSolution, ...) has
      both, so a labeled point's own orbit from an *earlier*
      run or restart call (for example,
      point.homoclinic_orbit) can be passed here directly, with no
      reshaping at all, to start a fresh cold-start run from it.
    - A plain (times, states) pair of array-likes otherwise: times is
      a sequence of numbers the same length as states, and each
      element of states is itself a sequence of that point's own state
      values, ndim long - the same normalized_time/state shape as
      above, just not already bundled into one object. This is the
      shape to reshape external data (for example, the result of
      scipy.integrate.solve_ivp) into: times from its own t array
      (rescaled to increase monotonically - Auto-07p rescales
      whatever range it finds to [0,1] itself, so the exact scale
      does not matter), states from its own y array transposed to one
      state vector per row (y.T, since solve_ivp's own y is
      ndim-by-len(t), the opposite orientation from bifpy's own
      convention).

    jac/bcnd_jac/icnd_jac/fopt_jac supply analytic derivatives for
    func/bcnd/icnd/fopt respectively - see bifpy.auto._worker's own module
    docstring for the full callback conventions. Only meaningful when
    settings["jac"] (Auto-07p's own JAC AUTO-constant) is 1 or -1;
    settings["jac"]=0, the default, uses finite differencing throughout
    and never calls any of the four, exactly as before these parameters
    existed. When settings["jac"] is 1 or -1, jac itself is always
    required (func is always used); bcnd_jac/icnd_jac are additionally
    required whenever settings["nbc"]/settings["nint"] are positive, and
    fopt_jac whenever settings["ips"] == bifpy.auto._capi.IPS_OPTIMIZATION -
    see the ValueError this function raises for a missing one. When
    transpile=True instead (see below), any of these four may also be
    bifpy.auto._transpile.AUTO_JACOBIAN - the exact analytic derivative,
    derived automatically via sympy straight from func/bcnd/icnd/fopt's
    own already-traced expression, with no jac/bcnd_jac/icnd_jac/
    fopt_jac callback of your own to write at all (see AUTO_JACOBIAN's
    own docstring for the full detail - this is a capability genuinely
    unique to the transpile=True path, since the interpreted path used
    here otherwise has no symbolic model to differentiate).

    transpile=True runs this continuation through bifpy.auto's own
    native-execution fast path instead of the interpreted one described
    everywhere else in this docstring: func/stpnt/bcnd/icnd/fopt (and
    jac/bcnd_jac/icnd_jac/fopt_jac, real or AUTO_JACOBIAN) are traced
    with sympy and compiled straight to a real Auto-07p equation file
    (see bifpy.auto._transpile's own module docstring), typically far
    faster for a model whose own residual evaluation dominates the
    run's total time (see docs/TODO.md's own native-execution fast path
    entry for the concrete speedup this addresses) - but only for a
    model built entirely from ordinary arithmetic and the transcendental
    functions bifpy.auto._transpile._UFUNC_TO_SYMPY/_MATH_TO_SYMPY
    understand: a callback with real Python control flow depending on a
    state/parameter value's own runtime magnitude, a side effect, or a
    call this module has no symbolic equivalent for raises
    bifpy.auto._transpile.TranspileError immediately, before anything
    is compiled or run - transpile=True never silently falls back to
    the interpreted path. Requires gfortran on PATH (raises RuntimeError
    immediately, before any tracing, if it is missing - see
    AGENTS.md's own "Building" section for how to install it; this
    project's own ordinary build already requires it unconditionally, so
    this is not a new dependency) and is incompatible with pvls (raises
    ValueError immediately if both are given - pvls inherently needs
    live runtime access to Auto-07p's own solution state, which has no
    symbolic representation to trace at all). keep_output preserves the
    generated equation file and compiled executable alongside
    fort.7/8/9, exactly the same way it already preserves those for the
    interpreted path - one flag, one meaning, regardless of which path
    actually ran. False (the default) uses the existing, unrestricted
    interpreted/ctypes path described everywhere else in this
    docstring, exactly as before this parameter existed.

    thl/thu are Auto-07p's own THL/THU AUTO-constants - see
    bifpy.auto._worker.run's own docstring for their conventions.

    stop is Auto-07p's own STOP AUTO-constant (manual, "Diagram
    Limits" chapter, "STOP" section): a list of strings, each a fixed
    type code immediately followed by a whole number, e.g.
    stop=["HB3", "UZ3"] - stop as soon as the 3rd Hopf bifurcation or
    3rd user-defined point (whichever comes first) is reached, exactly
    matching the manual's own example and a real c.* file's own STOP
    syntax verbatim (see the manual's "STOP" section for the full list
    of valid type codes). Unlike real Auto-07p itself, which silently
    ignores an entry it cannot parse or does not recognise (see
    auto/src/support.f90's own INITSTOPCNTS), bifpy validates every
    entry explicitly and raises ValueError immediately, before any
    subprocess starts, if one is malformed, uses an unrecognized type
    code, uses a count that is not a positive whole number, or is
    longer than Auto-07p's own fixed 13-character limit per entry
    allows.

    sp is Auto-07p's own SP AUTO-constant (manual, "Computation
    Constants" chapter, "SP" section): a list of strings, each a fixed
    type code, optionally followed by a whole number, e.g.
    sp=["LP0", "HB3"] - turn off detection of folds, and turn on
    detection of Hopf bifurcations while stopping at the 3rd one found
    (matching the manual's own example and a real c.* file's own SP
    syntax verbatim). Unlike stop above, a bare type code with no
    trailing number (e.g. sp=["LP"]) is meaningful on its own - it
    turns detection of that type on, with no stop condition attached;
    an explicit trailing 0 turns detection off instead, overriding
    whatever settings["ilp"]/settings["isp"] would otherwise select
    for that type. SP predates STOP in Auto-07p's own history and is
    kept only for backwards compatibility - STOP is the preferred way
    to add a pure stop condition that leaves detection itself alone
    (see the manual's "SP" section, and stop above). Validated the
    same way stop is: bifpy raises ValueError immediately, before any
    subprocess starts, if an entry is malformed, uses an unrecognized
    type code, uses a negative count, or is longer than Auto-07p's own
    fixed 13-character limit per entry allows.

    Auto-07p's own raw output files are written to a fresh temporary
    directory for the duration of the run. If the run succeeds, that
    directory is deleted once its results have been read into the
    ContinuationResult this function returns - by that point, nothing
    of value is left in it - unless keep_output is true, in which case
    it is left in place instead, and its path is available afterwards
    as the returned result's own output_directory field (bifpy does
    not delete it later either - once kept, it is the caller's own to
    clean up). This cleanup happens even if parsing that output fails
    (any exception raised while building the returned ContinuationResult,
    not just Auto-07p's own success/failure) - unless keep_output is
    true, in which case the directory is left in place there too, for
    the same debugging reasons a kept successful run's output is. If
    the run fails, that directory is always left in
    place regardless of keep_output, since it (and the run's captured
    output) is useful evidence for figuring out what went wrong; its
    path is included in the AutoError raised.

    Raises ValueError immediately, without starting a subprocess, if
    settings["ips"] is not a problem type bifpy currently implements,
    if settings["jac"] is 1 or -1 while jac/bcnd_jac/icnd_jac/fopt_jac
    are missing wherever Auto-07p would actually need them (see above),
    if stop or sp contains an entry Auto-07p's own STOP/SP format
    cannot represent (see above), if icu/uzr/uzstop/thl/thu/parnames/
    unames contains a str entry that cannot possibly be a valid
    Auto-07p name (see bifpy.auto._worker's own module docstring
    section on the parnames/unames feature), or if settings contains
    "nicu" (see _check_no_nicu's own docstring - always derived from
    len(icu) instead, matching Auto-07p's own real behavior).
    Raises AutoError if the run does not complete successfully.
    """
    # Applied before anything else in this function reads settings[...] -
    # see bifpy.auto._capi.BifpySettings's own class docstring for what
    # this merges in and why (every field not already in settings gets
    # Auto-07p's own real default value).
    settings = {**_capi._SETTINGS_DEFAULTS, **settings}
    if settings["ips"] not in _SUPPORTED_IPS_VALUES:
        raise ValueError(
            f'settings["ips"]={settings["ips"]!r} is not a problem type '
            f"bifpy currently implements (one of {_SUPPORTED_IPS_VALUES})."
        )
    # bcnd/icnd (and so bcnd_jac/icnd_jac) are only ever actually called
    # for IPS_GENERAL_BVP - not IPS_GENERAL_BVP_WITH_FLOQUET_MULTIPLIERS,
    # even though its own c.* file can set nbc/nint too: bifpy_run
    # always has isw=1, and bifpy_capi.f90's own dispatch for that ips
    # value only reaches AUTOBVP (where bcnd/icnd matter) when
    # abs(isw) > 1 - a cold start (this function) never does that, so it
    # always goes through AUTOPS instead, the same driver
    # IPS_PERIODIC_ORBIT uses, which never calls a user-supplied bcnd/
    # icnd at all (see _check_jac_callbacks's own docstring).
    _check_jac_callbacks(
        settings, jac, bcnd_jac, icnd_jac, fopt_jac,
        fopt_required=settings["ips"] == _capi.IPS_OPTIMIZATION,
        bcnd_required=settings["ips"] == _capi.IPS_GENERAL_BVP,
        icnd_required=settings["ips"] == _capi.IPS_GENERAL_BVP,
    )
    _check_stop_entries(stop)
    _check_sp_entries(sp)
    _check_name_entries(icu=icu, uzr=uzr, uzstop=uzstop, thl=thl, thu=thu, parnames=parnames, unames=unames)
    _check_no_nicu(settings)
    _check_no_pvls_with_transpile(transpile, pvls)
    if transpile:
        _check_gfortran_available()

    output_dir = tempfile.mkdtemp(prefix="bifpy-")
    stdout_path = pathlib.Path(output_dir) / "stdout.txt"

    if dat is not None:
        _write_dat_input(dat, output_dir)

    if transpile:
        # A fresh run always has IRS=0 (no restart point) and ISW=1 -
        # matching bifpy_capi.f90's own bifpy_run, which hardcodes the
        # exact same two values for the interpreted path (see its own
        # comment on why) - and TY=None (no restart-label filter, since
        # there is no restart label to filter in the first place).
        _run_native(
            func, stpnt, settings, _resolve_icu(icu, parnames), bcnd, icnd, fopt,
            jac, bcnd_jac, icnd_jac, fopt_jac,
            uzr, uzstop, ifixed, ipsi, irev, thl, thu, stop, sp, parnames, unames, dat,
            output_dir, str(stdout_path), irs=0, isw=1, ty=None,
        )
    else:
        ctx = _multiprocessing_context()
        process = ctx.Process(
            target=_run_in_subprocess,
            args=(
                func, stpnt, settings, icu, pvls, bcnd, icnd, fopt, uzr, ifixed, ipsi, irev,
                dat is not None, output_dir, str(stdout_path),
                jac, bcnd_jac, icnd_jac, fopt_jac, thl, thu, uzstop, stop, sp, parnames, unames,
            ),
        )
        _run_process(process, output_dir)

        if process.exitcode != 0:
            message = stdout_path.read_text() if stdout_path.exists() else ""
            raise AutoError(
                f"Auto-07p exited with status {process.exitcode}.\n"
                f"Its raw output files were left in {output_dir} for inspection.\n"
                f"{message}",
                output_directory=output_dir,
            )

    try:
        result = _parsing.parse_fort7(pathlib.Path(output_dir) / "fort.7")
        if settings["ips"] in (_capi.IPS_PERIODIC_ORBIT, _capi.IPS_PARABOLIC_WAVE_TRAIN):
            # IPS_PARABOLIC_WAVE_TRAIN reuses periodic.f90's own
            # BCPS/ICPS/STPNPS/FNCSPS verbatim (auto/src/parabolic.f90's own
            # IPS=12 dispatch calls into them directly) - its "period"
            # genuinely is the wave train's own spatial wavelength, not a
            # time-domain period, but a wave train
            # really is periodic (it repeats), unlike HomCont's own
            # homoclinic_orbit - so PeriodicOrbit is reused as-is here,
            # not given its own separate type.
            orbits_by_label, metadata_by_label = _parsing.parse_fort8_periodic_orbits(
                pathlib.Path(output_dir) / "fort.8"
            )
            result = _parsing.attach_periodic_orbits(result, orbits_by_label, metadata_by_label)
        elif settings["ips"] == _capi.IPS_HOMCONT:
            # HomCont's fort.8 uses the exact same format periodic orbits'
            # does (both written by auto/src/bvp.f90's WRTBV8) - only the
            # attach target differs (homoclinic_orbit, not periodic_orbit
            # - see bifpy.results.HomoclinicOrbit's own docstring for why).
            orbits_by_label, metadata_by_label = _parsing.parse_fort8_periodic_orbits(
                pathlib.Path(output_dir) / "fort.8"
            )
            result = _parsing.attach_homoclinic_orbits(result, orbits_by_label, metadata_by_label)
        elif settings["ips"] in (
            _capi.IPS_GENERAL_BVP, _capi.IPS_GENERAL_BVP_WITH_FLOQUET_MULTIPLIERS,
            _capi.IPS_PARABOLIC_STATIONARY_STATE, _capi.IPS_PARABOLIC_TIME_EVOLUTION_PERIODIC,
            _capi.IPS_PARABOLIC_TIME_EVOLUTION,
        ):
            # Same WRTBV8-based fort.8 format again (AUTOBVP, and
            # AUTOPE's own IPS=14/16/17 sub-modes, are all part of the
            # same shared BVP-family machinery - fort.8 itself is always
            # written by bvp.f90's own STPLBV/WRTBV8, regardless of which
            # test-function dispatcher a problem type uses (auto/src/
            # parabolic.f90's own FNCSPE, used for IPS=14/16, is confirmed
            # by reading it directly to be nothing but FNCSBV plus one
            # extra line saving the previous time step - it does not touch
            # fort.8 writing at all; IPS=17 uses FNCSBV directly, no
            # wrapper) - attached as BoundaryValueSolution, not
            # PeriodicOrbit, since none of these are periodic in any
            # universal sense (see that type's own docstring for why, the
            # same reasoning HomoclinicOrbit already has over reusing
            # PeriodicOrbit) - unlike HomoclinicOrbit, its own tangent data
            # is kept, needed for bifpy.auto._process.restart.
            solutions_by_label, metadata_by_label = _parsing.parse_fort8_boundary_value_solutions(
                pathlib.Path(output_dir) / "fort.8"
            )
            result = _parsing.attach_boundary_value_solutions(result, solutions_by_label, metadata_by_label)
        elif settings["ips"] in (
            _capi.IPS_MAP, _capi.IPS_ALGEBRAIC_SYSTEM, _capi.IPS_EQUILIBRIUM, _capi.IPS_PARABOLIC_WAVES,
            _capi.IPS_OPTIMIZATION,
        ):
            # IPS_PARABOLIC_WAVES continues spatially-homogeneous solutions
            # of the model's own associated travelling-wave ODE via the
            # exact same AUTOAE-family machinery IPS_EQUILIBRIUM does
            # (auto/src/parabolic.f90's FNCSWS just calls equilibrium.f90's
            # own FNCSEQF, passing FNWS in place of FUNI) - so its fort.8
            # data is in the identical algebraic-data format.
            # IPS_OPTIMIZATION is the same story again: AUTOOP dispatches
            # its own IPS=5 branch through AUTOAE (bifpy_capi.f90's own
            # bifpy_run/bifpy_restart comments confirm this directly), so
            # its own fort.8 is in the identical algebraic-data format too
            # - restart's own equivalent dispatch already falls through to
            # this same attach_algebraic_data call for IPS_OPTIMIZATION via
            # its own `else` branch (nothing else there names it
            # explicitly); this tuple was the one place still missing it,
            # discovered by restarting a genuine
            # examples/auto/sphere_optimization_multistage_continuation.py
            # run (Auto-07p's own "opt" demo) and finding its own first
            # point came back without the tangent/all_parameters data a
            # restart needs.
            tangents_by_label, metadata_by_label = _parsing.parse_fort8_algebraic_data(
                pathlib.Path(output_dir) / "fort.8"
            )
            result = _parsing.attach_algebraic_data(result, tangents_by_label, metadata_by_label)
        result = _attach_fort9_data(result, output_dir, settings)
        result = _apply_names(result, _read_resolved_icu(output_dir), parnames, unames)
    except Exception:
        # Auto-07p itself already succeeded by this point (see the
        # exitcode check above, which owns its own, deliberately
        # different cleanup policy) - this only guards the parsing/
        # naming steps that follow, which are bifpy's own responsibility
        # and can in principle raise for a reason unrelated to Auto-07p
        # (a parsing bug, a malformed output file). Without this, such
        # an exception would propagate straight past the cleanup below,
        # permanently leaking output_dir - exactly the failure mode
        # this is here to prevent, not a hypothetical one (found by
        # observing hundreds of leaked /tmp/bifpy-* directories from
        # past runs). keep_output's own request to preserve the
        # directory is still honored even on this path.
        if not keep_output:
            shutil.rmtree(output_dir, ignore_errors=True)
        raise

    if keep_output:
        result = dataclasses.replace(result, output_directory=output_dir)
    else:
        shutil.rmtree(output_dir)
    return result


def _attach_fort9_data(result, output_dir, settings):
    """Parses fort.9 (Auto-07p writes one whenever settings["iid"] is
    at least 1 - see bifpy.auto._capi.BifpySettings.iid) and attaches its
    per-point eigenvalue, Floquet-multiplier or map-multiplier data to
    result (see
    bifpy.results.SolutionPoint.eigenvalues/.floquet_multipliers/.map_multipliers),
    returning the updated ContinuationResult. Shared by
    run and restart.

    Harmless, not just a fast path, when settings["iid"] was left at
    its default (0): fort.9 will not exist, and
    bifpy.auto._parsing.parse_fort9_eigenvalues/parse_fort9_floquet_multipliers
    both return {} for a missing file, so this ends up attaching
    nothing rather than raising.

    IPS_EQUILIBRIUM and IPS_PARABOLIC_WAVES both produce eigenvalues
    (auto/src/parabolic.f90's FNCSWS reuses equilibrium.f90's own
    FNCSEQF wholesale - see run's own comment on this),
    IPS_PERIODIC_ORBIT and IPS_GENERAL_BVP_WITH_FLOQUET_MULTIPLIERS
    both produce Floquet multipliers, and IPS_MAP produces map
    multipliers (an algebraic system, IPS_ALGEBRAIC_SYSTEM, has no
    associated dynamics or stability at all - Auto-07p's own manual
    is explicit about this - so fort.9 never contains any of these
    blocks for one).
    IPS_MAP and IPS_PARABOLIC_WAVES both reuse parse_fort9_eigenvalues,
    not a separate function - Auto-07p writes the exact same
    "Eigenvalue" fort.9 block for all three problem types (see that
    function's own docstring for why the numbers are still correct,
    unconverted, for a map).

    IPS_GENERAL_BVP_WITH_FLOQUET_MULTIPLIERS reuses
    parse_fort9_floquet_multipliers too, for the most direct reason
    possible: for ordinary continuation, Auto-07p dispatches IPS=7
    through AUTOPS (auto/src/periodic.f90), the exact same driver
    IPS_PERIODIC_ORBIT uses, not AUTOBVP - see
    auto/capi/bifpy_capi.f90's own dispatch. Do not add
    Floquet-multiplier handling to AUTOBVP's own driver instead - IPS=7
    never reaches it for ordinary continuation, so any such addition
    would simply never run.
    """
    fort9_path = pathlib.Path(output_dir) / "fort.9"
    if settings["ips"] in (_capi.IPS_EQUILIBRIUM, _capi.IPS_PARABOLIC_WAVES):
        eigenvalues_by_point = _parsing.parse_fort9_eigenvalues(fort9_path)
        return _parsing.attach_fort9_data(result, eigenvalues_by_point=eigenvalues_by_point)
    elif settings["ips"] in (_capi.IPS_PERIODIC_ORBIT, _capi.IPS_GENERAL_BVP_WITH_FLOQUET_MULTIPLIERS):
        floquet_multipliers_by_point = _parsing.parse_fort9_floquet_multipliers(fort9_path)
        return _parsing.attach_fort9_data(result, floquet_multipliers_by_point=floquet_multipliers_by_point)
    elif settings["ips"] == _capi.IPS_MAP:
        map_multipliers_by_point = _parsing.parse_fort9_eigenvalues(fort9_path)
        return _parsing.attach_fort9_data(result, map_multipliers_by_point=map_multipliers_by_point)
    return result


def restart(func, settings, restart_point, icu=(1,), isw=_capi.ISW_SPECIAL_POINT_LOCUS,
            stpnt=None, pvls=None, bcnd=None, icnd=None, fopt=None, uzr=None,
            ifixed=None, ipsi=None, irev=None, source_ips=None, keep_output=False,
            jac=None, bcnd_jac=None, icnd_jac=None, fopt_jac=None, thl=None, thu=None,
            uzstop=None, stop=None, sp=None, parnames=None, unames=None, ty=None,
            transpile=False):
    """Restarts an Auto-07p continuation from a point a previous
    run (or restart) call already found,
    rather than starting cold from a stpnt callback - Auto-07p's own
    "IRS" restart mechanism. Returns a bifpy.results.ContinuationResult
    holding the restarted run's parsed results, exactly like
    run.

    The most common use is continuing the *locus* of a special point
    (for example, a FOLD) in two parameters, rather than a plain
    solution branch in one - a genuinely different, higher-codimension
    object (see the Auto-07p manual's "Free Parameters" chapter,
    "Folds and Hopf bifurcations" section). The classic example:
    continue an algebraic system in one parameter, note the label of a
    fold Auto-07p finds along the way, then restart from that fold
    with a second parameter freed, to trace out the curve of folds
    itself.

    func follows the same convention as run's. Unlike
    run, stpnt is optional and, for most restarts,
    genuinely never called: Auto-07p reads the starting point back
    from restart_point directly instead. The one real exception - a
    restart whose own target problem type has a genuinely larger state
    dimension than restart_point's own (for example, branch-switching
    from an IPS_PARABOLIC_WAVES equilibrium onto the doubled wave-ODE
    state IPS_PARABOLIC_WAVE_TRAIN needs) - does call it, to fill in
    exactly the new, extra state components; any changes it makes to
    parameters are silently discarded by Auto-07p itself. See
    bifpy.auto._worker.restart's own docstring for the full explanation -
    passing the model's own ordinary stpnt (the same one
    run would use) here is always safe, even where
    Auto-07p never calls it.

    settings follows the same convention as run's (including
    defaulting any field left out to Auto-07p's own real value), and
    settings["ips"] selects the problem type of *this* restart run -
    usually, but not always, the same as restart_point's own problem
    type (see source_ips below for the one case where they genuinely
    differ). icu is the new, typically larger, set of free parameters
    for this restart (also defaulting to (1,), the same as run's own,
    if left out entirely - though in practice a restart almost always
    needs a genuinely different icu than the run it restarts from, so
    this default is rarely what's actually wanted here) (see the
    Auto-07p manual's "Free Parameters" chapter for how many are
    needed for each kind of restart -
    continuing a locus for the first two problem types needs one more
    entry in icu than restart_point's own run used; a periodic-orbit
    locus needs the model's own period parameter
    (bifpy.auto._capi.PERIOD_INDEX) included explicitly
    as a third entry, not left to be added automatically) - see
    run's own docstring for what leaving
    bifpy.auto._capi.PERIOD_INDEX out of icu altogether does for a
    periodic-orbit restart (the period stays fixed, rather than
    becoming free) - the same rule applies here as there.

    restart_point must be a labeled bifpy.results.SolutionPoint (see
    its is_labeled property) from a previous algebraic, equilibrium or
    periodic-orbit continuation, with its tangent field populated (or,
    for a periodic orbit, its periodic_orbit.tangent field) - true for
    every labeled point bifpy itself produces for these problem types,
    so in practice this is simply a point taken from an earlier
    run or restart result. Which restart
    file format gets written is decided from restart_point's own shape
    (whether restart_point.periodic_orbit is set), not from
    settings["ips"] - see source_ips below for why that distinction
    matters.

    isw selects what kind of restart Auto-07p performs - see
    bifpy.auto._capi.ISW_SPECIAL_POINT_LOCUS (the default, for continuing a
    locus of special points) and ISW_HOPF_TO_PERIODIC_ORBIT (for the
    Hopf branch-switch described below) for what each value means.

    uzr/uzstop are Auto-07p's own UZR/UZSTOP AUTO-constants - see
    run's own docstring (and bifpy.auto._worker.run's) for
    their conventions. ifixed/ipsi/irev are only meaningful for
    HomCont - see the same docstrings.

    parnames/unames follow the same convention as run's own.

    source_ips is the problem type restart_point itself came from.
    Defaults to settings["ips"] (the common case: restarting within
    the same problem type, to continue a locus - see the first
    example below). Pass it explicitly only for a genuinely different
    scenario: settings["ips"] itself differing from restart_point's
    own problem type (see the second example below) - this only
    affects the header written into the restart file (which problem
    type produced restart_point), not which Fortran driver actually
    runs (settings["ips"] alone decides that, exactly as for
    run).

    Example: given a fold found while continuing an algebraic system
    in one parameter::

        result = run(func, stpnt, settings, icu=[1])
        fold = next(
            point
            for branch in result.branches
            for point in branch.points
            if point.point_type == results.PointType.FOLD
        )
        fold_locus = restart(
            func, settings, icu=[1, 2], restart_point=fold,
        )

    A SECOND, GENUINELY DIFFERENT USE - branch-switching from a Hopf
    bifurcation directly onto the family of periodic orbits that
    bifurcate from it, rather than continuing a locus at all: restart
    from a Hopf point found while continuing an *equilibrium*, but with
    settings["ips"] set to IPS_PERIODIC_ORBIT (the target problem type,
    deliberately different from restart_point's own IPS_EQUILIBRIUM -
    this is exactly why source_ips exists), isw=ISW_HOPF_TO_PERIODIC_ORBIT,
    and icu including the period parameter::

        equilibrium_result = run(func, stpnt, equilibrium_settings, icu=[1])
        hopf = next(
            point
            for branch in equilibrium_result.branches
            for point in branch.points
            if point.point_type == results.PointType.HOPF_BIFURCATION
        )
        periodic_orbit_settings = dict(equilibrium_settings, ips=_capi.IPS_PERIODIC_ORBIT)
        orbits = restart(
            func, periodic_orbit_settings, icu=[1, _capi.PERIOD_INDEX],
            restart_point=hopf, isw=_capi.ISW_HOPF_TO_PERIODIC_ORBIT,
        )

    This is Auto-07p's own automatic recognition of "restarting at a
    Hopf point into a periodic-orbit run" (INITPS, auto/src/periodic.f90) -
    it synthesizes the bifurcating orbit's initial shape itself,
    directly from the equilibrium's own Jacobian at that point, using
    the period estimate already present in hopf.all_parameters (see
    SolutionPoint.all_parameters's docstring for where that number
    comes from) - bifpy's already-existing equilibrium-family restart
    file (unchanged) is everything this needs. Unlike a locus
    continuation, this produces the periodic-orbit branch directly in
    one call - no second, "generating starting data" call is needed
    here (that wrinkle, described next, is specific to restarting a
    periodic-orbit-family special point, not this equilibrium-to-
    periodic-orbit switch).

    A PERIODIC-ORBIT-SPECIFIC WRINKLE: for IPS_ALGEBRAIC_SYSTEM and
    IPS_EQUILIBRIUM, one call to this function, from the original
    special point, is enough to trace the whole locus. For
    IPS_PERIODIC_ORBIT restarting fresh from a plain, just-found
    special point (rather than continuing an already-extended locus
    further), Auto-07p's own extended-system setup (INITPS,
    auto/src/periodic.f90) instead produces only a short "generating
    starting data" sub-run - a handful of points ending in one new
    labeled point - not the locus itself. Tracing the actual locus
    needs a *second* call to this function, from that new point::

        result = run(func, stpnt, settings, icu=[1, 11])
        fold = next(
            point
            for branch in result.branches
            for point in branch.points
            if point.point_type == results.PointType.FOLD
        )
        generated = restart(
            func, settings, icu=[1, 2, 11], restart_point=fold,
        )
        starting_point = next(
            point for point in generated.branches[0].points if point.is_labeled
        )
        locus = restart(
            func, settings, icu=[1, 2, 11], restart_point=starting_point,
        )

    This is not a limitation bifpy adds - it is Auto-07p's own
    behaviour (the real demos/plp demo uses exactly this two-run
    pattern) - restart deliberately
    does not hide it behind automatic chaining, so both of Auto-07p's
    own runs (including the intermediate one) stay visible and
    inspectable rather than one being silently thrown away.

    bcnd/icnd follow the same convention as run's own -
    only meaningful for settings["ips"] ==
    bifpy.auto._capi.IPS_GENERAL_BVP/IPS_GENERAL_BVP_WITH_FLOQUET_MULTIPLIERS,
    required whenever the run being restarted from used them (a
    general-BVP restart re-evaluates the same boundary/integral
    conditions the original run did, so they must be supplied again
    here - there is nothing for bifpy to remember them from).

    fopt follows the same convention as run's own - meaningful for
    settings["ips"] == bifpy.auto._capi.IPS_OPTIMIZATION (same as run's
    own) or bifpy.auto._capi.IPS_OPTIMIZATION_OF_PERIODIC_SOLUTIONS, the
    one problem type restart supports that run itself never can (see
    that constant's own docstring for why a cold start is impossible
    for it).

    jac/bcnd_jac/icnd_jac follow the same convention as
    run's own. fopt_jac also follows the same convention,
    but is required (when settings["jac"] is 1 or -1) whenever
    settings["ips"] is either bifpy.auto._capi.IPS_OPTIMIZATION or
    bifpy.auto._capi.IPS_OPTIMIZATION_OF_PERIODIC_SOLUTIONS - the two
    problem types fopt itself is required for here (see fopt's own
    docstring above).

    thl/thu follow the same convention as run's own.

    stop/sp follow the same conventions as run's own - see its docstring.

    ty, when given, is Auto-07p's own real "TY" AUTO-constant (manual,
    section "TY": "This constant modifies the type from the restart
    solution"), passed through verbatim as a plain string (e.g.
    "HB5") - not resolved against parnames the way icu/uzr/uzstop/thl/
    thu accept a name in place of a raw index, since real Auto-07p
    itself only ever reads a literal PAR(*) index out of this string
    (a Fortran formatted integer read, auto/src/equilibrium.f90's
    FFHBX: "READ(TY(3:),'(I5)')I; PAR(11)=PAR(I)"), never a name
    lookup - inventing name resolution here would be a bifpy-only
    convenience real Auto-07p cannot actually do, not matching it.
    The one case bifpy has driven end-to-end (and the manual's own
    worked example, the r3b demo): restarting into
    bifpy.auto.ISW_HOPF_TO_PERIODIC_ORBIT from an equilibrium that
    has *more than one* simultaneously purely-imaginary eigenvalue
    pair (a genuine codimension-2 double-Hopf point) is otherwise
    ambiguous - Auto-07p picks one pair by its own internal default
    with no way to ask for the other. ty="HB<n>" resolves this by
    copying PAR(n)'s own value (typically a period a model's own pvls
    callback has already precomputed for each candidate pair, mirroring
    r3b's own PVLS) into the period slot (bifpy.auto.PERIOD_INDEX)
    before the branch-switch builds its own starting guess, letting a
    caller pick which pair to use. Auto-07p's manual also documents a
    plain, digit-free form (ty="HB", ty="BP", ...: "declaring a regular
    point to be" that type) - bifpy has not itself exercised this form
    end-to-end, so no claim is made about it here either way. Left as
    None (Auto-07p's own real default - equivalent to never mentioning
    TY in a c.* file at all) has no effect on any restart that is not
    itself this specific double-Hopf-disambiguation scenario.

    keep_output follows the same convention as run's own
    - see its docstring.

    transpile follows the same convention as run's own (see its
    docstring for the full detail: what it means, what it requires
    - gfortran on PATH, no pvls - and AUTO_JACOBIAN, the way to get an
    exact analytic Jacobian with no jac/bcnd_jac/icnd_jac/fopt_jac
    callback of your own). One restart-specific detail: this function
    already writes the real restart file (fort.3, Auto-07p's own IRS
    mechanism) any restart needs, regardless of transpile - see
    bifpy.auto._parsing.write_restart_record and its siblings, called
    below exactly the same way whether transpile is true or false, so
    transpile=True needs no restart-specific plumbing of its own beyond
    what run's own docstring already describes.

    Raises ValueError immediately, without starting a subprocess, if
    settings["ips"] is not a problem type restart
    currently supports, if restart_point is missing the tangent
    data this needs (see bifpy.auto._parsing.write_restart_record and
    write_periodic_orbit_restart_record), if settings["jac"] is 1 or
    -1 while jac/bcnd_jac/icnd_jac/fopt_jac are missing wherever
    Auto-07p would actually need them (see above), if stop or sp
    contains an entry Auto-07p's own STOP/SP format cannot represent
    (see run's own docstring), if icu/uzr/uzstop/thl/thu/parnames/unames
    contains a str entry that cannot possibly be a valid Auto-07p name
    (see run's own docstring), or if settings contains "nicu" (see
    run's own docstring).
    Raises AutoError if the run does not complete successfully -
    including if restart_point's label cannot be found in the restart
    file this function writes, which should not normally happen, since
    that file is always written from restart_point itself immediately
    before the run starts.
    """
    # See run's own identical merge for what this does and why.
    settings = {**_capi._SETTINGS_DEFAULTS, **settings}
    if settings["ips"] not in _RESTART_SUPPORTED_IPS_VALUES:
        raise ValueError(
            f'settings["ips"]={settings["ips"]!r} is not a problem type '
            f"restart currently supports (one of "
            f"{_RESTART_SUPPORTED_IPS_VALUES})."
        )
    # See run's own identical comment for the full explanation -
    # restart differs only in that isw is a genuine caller-supplied
    # value here (bifpy_run always has isw=1), so
    # IPS_GENERAL_BVP_WITH_FLOQUET_MULTIPLIERS does reach AUTOBVP (where
    # bcnd/icnd matter) once abs(isw) > 1 - a genuine locus restart, not
    # an ordinary one.
    bvp_like_locus_restart = (
        settings["ips"] == _capi.IPS_GENERAL_BVP_WITH_FLOQUET_MULTIPLIERS and abs(isw) > 1
    )
    _check_jac_callbacks(
        settings, jac, bcnd_jac, icnd_jac, fopt_jac,
        fopt_required=settings["ips"] in (_capi.IPS_OPTIMIZATION, _capi.IPS_OPTIMIZATION_OF_PERIODIC_SOLUTIONS),
        bcnd_required=settings["ips"] == _capi.IPS_GENERAL_BVP or bvp_like_locus_restart,
        icnd_required=settings["ips"] == _capi.IPS_GENERAL_BVP or bvp_like_locus_restart,
    )
    _check_stop_entries(stop)
    _check_sp_entries(sp)
    _check_name_entries(icu=icu, uzr=uzr, uzstop=uzstop, thl=thl, thu=thu, parnames=parnames, unames=unames)
    _check_no_nicu(settings)
    _check_no_pvls_with_transpile(transpile, pvls)
    if transpile:
        _check_gfortran_available()
    if source_ips is None:
        source_ips = settings["ips"]

    output_dir = tempfile.mkdtemp(prefix="bifpy-")
    stdout_path = pathlib.Path(output_dir) / "stdout.txt"
    restart_file_path = pathlib.Path(output_dir) / "fort.3"
    # Which restart file format to write is decided from restart_point's
    # own shape, not from settings["ips"] - these differ for the Hopf
    # branch-switch case (source_ips=IPS_EQUILIBRIUM, but
    # settings["ips"]=IPS_PERIODIC_ORBIT, the target this run drives
    # towards). restart_point.periodic_orbit/.boundary_value_solution/
    # .homoclinic_orbit/.optimality_orbit are only ever set for a point
    # that came from a periodic-orbit, general-BVP, HomCont or
    # optimization-of-periodic-solutions continuation respectively, in
    # the first place, regardless of what this restart's own target
    # problem type is, so they are the correct things to switch on here.
    if restart_point.periodic_orbit is not None:
        _parsing.write_periodic_orbit_restart_record(restart_point, source_ips, restart_file_path)
    elif restart_point.boundary_value_solution is not None:
        _parsing.write_boundary_value_solution_restart_record(restart_point, source_ips, restart_file_path)
    elif restart_point.homoclinic_orbit is not None:
        _parsing.write_homoclinic_orbit_restart_record(restart_point, source_ips, restart_file_path)
    elif restart_point.optimality_orbit is not None:
        _parsing.write_optimality_orbit_restart_record(restart_point, source_ips, restart_file_path)
    else:
        _parsing.write_restart_record(restart_point, source_ips, restart_file_path)

    if transpile:
        # restart_file_path (fort.3) is already written above, exactly
        # the same way regardless of transpile - _run_native reads it
        # from output_dir the same way real Auto-07p's own FINDLB
        # would for any IRS-driven restart, no extra plumbing needed.
        _run_native(
            func, stpnt, settings, _resolve_icu(icu, parnames), bcnd, icnd, fopt,
            jac, bcnd_jac, icnd_jac, fopt_jac,
            uzr, uzstop, ifixed, ipsi, irev, thl, thu, stop, sp, parnames, unames, None,
            output_dir, str(stdout_path), irs=restart_point.label, isw=isw, ty=ty,
        )
    else:
        ctx = _multiprocessing_context()
        process = ctx.Process(
            target=_run_restart_in_subprocess,
            args=(
                func, settings, icu, restart_point.label, isw, stpnt, pvls, bcnd, icnd, fopt, uzr,
                ifixed, ipsi, irev, output_dir, str(stdout_path),
                jac, bcnd_jac, icnd_jac, fopt_jac, thl, thu, uzstop, stop, sp, parnames, unames, ty,
            ),
        )
        _run_process(process, output_dir)

        if process.exitcode != 0:
            message = stdout_path.read_text() if stdout_path.exists() else ""
            raise AutoError(
                f"Auto-07p exited with status {process.exitcode}.\n"
                f"Its raw output files were left in {output_dir} for inspection.\n"
                f"{message}",
                output_directory=output_dir,
            )

    try:
        result = _parsing.parse_fort7(pathlib.Path(output_dir) / "fort.7")
        if settings["ips"] in (_capi.IPS_PERIODIC_ORBIT, _capi.IPS_PARABOLIC_WAVE_TRAIN):
            # See run's own identical branch - IPS_PARABOLIC_WAVE_TRAIN
            # reuses periodic.f90's own machinery verbatim (same reasoning
            # as there), including its own fold-of-wave-train locus
            # continuation (auto/src/parabolic.f90's AUTOPE, CASE(12),
            # ITP==5 - the same ITP==5/restart-then-restart-again "two-
            # call" pattern general BVP's own fold-locus needs).
            orbits_by_label, metadata_by_label = _parsing.parse_fort8_periodic_orbits(
                pathlib.Path(output_dir) / "fort.8"
            )
            result = _parsing.attach_periodic_orbits(result, orbits_by_label, metadata_by_label)
        elif settings["ips"] in (
            _capi.IPS_GENERAL_BVP, _capi.IPS_GENERAL_BVP_WITH_FLOQUET_MULTIPLIERS,
            _capi.IPS_PARABOLIC_STATIONARY_STATE, _capi.IPS_PARABOLIC_TIME_EVOLUTION_PERIODIC,
            _capi.IPS_PARABOLIC_TIME_EVOLUTION,
        ):
            # See run's own identical branch - same format,
            # same reasoning, needed again here for a restarted locus
            # continuation (for example, continuing a fold-of-BVP curve in
            # two parameters - see
            # tests/test_general_bvp_restart.py) or a plain
            # branch extension (IPS_PARABOLIC_STATIONARY_STATE and its two
            # siblings never support a locus continuation at all - only
            # extending the same run further, ISW=1).
            solutions_by_label, metadata_by_label = _parsing.parse_fort8_boundary_value_solutions(
                pathlib.Path(output_dir) / "fort.8"
            )
            result = _parsing.attach_boundary_value_solutions(result, solutions_by_label, metadata_by_label)
        elif settings["ips"] == _capi.IPS_HOMCONT:
            # See run's own identical branch - same format,
            # same reasoning, needed again here for a restarted HomCont run
            # (continuing the same orbit family further, ISW=1 - HomCont's
            # own idiomatic restart shape, unlike the ISW=2 locus-
            # continuation restart every other problem type above uses).
            orbits_by_label, metadata_by_label = _parsing.parse_fort8_periodic_orbits(
                pathlib.Path(output_dir) / "fort.8"
            )
            result = _parsing.attach_homoclinic_orbits(result, orbits_by_label, metadata_by_label)
        elif settings["ips"] == _capi.IPS_OPTIMIZATION_OF_PERIODIC_SOLUTIONS:
            # fort.8 is in the same WRTBV8-based format IPS_PERIODIC_ORBIT's
            # own is (AUTOOP dispatches into the same shared AUTOBV driver),
            # but its own state is AP%NDIM=
            # 2*model_ndim (primal state followed by the adjoint/costate
            # system AUTOOP builds internally - see
            # IPS_OPTIMIZATION_OF_PERIODIC_SOLUTIONS's own docstring) -
            # attached as OptimalityOrbit, not BoundaryValueSolution or
            # PeriodicOrbit, precisely so that doubled, mixed primal+
            # adjoint vector is never silently presented as if it were the
            # model's own state (see OptimalityOrbit's own docstring). This
            # is also what makes restarting from a point this problem type
            # produces possible at all - in particular, Auto-07p's own
            # branch-switching onto the family with nonzero adjoint
            # variables (the manual's own "ops" demo Run 4).
            orbits_by_label, metadata_by_label = _parsing.parse_fort8_optimality_orbits(
                pathlib.Path(output_dir) / "fort.8"
            )
            result = _parsing.attach_optimality_orbits(result, orbits_by_label, metadata_by_label)
        else:
            tangents_by_label, metadata_by_label = _parsing.parse_fort8_algebraic_data(
                pathlib.Path(output_dir) / "fort.8"
            )
            result = _parsing.attach_algebraic_data(result, tangents_by_label, metadata_by_label)
        result = _attach_fort9_data(result, output_dir, settings)
        result = _apply_names(result, _read_resolved_icu(output_dir), parnames, unames)
    except Exception:
        # See run's own identical guard for why - Auto-07p itself
        # already succeeded by this point; only the parsing/naming
        # steps that follow are being protected here.
        if not keep_output:
            shutil.rmtree(output_dir, ignore_errors=True)
        raise

    if keep_output:
        result = dataclasses.replace(result, output_directory=output_dir)
    else:
        shutil.rmtree(output_dir)
    return result


def _run_in_subprocess(func, stpnt, settings, icu, pvls, bcnd, icnd, fopt, uzr, ifixed, ipsi, irev,
                        use_dat, output_dir, stdout_path, jac, bcnd_jac, icnd_jac, fopt_jac, thl, thu,
                        uzstop, stop, sp, parnames, unames):
    # Runs inside the child process only. Auto-07p writes its
    # diagnostic and progress text directly to Fortran unit 6 (the
    # process's real standard output, file descriptor 1) - not
    # through anything the parent could intercept as ordinary Python
    # output - so redirect file descriptors 1 and 2 to a file before
    # doing anything else.
    sys.stdout.flush()
    sys.stderr.flush()
    with open(stdout_path, "w") as captured:
        os.dup2(captured.fileno(), 1)
        os.dup2(captured.fileno(), 2)
        os.chdir(output_dir)
        _worker.run(
            func, stpnt, settings, icu, pvls=pvls, bcnd=bcnd, icnd=icnd, fopt=fopt, uzr=uzr,
            ifixed=ifixed, ipsi=ipsi, irev=irev, use_dat=use_dat,
            jac=jac, bcnd_jac=bcnd_jac, icnd_jac=icnd_jac, fopt_jac=fopt_jac,
            thl=thl, thu=thu, uzstop=uzstop, stop=stop, sp=sp, parnames=parnames, unames=unames,
        )


def _run_restart_in_subprocess(func, settings, icu, irs, isw, stpnt, pvls, bcnd, icnd, fopt, uzr,
                                ifixed, ipsi, irev, output_dir, stdout_path, jac, bcnd_jac, icnd_jac, fopt_jac,
                                thl, thu, uzstop, stop, sp, parnames, unames, ty):
    # See _run_in_subprocess above - identical reasoning, just driving
    # bifpy.auto._worker.restart instead of bifpy.auto._worker.run.
    sys.stdout.flush()
    sys.stderr.flush()
    with open(stdout_path, "w") as captured:
        os.dup2(captured.fileno(), 1)
        os.dup2(captured.fileno(), 2)
        os.chdir(output_dir)
        _worker.restart(
            func, settings, icu, irs, isw, stpnt=stpnt, pvls=pvls, bcnd=bcnd, icnd=icnd, fopt=fopt,
            uzr=uzr, ifixed=ifixed, ipsi=ipsi, irev=irev,
            jac=jac, bcnd_jac=bcnd_jac, icnd_jac=icnd_jac, fopt_jac=fopt_jac,
            thl=thl, thu=thu, uzstop=uzstop, stop=stop, sp=sp, parnames=parnames, unames=unames, ty=ty,
        )
