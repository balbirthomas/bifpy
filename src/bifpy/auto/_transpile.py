"""Turns a bifpy.auto model's own Python callbacks (func, stpnt, bcnd,
icnd, fopt, and their jac/bcnd_jac/icnd_jac/fopt_jac analytic-
derivative siblings - not pvls, see generate_equation_file's own
docstring for why) into real Fortran source bifpy.auto's
transpile=True native-execution fast path (bifpy.auto._process.run/
restart) compiles and links directly against auto/native/main.o and
lib/libbifpy.a, bypassing the interpreted ctypes/subprocess-callback
path entirely - see docs/TODO.md's own "Native-execution fast path"
entry for the full design this module implements.

The approach is symbolic tracing, not source-level (AST) translation:
each callback is called exactly once, with sympy.Symbol placeholders in
place of the numpy arrays a real numeric call would pass, and whatever
expression tree it builds and returns (or assigns in place, for stpnt)
is printed straight to Fortran via a sympy Fortran code printer. This
only works for a callback built entirely from ordinary arithmetic and
the transcendental functions _UFUNC_TO_SYMPY/_MATH_TO_SYMPY below
understand - a callback that branches on the runtime value of a
state/parameter component, mutates external state, or calls something
this module has no symbolic equivalent for raises TranspileError
immediately, with the underlying cause attached, rather than producing
silently-wrong Fortran. See AGENTS.md's own Design Principle section
and docs/TODO.md for why this tradeoff (a narrower set of callbacks
than a general Python-to-Fortran source transpiler could in principle
support, in exchange for a sharp, mechanical failure boundary and no
hand-written compiler of Python's own semantics) was chosen
deliberately.

**Analytic Jacobians (AUTO_JACOBIAN)**: exactly this symbolic
representation - a real sympy expression tree for func/bcnd/icnd/fopt,
not just a Python function that computes a number - is what makes an
*exact* analytic Jacobian available automatically, with no callback of
your own to write at all: pass generate_equation_file's own
jac/bcnd_jac/icnd_jac/fopt_jac parameters the module-level
AUTO_JACOBIAN sentinel (defined below, alongside the rest of the
``*_jac`` tracing machinery) instead of a callable, and sympy.diff derives
the derivative directly from the already-traced expression - see
AUTO_JACOBIAN's own module-level docstring for the full detail
(including why this is a capability unique to transpile=True: the
interpreted/ctypes path has no symbolic model to differentiate at
all). This was, concretely, the deciding reason symbolic tracing was
chosen as this module's whole approach over an AST-based Python-to-
Fortran transpiler in the first place - see docs/TODO.md's own
native-execution fast path entry for the full comparison.

Example:

    def func(state, parameters):
        x, y = state[0], state[1]
        return [y, -parameters[0]*x - y**3]

    def stpnt(state, parameters, t):
        state[0] = 0.0
        state[1] = 0.0
        parameters[0] = 1.0

    fortran_source = generate_equation_file(func, stpnt, ndim=2)

    # ... or, for an exact analytic Jacobian with no jac callback of
    # your own (settings["jac"] would be 1 on the run()/restart() call
    # this feeds, once wired through - see bifpy.auto._process):
    fortran_source = generate_equation_file(func, stpnt, ndim=2, jac=AUTO_JACOBIAN, icu=[1])

fortran_source is then ready to be written to a .f90 file and compiled
exactly the way auto/native/main.f90 itself is (see
bifpy.auto._process's own native-path plumbing).
"""

import contextlib
import math
import re

import numpy as np
import sympy
import sympy.printing.fortran

from bifpy.auto import _capi

# Matches a symbol built by _symbolic_array below - "u_3", "u0_1",
# "uold_2", "par_12" - so _FortranArrayPrinter can print it as Fortran
# array-element syntax (u(3), u0(1), uold(2), par(12)) rather than as a
# bare identifier. Tracing needs each state/parameter component to be
# its own distinct sympy Symbol (so ordinary sympy equality - used by
# _trace_stpnt_body to detect which entries a callback actually
# touched - works out of the box); this regex is what turns that back
# into the real FUNC/STPNT/BCND/ICND/FOPT array syntax at print time,
# without needing a fragile text-substitution pass over sympy's own
# printed output. The "_" delimiter (rather than gluing the prefix
# straight onto the digits, "u3") is deliberate: several of the
# array names this module ever needs (u, u0, u1, uold, udot, upold,
# par) are themselves prefixes of one another, so "u01" would be
# genuinely ambiguous (array "u", index 1? array "u0", index 1?)
# without a delimiter marking exactly where the name ends.
_INDEXED_SYMBOL_RE = re.compile(r"^([a-z][a-z0-9]*)_(\d+)$")


class _FortranArrayPrinter(sympy.printing.fortran.FCodePrinter):
    """sympy's own FCodePrinter, with two additions:

    - A Symbol named "<name>_<i>" (exactly what _symbolic_array below
      builds) prints as the Fortran array element <name>(i) instead of
      the bare identifier "u_3"/"par_12" sympy.fcode() would otherwise
      print - see _INDEXED_SYMBOL_RE's own comment for why tracing
      needs each component to be its own distinct Symbol in the first
      place. Every other symbol (in particular "t", stpnt's own
      normalized_time) prints exactly as sympy.fcode() already would.
    - A Float literal prints with enough digits to round-trip exactly
      as the IEEE-754 double it came from, not sympy's own default
      ~15-significant-digit rounding - see _print_Float's own
      docstring for why the default is not enough.
    """

    def _print_Symbol(self, expr):
        match = _INDEXED_SYMBOL_RE.match(expr.name)
        if match is None:
            return super()._print_Symbol(expr)
        array_name, index = match.groups()
        return f"{array_name}({index})"

    def _print_Float(self, expr):
        # sympy's own FCodePrinter._print_Float rounds to a fixed
        # number of significant decimal digits derived from its own
        # "precision" setting (15 by default) - confirmed directly
        # (repr(sympy.sympify(math.pi)) itself already shows only
        # "3.14159265358979", 15 digits, even though the underlying
        # mpf value is bit-exact) - too few to round-trip an arbitrary
        # IEEE-754 double exactly (a Python float, which is what every
        # numeric literal a traced callback embeds, e.g. math.pi or a
        # bare literal like 1.55, sympifies from - see _coerce). Using
        # Python's own repr() instead - the shortest decimal string
        # guaranteed to parse back to the exact same double, standard
        # since Python 3.1 - and reformatting it with a Fortran "d0"
        # double-precision exponent marker instead of "e"/no exponent
        # keeps every traced float literal bit-for-bit identical to
        # what the original Python callback actually computed with,
        # rather than a value rounded to ~15 significant digits.
        text = repr(float(expr))
        if "e" in text:
            mantissa, exponent = text.split("e")
            if "." not in mantissa:
                mantissa += ".0"
            return f"{mantissa}d{int(exponent)}"
        if "." not in text:
            text += ".0"
        return f"{text}d0"

    # sympy's own FCodePrinter has no _print_asinh/_print_acosh/
    # _print_atanh at all (confirmed directly: it raises
    # PrintMethodNotImplementedError for all three, regardless of the
    # "standard" setting passed to it - not a version-gating issue,
    # sympy just never implemented them for Fortran). Real Fortran
    # does have them, as of the 2008 standard, and gfortran supports
    # all three unconditionally by default (confirmed directly: a
    # bare, no-flags gfortran compile of ASINH/ACOSH/ATANH succeeds
    # and returns the right values) - exactly matching auto/Makefile's
    # own .f90.o rule, which passes no -std= flag at all. So this is a
    # sympy printing gap to work around, not a real Fortran capability
    # gap - print the intrinsic name directly rather than expanding
    # into the equivalent log()/sqrt() form (mathematically possible,
    # but a needless, harder-to-read detour when the target compiler
    # already provides the function itself).
    def _print_asinh(self, expr):
        return f"asinh({self._print(expr.args[0])})"

    def _print_acosh(self, expr):
        return f"acosh({self._print(expr.args[0])})"

    def _print_atanh(self, expr):
        return f"atanh({self._print(expr.args[0])})"


class TranspileError(Exception):
    """Raised when a bifpy.auto model callback cannot be symbolically
    traced into Fortran - bifpy.auto's transpile=True native-execution
    fast path is deliberately opt-in and fails loud, before compiling
    or running anything, rather than silently falling back to the
    interpreted ctypes path (see docs/TODO.md's own design notes on
    why). Always names which callback failed and, where the underlying
    cause is itself an exception (a callback branching on a symbolic
    value's runtime truth, calling a numpy function this module has no
    symbolic equivalent for, or any other ordinary Python error), that
    exception is chained on (raise ... from cause) so the real root
    cause is never hidden behind a generic message.
    """


# Maps a numpy ufunc's own __name__ to the sympy function it
# corresponds to - the set of transcendental/elementwise operations a
# traced callback may use on a symbolic state/parameter value, beyond
# the plain arithmetic operators (+, -, *, /, **, unary -) _Symbolic's
# own dunder methods already handle directly. Deliberately explicit
# and small rather than a blanket getattr(sympy, ufunc.__name__)
# fallback: an entry here is a concrete, verified claim that the two
# functions agree (same branch cuts, same domain conventions), not
# just that the names happen to match.
_UFUNC_TO_SYMPY = {
    "exp": sympy.exp,
    "log": sympy.log,
    "log2": lambda x: sympy.log(x, 2),
    "log10": lambda x: sympy.log(x, 10),
    "sqrt": sympy.sqrt,
    "sin": sympy.sin,
    "cos": sympy.cos,
    "tan": sympy.tan,
    "sinh": sympy.sinh,
    "cosh": sympy.cosh,
    "tanh": sympy.tanh,
    "arcsin": sympy.asin,
    "arccos": sympy.acos,
    "arctan": sympy.atan,
    "arcsinh": sympy.asinh,
    "arccosh": sympy.acosh,
    "arctanh": sympy.atanh,
    "arctan2": sympy.atan2,
    "absolute": sympy.Abs,
    "power": lambda x, y: x**y,
    "add": lambda x, y: x + y,
    "subtract": lambda x, y: x - y,
    "multiply": lambda x, y: x * y,
    "true_divide": lambda x, y: x / y,
    "negative": lambda x: -x,
    "positive": lambda x: x,
    "maximum": sympy.Max,
    "minimum": sympy.Min,
}


# Maps a Python math module function's own name to the sympy function
# it corresponds to - the math-module equivalent of _UFUNC_TO_SYMPY
# above, needed for a genuinely different reason: unlike a numpy
# ufunc, math.exp/math.sin/... give a custom object type no way at all
# to hook in symbolically. Every one of them is a thin C wrapper around
# PyFloat_AsDouble, which only ever tries __float__ - _Symbolic's own
# __float__ has no choice but to raise (see its own docstring), so
# math.exp(a_traced_value) fails outright with no possible workaround
# from _Symbolic's own side, confirmed directly (a plain object whose
# __float__ raises TypeError makes math.exp raise the same way,
# regardless of what else the object implements). _patched_math below
# is the only way around this: temporarily replacing each of these
# module-level functions, for the duration of one _trace() call only,
# with a wrapper that dispatches to sympy when any argument is a
# _Symbolic and to the real math function otherwise. This matters in
# practice, not just in principle - bifpy's own existing
# tests/test_general_bvp.py model calls math.exp, not np.exp.
_MATH_TO_SYMPY = {
    "exp": sympy.exp,
    "log": sympy.log,  # sympy.log(x)/sympy.log(x, base) already matches math.log's own one-or-two-argument form
    "log2": lambda x: sympy.log(x, 2),
    "log10": lambda x: sympy.log(x, 10),
    "sqrt": sympy.sqrt,
    "sin": sympy.sin,
    "cos": sympy.cos,
    "tan": sympy.tan,
    "sinh": sympy.sinh,
    "cosh": sympy.cosh,
    "tanh": sympy.tanh,
    "asin": sympy.asin,
    "acos": sympy.acos,
    "atan": sympy.atan,
    "atan2": sympy.atan2,
    "asinh": sympy.asinh,
    "acosh": sympy.acosh,
    "atanh": sympy.atanh,
    "pow": lambda x, y: x**y,
    "fabs": sympy.Abs,
}


def _wrap_math_function(original, sympy_fn):
    """Returns a replacement for one math module function: dispatches
    to sympy_fn (with every argument run through _coerce first) when
    any argument is a _Symbolic, otherwise calls original (the real
    math function) unchanged - see _patched_math's own docstring for
    where this is installed and why."""

    def wrapper(*args):
        if any(isinstance(a, _Symbolic) for a in args):
            return _Symbolic(sympy_fn(*(_coerce(a) for a in args)))
        return original(*args)

    return wrapper


@contextlib.contextmanager
def _patched_math():
    """Context manager that temporarily replaces every math module
    function _MATH_TO_SYMPY names with a wrapper that traces
    symbolically instead of raising - see _MATH_TO_SYMPY's own comment
    for why this is necessary at all (a numpy ufunc can be intercepted
    per-type via __array_ufunc__; a plain math module function
    fundamentally cannot). Always restores the original functions
    afterwards, even if the traced callback raises - a bare
    try/finally, not dependent on the caller doing anything special.

    This is a real, process-wide, if narrowly scoped, side effect for
    the duration of one _trace() call - not safe to rely on from a
    second thread concurrently tracing a different callback. bifpy's
    own transpile=True path never does this (each call runs inside its
    own dedicated subprocess, the same isolation bifpy.auto._worker's
    own gc.disable() already relies on for an analogous reason - see
    its own module docstring); a caller embedding this module
    differently must provide the same single-callback-at-a-time
    isolation itself.
    """
    originals = {name: getattr(math, name) for name in _MATH_TO_SYMPY}
    for name, sympy_fn in _MATH_TO_SYMPY.items():
        setattr(math, name, _wrap_math_function(originals[name], sympy_fn))
    try:
        yield
    finally:
        for name, original in originals.items():
            setattr(math, name, original)


def _coerce(value):
    """Returns value's own sympy expression: value.expr if value is a
    _Symbolic, otherwise sympy.sympify(value) (so an ordinary Python
    int/float a traced callback mixes in - e.g. "1 - x1" - sympifies
    the same way a bare literal anywhere else in a sympy expression
    does)."""
    return value.expr if isinstance(value, _Symbolic) else sympy.sympify(value)


class _Symbolic:
    """Wraps one sympy expression so it can stand in for a single
    numpy float inside a numpy dtype=object array, all the way through
    an ordinary bifpy.auto callback body - see this module's own
    docstring for why symbolic tracing needs this rather than passing
    bare sympy.Symbol objects directly.

    Plain arithmetic (+, -, *, /, **, unary -, abs) is supported
    directly via the dunder methods below, matching how a real numpy
    float already behaves in a callback. Anything a callback reaches
    via a numpy *function* instead (np.exp(x), np.sqrt(x), ...) goes
    through __array_ufunc__ instead - the protocol numpy itself calls
    (NEP 13) whenever a ufunc is applied to an operand of a type it
    does not know how to compute on directly, which is how numpy
    dispatches into this class regardless of whether the _Symbolic
    value sits inside a dtype=object array or is passed bare. Both
    paths raise TranspileError for anything not on the explicit
    supported list (comparison/rich equality, bool()/float()
    conversion, or a numpy ufunc with no entry in _UFUNC_TO_SYMPY) -
    the callback shapes docs/TODO.md's own design already excludes
    (runtime control flow, side effects, or anything else this module
    cannot turn into a closed-form expression).
    """

    __slots__ = ("expr",)
    __array_priority__ = 1000  # ensure numpy defers to this class rather than trying its own elementwise loop first

    def __init__(self, expr):
        self.expr = sympy.sympify(expr)

    def __repr__(self):
        return f"_Symbolic({self.expr!r})"

    def __array_ufunc__(self, ufunc, method, *inputs, **kwargs):
        if method != "__call__":
            raise TranspileError(
                f"cannot transpile a callback that calls numpy's {ufunc.__name__}.{method} - "
                f"only a plain elementwise ufunc call is supported"
            )
        sympy_fn = _UFUNC_TO_SYMPY.get(ufunc.__name__)
        if sympy_fn is None:
            raise TranspileError(
                f"cannot transpile a callback that calls numpy's {ufunc.__name__} - "
                f"no symbolic equivalent is registered for it (see "
                f"bifpy.auto._transpile._UFUNC_TO_SYMPY for the supported list)"
            )
        return _Symbolic(sympy_fn(*(_coerce(v) for v in inputs)))

    def __add__(self, other):
        return _Symbolic(self.expr + _coerce(other))

    def __radd__(self, other):
        return _Symbolic(_coerce(other) + self.expr)

    def __sub__(self, other):
        return _Symbolic(self.expr - _coerce(other))

    def __rsub__(self, other):
        return _Symbolic(_coerce(other) - self.expr)

    def __mul__(self, other):
        return _Symbolic(self.expr * _coerce(other))

    def __rmul__(self, other):
        return _Symbolic(_coerce(other) * self.expr)

    def __truediv__(self, other):
        return _Symbolic(self.expr / _coerce(other))

    def __rtruediv__(self, other):
        return _Symbolic(_coerce(other) / self.expr)

    def __pow__(self, other):
        return _Symbolic(self.expr ** _coerce(other))

    def __rpow__(self, other):
        return _Symbolic(_coerce(other) ** self.expr)

    def __neg__(self):
        return _Symbolic(-self.expr)

    def __pos__(self):
        return self

    def __abs__(self):
        return _Symbolic(sympy.Abs(self.expr))

    # A rich comparison (<, <=, >, >=, ==, !=) builds a sympy Relational,
    # exactly like the arithmetic dunders above build an ordinary
    # expression - it does not fail here. The failure instead happens
    # one step later, at __bool__ (Python calling bool() on the result -
    # what an "if"/"while" condition, or and/or/not, always does), with
    # this class's own clear TranspileError rather than a raw sympy
    # "cannot determine truth value of Relational" TypeError. Without
    # these, "state[0] > 0" would instead fail immediately with a
    # generic "'>' not supported between instances of ..." TypeError -
    # still correctly rejected (any exception here still becomes a
    # TranspileError, via _trace's own try/except), just with a less
    # specific message pointing less directly at the real cause.
    def __lt__(self, other):
        return _Symbolic(sympy.Lt(self.expr, _coerce(other)))

    def __le__(self, other):
        return _Symbolic(sympy.Le(self.expr, _coerce(other)))

    def __gt__(self, other):
        return _Symbolic(sympy.Gt(self.expr, _coerce(other)))

    def __ge__(self, other):
        return _Symbolic(sympy.Ge(self.expr, _coerce(other)))

    def __eq__(self, other):
        return _Symbolic(sympy.Eq(self.expr, _coerce(other)))

    def __ne__(self, other):
        return _Symbolic(sympy.Ne(self.expr, _coerce(other)))

    def __hash__(self):
        return hash(self.expr)

    def __float__(self):
        raise TranspileError(
            "cannot transpile a callback that converts a symbolic state/parameter "
            "value to a plain float - this always means the callback's own control "
            "flow (an if/while condition, or a call to something that needs a "
            "concrete number, like round() or a plain Python min()/max()) depends on "
            "the runtime value of a state variable or parameter, which transpile=True "
            "does not support (see bifpy.auto._transpile's own module docstring)"
        )

    def __bool__(self):
        raise TranspileError(
            "cannot transpile a callback whose control flow (an if/while condition, "
            "or a boolean test on a state/parameter value or an expression built from "
            "one) depends on the runtime value of a state variable or parameter - "
            "transpile=True only supports a callback that always performs the same "
            "sequence of arithmetic operations regardless of the numbers involved "
            "(see bifpy.auto._transpile's own module docstring)"
        )


def _symbol_name(prefix, index):
    """Returns the sympy Symbol name _symbolic_array below uses for
    entry index (1-based) of the array named prefix - see
    _INDEXED_SYMBOL_RE's own comment for why a "_" delimiter separates
    the two. Shared with _trace_stpnt_body, which needs to rebuild the
    same name to test whether stpnt left a given entry untouched."""
    return f"{prefix}_{index}"


def _symbolic_array(count, prefix):
    """Returns a fresh numpy dtype=object array of count _Symbolic-
    wrapped sympy symbols, named prefix_1, prefix_2, ..., prefix_count
    (1-based, matching Auto-07p's own U(*)/PAR(*) numbering - see
    bifpy.auto._capi's own reserved-index constants) - the placeholder
    a traced callback receives in place of a real numpy array of
    floats."""
    return np.array(
        [_Symbolic(sympy.Symbol(_symbol_name(prefix, i), real=True)) for i in range(1, count + 1)],
        dtype=object,
    )


def _trace(callback_name, callback, *args):
    """Calls ``callback(*args)`` and returns whatever it returns, with any
    exception raised along the way - a TranspileError raised directly
    by _Symbolic above, or any other ordinary Python exception a
    callback's own body might raise for an unrelated reason (a
    TypeError from indexing past an array's own end, an AttributeError
    from a typo, ...) - re-raised as a single TranspileError naming
    callback_name, chained onto the original via "raise ... from" so
    the real underlying cause is always still visible.

    This is the one place bifpy.auto's transpile=True path decides
    whether a given callback is transpilable at all: success here
    means callback is built entirely from operations this module
    understands symbolically; any exception means it is not, and the
    whole call fails here, before anything is compiled or run (see
    this module's own docstring, and bifpy.auto._process.run/restart's
    own docstrings, for why a partial/best-effort transpilation is
    never attempted instead).

    Runs inside _patched_math() - see its own docstring - so a
    callback using math.exp/math.sin/... (bifpy's own
    tests/test_general_bvp.py model does exactly this) traces the same
    way one using np.exp/np.sin/... already does via _Symbolic's own
    __array_ufunc__.
    """
    try:
        with _patched_math():
            return callback(*args)
    except TranspileError:
        raise
    except Exception as cause:
        raise TranspileError(
            f"could not transpile {callback_name}: {cause}"
        ) from cause


def _fortran_assignment(target, expr):
    """Returns one Fortran assignment statement, target = expr,
    printed via sympy.fcode() (free-form, Fortran95) so every
    expression in a generated equation file is Auto-07p's own real
    Fortran syntax, not a hand-rolled string translation of sympy's
    printed form. target is written exactly as given (e.g. "f(1)" or
    "dfdu(2,1)"); expr is coerced through _coerce first, so this
    accepts either a raw sympy expression or a _Symbolic value
    directly (whichever a callback happened to return for that
    component - see generate_equation_file's own docstring).

    Every argument this module ever traces a callback with is declared
    a real sympy Symbol (see _symbolic_array), so sympy can always
    determine whether a resulting expression built purely from real
    inputs is itself real - raises TranspileError if it provably is
    not (expr.is_real is False, not just falsy: sympy leaves is_real
    as None, not False, whenever it genuinely cannot decide, and that
    ambiguous case is not rejected here). This exists specifically
    because a bare Python complex literal (1j) sympifies straight
    through to sympy.I with no error at all - unlike cmath's own
    functions, which fail during tracing itself the same way math's do
    (see _MATH_TO_SYMPY's own comment) - and would otherwise print as
    a Fortran CMPLX(...) constructor silently mixed into an assignment
    Auto-07p's own FUNC/BCND/ICND/FOPT all declare DOUBLE PRECISION,
    either a confusing compiler error or, worse, an imaginary part
    silently discarded at runtime instead. Auto-07p's own continuation
    state is real-valued throughout (no problem type bifpy supports
    lets a model return a complex residual), so this is a real
    restriction, not just a current limitation of this module.
    """
    expr = _coerce(expr)
    if expr.is_real is False:
        raise TranspileError(
            f"could not transpile a callback: {target} = {expr} is not real-valued - "
            f"every Auto-07p callback (func, stpnt, bcnd, icnd, fopt) must return real "
            f"numbers, matching the real DOUBLE PRECISION arrays Auto-07p's own Fortran "
            f"engine works with throughout - a complex intermediate value (from a bare "
            f"Python complex literal, e.g. 1j, mixed into an otherwise real expression) "
            f"is never valid here, transpile=True or not"
        )
    printer = _FortranArrayPrinter({"source_format": "free", "standard": 95})
    return printer.doprint(expr, assign_to=target)


def _trace_func_equations(func, ndim):
    """Traces func (see bifpy.auto._worker's own module docstring for
    the real func(state, parameters) -> equations convention) and
    returns its ndim raw sympy expressions (equations[i] is F's own
    i-th equation, 0-based here - callers needing Fortran text use
    _trace_func_body instead; callers needing to differentiate this
    expression tree further - AUTO_JACOBIAN's own auto-derived jac,
    see _auto_derive_jac - use this function directly, since
    differentiating already-printed Fortran text is not a thing).

    parameters is always NPARX long (bifpy.auto._capi.NPARX),
    regardless of how many of them the model actually uses -
    matching func's own real convention exactly, so a callback
    indexing parameters anywhere up to that length traces the same way
    a real numeric call would let it run.
    """
    state = _symbolic_array(ndim, "u")
    parameters = _symbolic_array(_capi.NPARX, "par")
    equations = _trace("func", func, state, parameters)
    equations = list(equations)
    if len(equations) != ndim:
        raise TranspileError(
            f"could not transpile func: it returned {len(equations)} equation(s), "
            f"but ndim={ndim} - func must return exactly one equation per state "
            f"variable, matching bifpy.auto._worker's own func(state, parameters) "
            f"-> equations convention"
        )
    return [_coerce(value) for value in equations]


def _trace_func_body(func, ndim):
    """Returns a list of ndim Fortran assignment statements for F(1),
    F(2), ..., F(ndim) - the body of the generated FUNC subroutine's
    own equations block - printed from _trace_func_equations's own raw
    expressions."""
    equations = _trace_func_equations(func, ndim)
    return [_fortran_assignment(f"f({i})", value) for i, value in enumerate(equations, start=1)]


def _trace_stpnt_body(stpnt, ndim, stpnt_state_length=None):
    """Traces stpnt (see bifpy.auto._worker's own module docstring for
    the real stpnt(state, parameters, normalized_time) convention -
    sets the starting point in place, rather than returning it) and
    returns a list of Fortran assignment statements for U(i)/PAR(j),
    one per state/parameter entry stpnt actually assigned into - not
    all ndim/NPARX of them, matching how a real hand-written STPNT
    demo file only ever states the entries it actually sets.

    stpnt may be None (bifpy.auto._process.restart's own stpnt is
    optional - Auto-07p reads the starting point back from the
    restart file directly for most restarts, see restart's own
    docstring for the one exception) - matching bcnd/icnd/fopt/pvls's
    own established "None means an empty stub" convention elsewhere in
    this module: returns an empty list (an empty STPNT subroutine,
    Auto-07p's own real convention for "this equation file has nothing
    useful to put here").

    stpnt_state_length, when given, overrides ndim for the length of
    the state array stpnt itself is traced with - not always the same
    as func's own ndim, matching a real asymmetry in Auto-07p's own
    dispatch for two problem-type families (see _worker.py's own
    module docstring for both, and generate_equation_file's own
    docstring for where the caller is expected to compute this):
    settings["ips"] == IPS_OPTIMIZATION calls STPNT with one entry
    more than func/fopt's own (a Lagrange-multiplier-style internal
    slot Auto-07p itself overwrites immediately after, confirmed
    directly - auto/src/optimization.f90's own STPNPO/AUTOOP setup),
    and every one of the five parabolic-PDE sub-modes
    (IPS_PARABOLIC_WAVES/_WAVE_TRAIN/_TIME_EVOLUTION_PERIODIC/
    _TIME_EVOLUTION/_STATIONARY_STATE) doubles it, confirmed directly
    from auto/src/parabolic.f90's own AUTOPE ("NDIM = 2*NDIM" -
    unconditional for all five, before its own per-problem-type
    dispatch even begins). The ctypes/interpreted path (bifpy.auto._worker's
    own _make_stpnt_trampoline) never needs to know this ahead of
    time - it just sizes state from whatever real ndim value Auto-07p's
    own STPNT_C call happens to pass at runtime, already correctly
    doubled/extended by that point - but this module has no such
    runtime signal available: it must decide stpnt's own array length
    in Python, before generating (let alone running) any Fortran at
    all, so it needs to be told explicitly instead.

    Tracing stpnt with too short an array (the ndim-only default,
    wrong for a model that actually touches the extra entry/entries)
    fails cleanly with an ordinary Python IndexError, wrapped by
    _trace into a TranspileError - not a silent wrong answer or an
    out-of-bounds Fortran write, since this is a Python-level tracing
    concern, resolved entirely before any Fortran is even generated.

    normalized_time is traced as a fresh symbol too (not a concrete
    0.0), so this same tracer works unchanged for a periodic-orbit
    stpnt that varies its guess across the mesh (see _worker's own
    docstring for that case) - Auto-07p's own real STPNT still only
    ever receives a genuine runtime T value when the generated Fortran
    actually executes, so nothing is lost by tracing symbolically here
    regardless of whether a given problem type ever varies it.
    """
    if stpnt is None:
        return []
    state = _symbolic_array(stpnt_state_length if stpnt_state_length is not None else ndim, "u")
    parameters = _symbolic_array(_capi.NPARX, "par")
    t = _Symbolic(sympy.Symbol("t", real=True))
    _trace("stpnt", stpnt, state, parameters, t)

    lines = []
    for i, value in enumerate(state, start=1):
        if isinstance(value, _Symbolic) and value.expr == sympy.Symbol(_symbol_name("u", i), real=True):
            continue  # stpnt never touched this entry
        lines.append(_fortran_assignment(f"u({i})", value))
    for j, value in enumerate(parameters, start=1):
        if isinstance(value, _Symbolic) and value.expr == sympy.Symbol(_symbol_name("par", j), real=True):
            continue  # stpnt never touched this entry
        lines.append(_fortran_assignment(f"par({j})", value))
    return lines


def _trace_bcnd_equations(bcnd, ndim, nbc):
    """Traces bcnd (see bifpy.auto._worker's own module docstring for
    the real bcnd(state_at_left, state_at_right, parameters) ->
    boundary_residuals convention - only meaningful for a general
    boundary value problem, settings["nbc"] > 0) and returns its nbc
    raw sympy expressions - see _trace_func_equations's own docstring
    for why callers needing Fortran text or a further derivative use
    this rather than _trace_bcnd_body directly.
    """
    state_at_left = _symbolic_array(ndim, "u0")
    state_at_right = _symbolic_array(ndim, "u1")
    parameters = _symbolic_array(_capi.NPARX, "par")
    residuals = list(_trace("bcnd", bcnd, state_at_left, state_at_right, parameters))
    if len(residuals) != nbc:
        raise TranspileError(
            f"could not transpile bcnd: it returned {len(residuals)} residual(s), "
            f"but settings['nbc']={nbc} - bcnd must return exactly one residual per "
            f"boundary condition, matching bifpy.auto._worker's own bcnd(state_at_left, "
            f"state_at_right, parameters) -> boundary_residuals convention"
        )
    return [_coerce(value) for value in residuals]


def _trace_bcnd_body(bcnd, ndim, nbc):
    """Returns a list of nbc Fortran assignment statements for FB(1),
    ..., FB(nbc) - the body of the generated BCND subroutine's own
    residuals block - printed from _trace_bcnd_equations's own raw
    expressions."""
    residuals = _trace_bcnd_equations(bcnd, ndim, nbc)
    return [_fortran_assignment(f"fb({i})", value) for i, value in enumerate(residuals, start=1)]


def _trace_icnd_equations(icnd, ndim, nint):
    """Traces icnd (see bifpy.auto._worker's own module docstring for
    the real icnd(state, state_at_previous_step, tangent,
    tangent_at_previous_step, parameters) -> integrand_values
    convention - only meaningful for a general boundary value problem
    with integral constraints, settings["nint"] > 0) and returns its
    nint raw sympy expressions - see _trace_func_equations's own
    docstring for why callers needing Fortran text or a further
    derivative use this rather than _trace_icnd_body directly.

    state_at_previous_step/tangent/tangent_at_previous_step (Auto-07p's
    own UOLD/UDOT/UPOLD) trace as their own fresh symbols, exactly like
    state itself - a real integral phase condition (see icnd's own
    docstring in _worker.py) genuinely needs to build an expression out
    of all four together, e.g. sum((state - state_at_previous_step) *
    tangent_at_previous_step), which traces and prints the same way any
    other closed-form expression here does.
    """
    state = _symbolic_array(ndim, "u")
    state_at_previous_step = _symbolic_array(ndim, "uold")
    tangent = _symbolic_array(ndim, "udot")
    tangent_at_previous_step = _symbolic_array(ndim, "upold")
    parameters = _symbolic_array(_capi.NPARX, "par")
    integrands = list(_trace(
        "icnd", icnd, state, state_at_previous_step, tangent, tangent_at_previous_step, parameters
    ))
    if len(integrands) != nint:
        raise TranspileError(
            f"could not transpile icnd: it returned {len(integrands)} integrand value(s), "
            f"but settings['nint']={nint} - icnd must return exactly one value per "
            f"integral constraint, matching bifpy.auto._worker's own icnd(state, "
            f"state_at_previous_step, tangent, tangent_at_previous_step, parameters) -> "
            f"integrand_values convention"
        )
    return [_coerce(value) for value in integrands]


def _trace_icnd_body(icnd, ndim, nint):
    """Returns a list of nint Fortran assignment statements for FI(1),
    ..., FI(nint) - the body of the generated ICND subroutine's own
    integrands block - printed from _trace_icnd_equations's own raw
    expressions."""
    integrands = _trace_icnd_equations(icnd, ndim, nint)
    return [_fortran_assignment(f"fi({i})", value) for i, value in enumerate(integrands, start=1)]


def _trace_fopt_equation(fopt, ndim):
    """Traces fopt (see bifpy.auto._worker's own module docstring for
    the real fopt(state, parameters) -> objective_value convention -
    only meaningful for an optimization problem,
    settings["ips"] == bifpy.auto._capi.IPS_OPTIMIZATION) and returns
    its single raw sympy expression - see _trace_func_equations's own
    docstring for why callers needing Fortran text or a further
    derivative use this rather than _trace_fopt_body directly.
    """
    state = _symbolic_array(ndim, "u")
    parameters = _symbolic_array(_capi.NPARX, "par")
    objective = _trace("fopt", fopt, state, parameters)
    return _coerce(objective)


def _trace_fopt_body(fopt, ndim):
    """Returns a single-element list holding one Fortran assignment
    statement for FS, the generated FOPT subroutine's own objective
    value - printed from _trace_fopt_equation's own raw expression."""
    return [_fortran_assignment("fs", _trace_fopt_equation(fopt, ndim))]


def _as_matrix(callback_name, value, rows, cols, description):
    """Converts value (whatever a ``*_jac`` callback returned for one of
    its two halves - a nested sequence, or a real numpy array of
    _Symbolic/plain-number entries) into a plain rows-by-cols list of
    lists, raising TranspileError naming callback_name and description
    if its shape does not match exactly. Shared by every ``*_jac`` tracer
    below, since jac/bcnd_jac/icnd_jac/fopt_jac all return one or two
    matrix/vector-shaped halves following this exact convention (see
    bifpy.auto._worker's own module docstring)."""
    try:
        matrix = np.asarray(value, dtype=object)
    except Exception as cause:
        raise TranspileError(
            f"could not transpile {callback_name}: its own {description} could not be "
            f"interpreted as a nested sequence at all ({cause})"
        ) from cause
    if matrix.shape != (rows, cols):
        raise TranspileError(
            f"could not transpile {callback_name}: its own {description} has shape "
            f"{matrix.shape}, expected ({rows}, {cols})"
        )
    return matrix.tolist()


class _AutoJacobian:
    """The type of AUTO_JACOBIAN, this module's own sentinel - see
    AUTO_JACOBIAN's own module-level comment for what it means and
    why it exists. A dedicated class (rather than a plain object())
    purely so an accidental repr() of it in an error message or a
    debugger reads as "AUTO_JACOBIAN", not "<object object at
    0x...>"."""

    def __repr__(self):
        return "AUTO_JACOBIAN"


AUTO_JACOBIAN = _AutoJacobian()
"""Pass this - instead of a callable - as jac/bcnd_jac/icnd_jac/
fopt_jac (to bifpy.auto.run/restart's own transpile=True path; or
directly to generate_equation_file below) to have the analytic
derivative pairing with func/bcnd/icnd/fopt derived automatically via
sympy, straight from that callback's own already-traced expression
tree (sympy.diff - exact symbolic differentiation, not a finite-
difference approximation), rather than requiring a hand-written
jac/bcnd_jac/icnd_jac/fopt_jac callback of your own.

This is genuinely new capability specific to transpile=True, not a
transpiled equivalent of something the interpreted/ctypes path already
does: bifpy.auto's own interpreted path has no symbolic representation
of a model to differentiate at all, so jac and friends are always
required there whenever settings["jac"] is nonzero, with no auto
option (see bifpy.auto._process.run's own docstring) - this sentinel
is meaningless, and rejected, anywhere other than transpile=True. It
is exactly this capability (an exact analytic Jacobian without a
caller needing to hand-derive and transcribe one) that made symbolic
tracing via sympy the chosen transpilation approach over an AST-based
one in the first place (see docs/TODO.md's own native-execution fast
path entry) - a caller who supplies AUTO_JACOBIAN never risks the
classic hand-transcription bug this project's own AGENTS.md warns
about elsewhere (a hand-typed analytic Jacobian silently disagreeing
with its own equations after one of them is later edited), since the
derivative is always recomputed fresh from whatever func/bcnd/icnd/
fopt actually says right now.

Passing an explicit callable instead of AUTO_JACOBIAN always still
works exactly as documented on _trace_jac_body/_trace_bcnd_jac_body/
_trace_icnd_jac_body/_trace_fopt_jac_body's own docstrings - this
sentinel only replaces the alternative of writing that callable
yourself, it does not change what a callable you do supply means or
how it is traced.
"""


def _differentiate(equation, symbols):
    """Returns [sympy.diff(equation, s) for s in symbols] - the one
    building block every _auto_derive_* function below is written in
    terms of. sympy.diff never fails on an expression that was itself
    successfully traced (differentiation, unlike tracing a callback's
    own arbitrary Python code, is total over the closed-form
    expressions this module ever produces) - so, unlike every other
    TranspileError-raising step in this module, auto-derivation itself
    introduces no new way for transpile=True to fail."""
    return [sympy.diff(equation, s) for s in symbols]


def _icu_symbols(icu):
    """Returns the real sympy Symbol each entry of icu (the model's
    own, already-resolved list of real 1-based PAR(*) indices - never
    a str name; resolving those is the caller's own job, before this
    module ever sees icu - see generate_equation_file's own docstring)
    corresponds to, in order - what _auto_derive_* functions below
    differentiate a traced equation against for its own icu-derivative
    half, the same par_<i> Symbol _symbolic_array itself would have
    built for PAR(i)."""
    return [sympy.Symbol(_symbol_name("par", index), real=True) for index in icu]


def _auto_derive_jac(equations, ndim, icu):
    """The AUTO_JACOBIAN equivalent of tracing a real jac callback -
    see _trace_jac_body's own docstring for the shape this returns
    (state_derivative_lines, icu_derivative_lines) and why. equations
    is func's own already-traced list of ndim raw sympy expressions
    (_trace_func_equations's own return value - reused directly, not
    retraced, so the Jacobian is always of the exact same expressions
    FUNC's own F(i) prints, never a second, potentially-inconsistent
    trace of func)."""
    u_symbols = [sympy.Symbol(_symbol_name("u", j), real=True) for j in range(1, ndim + 1)]
    icu_symbols = _icu_symbols(icu)
    state_lines = [
        _fortran_assignment(f"dfdu({i + 1},{j + 1})", derivative)
        for i, equation in enumerate(equations)
        for j, derivative in enumerate(_differentiate(equation, u_symbols))
    ]
    icu_lines = [
        _fortran_assignment(f"dfdp({i + 1},{icu[k]})", derivative)
        for i, equation in enumerate(equations)
        for k, derivative in enumerate(_differentiate(equation, icu_symbols))
    ]
    return state_lines, icu_lines


def _trace_jac_body(func_equations, ndim, icu, jac):
    """Returns a pair (state_derivative_lines, icu_derivative_lines) of
    Fortran assignment-statement lists for FUNC's own analytic
    derivative: the first for DFDU(i,j) = d F(i)/d U(j), i,j = 1..ndim;
    the second for DFDP(i, icu[k]) = d F(i)/d PAR(icu[k]), i = 1..ndim,
    k = 1..len(icu) - Auto-07p's own real column convention for a
    parameter-derivative buffer (confirmed directly from real, hand-
    written analytic-Jacobian demo source, e.g. auto/demos/abcb/
    abcb.f90's own FUNC: DFDP(1,1)...DFDP(1,5), every column the
    literal, real PAR(*) index, known at Fortran-generation time here
    since icu is already fully resolved by this point - never a
    runtime ICP(k) lookup. That distinction is invisible for an
    ordinary continuation, where Auto-07p always calls FUNC with its
    own ICP dummy argument equal to icu itself, in the same order, so
    ICP(k) and icu[k] read the same value either way - but it is not
    invisible for a special-point-locus restart (ISW=2/3): Auto-07p's
    own extended-system wrapper (e.g. auto/src/periodic.f90's FNPLF/
    FFPL, for a fold-of-cycles locus) folds a raw DFDP column straight
    into the extended system's own residual, not just its Jacobian,
    and a wrong column there degrades Newton's own iteration from
    quadratic convergence to none at all, rather than raising any
    error - this was found and fixed exactly that way, converting the
    chemical_reaction_chain_limit_cycle_locus_continuation.py (abcb)
    example to transpile=True). Kept as two separate lists,
    rather than one combined body, so generate_equation_file/
    _bcnd_subroutine/_icnd_subroutine/_fopt_subroutine can insert
    Auto-07p's own real IJAC guard between them (a state-derivative-
    only call, IJAC==1, must never touch the parameter-derivative
    columns at all - see this module's own module docstring for why
    that is a real, previously-confirmed crash risk, not just an
    unnecessary write) exactly the way a real analytic-Jacobian demo
    file's own hand-written FUNC does.

    jac is either AUTO_JACOBIAN (derive via _auto_derive_jac, from
    func_equations - func's own already-traced list of ndim raw sympy
    expressions, see _trace_func_equations) or a real jac callable
    (see bifpy.auto._worker's own module docstring for its real
    jac(state, parameters) -> (d_equations_d_state, d_equations_d_icu)
    convention), traced the same way func_equations itself already
    was - func_equations goes unused in that case, since a
    caller-supplied jac is trusted and used exactly as given, never
    silently replaced by an auto-derived one.

    icu is the model's own real, already-resolved list of PAR(*)
    indices (never str names - see generate_equation_file's own
    docstring) - the real Fortran subroutine only ever needs
    derivatives with respect to those, never every one of
    settings["npar"] parameters (see _worker.py's own module docstring
    for why: Auto-07p's own SBVFUN/BCNI/ICNI/FOPI never read any other
    DFDP/DBC/DINT column).
    """
    if jac is AUTO_JACOBIAN:
        return _auto_derive_jac(func_equations, ndim, icu)

    nicu = len(icu)
    state = _symbolic_array(ndim, "u")
    parameters = _symbolic_array(_capi.NPARX, "par")
    d_state, d_icu = _trace("jac", jac, state, parameters)
    d_state = _as_matrix("jac", d_state, ndim, ndim, "d_equations_d_state")
    d_icu = _as_matrix("jac", d_icu, ndim, nicu, "d_equations_d_icu")

    state_lines = [
        _fortran_assignment(f"dfdu({i + 1},{j + 1})", d_state[i][j])
        for i in range(ndim) for j in range(ndim)
    ]
    icu_lines = [
        _fortran_assignment(f"dfdp({i + 1},{icu[k]})", d_icu[i][k])
        for i in range(ndim) for k in range(nicu)
    ]
    return state_lines, icu_lines


def _auto_derive_bcnd_jac(residuals, ndim, icu):
    """The AUTO_JACOBIAN equivalent of tracing a real bcnd_jac callback
    - see _trace_bcnd_jac_body's own docstring for the shape this
    returns and why. residuals is bcnd's own already-traced list of
    nbc raw sympy expressions (_trace_bcnd_equations's own return
    value)."""
    u0_symbols = [sympy.Symbol(_symbol_name("u0", j), real=True) for j in range(1, ndim + 1)]
    u1_symbols = [sympy.Symbol(_symbol_name("u1", j), real=True) for j in range(1, ndim + 1)]
    icu_symbols = _icu_symbols(icu)
    state_lines = [
        _fortran_assignment(f"dbc({i + 1},{j + 1})", derivative)
        for i, residual in enumerate(residuals)
        for j, derivative in enumerate(_differentiate(residual, u0_symbols))
    ] + [
        _fortran_assignment(f"dbc({i + 1},{ndim + j + 1})", derivative)
        for i, residual in enumerate(residuals)
        for j, derivative in enumerate(_differentiate(residual, u1_symbols))
    ]
    icu_lines = [
        _fortran_assignment(f"dbc({i + 1},{2 * ndim + icu[k]})", derivative)
        for i, residual in enumerate(residuals)
        for k, derivative in enumerate(_differentiate(residual, icu_symbols))
    ]
    return state_lines, icu_lines


def _trace_bcnd_jac_body(bcnd_residuals, ndim, nbc, icu, bcnd_jac):
    """Returns a pair (state_derivative_lines, icu_derivative_lines) -
    see _trace_jac_body's own docstring for the general shape this
    follows (including why the icu-derivative columns are the
    literal, real PAR(*) index, never a runtime ICP(k) lookup); the
    one genuine difference is BCND's own DBC has two state-derivative
    blocks, not one (U0 and U1 are two independent arguments, not a
    single state array), occupying columns [1:ndim] and [ndim+1:2*ndim]
    respectively, with the icu-derivative columns starting only after
    both (at 2*ndim+icu[k]).

    bcnd_jac is either AUTO_JACOBIAN (derive via _auto_derive_bcnd_jac,
    from bcnd_residuals - bcnd's own already-traced list of nbc raw
    sympy expressions, see _trace_bcnd_equations) or a real bcnd_jac
    callable (see bifpy.auto._worker's own module docstring for its
    real bcnd_jac(state_at_left, state_at_right, parameters) ->
    (d_residuals_d_state_at_left, d_residuals_d_state_at_right,
    d_residuals_d_icu) convention) - bcnd_residuals goes unused in
    that case, the same way _trace_jac_body's own func_equations does.
    """
    if bcnd_jac is AUTO_JACOBIAN:
        return _auto_derive_bcnd_jac(bcnd_residuals, ndim, icu)

    nicu = len(icu)
    state_at_left = _symbolic_array(ndim, "u0")
    state_at_right = _symbolic_array(ndim, "u1")
    parameters = _symbolic_array(_capi.NPARX, "par")
    d_left, d_right, d_icu = _trace("bcnd_jac", bcnd_jac, state_at_left, state_at_right, parameters)
    d_left = _as_matrix("bcnd_jac", d_left, nbc, ndim, "d_residuals_d_state_at_left")
    d_right = _as_matrix("bcnd_jac", d_right, nbc, ndim, "d_residuals_d_state_at_right")
    d_icu = _as_matrix("bcnd_jac", d_icu, nbc, nicu, "d_residuals_d_icu")

    state_lines = [
        _fortran_assignment(f"dbc({i + 1},{j + 1})", d_left[i][j])
        for i in range(nbc) for j in range(ndim)
    ] + [
        _fortran_assignment(f"dbc({i + 1},{ndim + j + 1})", d_right[i][j])
        for i in range(nbc) for j in range(ndim)
    ]
    icu_lines = [
        _fortran_assignment(f"dbc({i + 1},{2 * ndim + icu[k]})", d_icu[i][k])
        for i in range(nbc) for k in range(nicu)
    ]
    return state_lines, icu_lines


def _auto_derive_icnd_jac(integrands, ndim, icu):
    """The AUTO_JACOBIAN equivalent of tracing a real icnd_jac callback
    - see _trace_icnd_jac_body's own docstring for the shape this
    returns and why. integrands is icnd's own already-traced list of
    nint raw sympy expressions (_trace_icnd_equations's own return
    value) - only ever differentiated against state (u_symbols), never
    state_at_previous_step/tangent/tangent_at_previous_step, matching
    icnd_jac's own real convention exactly (see _trace_icnd_jac_body's
    own docstring)."""
    u_symbols = [sympy.Symbol(_symbol_name("u", j), real=True) for j in range(1, ndim + 1)]
    icu_symbols = _icu_symbols(icu)
    state_lines = [
        _fortran_assignment(f"dint({i + 1},{j + 1})", derivative)
        for i, integrand in enumerate(integrands)
        for j, derivative in enumerate(_differentiate(integrand, u_symbols))
    ]
    icu_lines = [
        _fortran_assignment(f"dint({i + 1},{ndim + icu[k]})", derivative)
        for i, integrand in enumerate(integrands)
        for k, derivative in enumerate(_differentiate(integrand, icu_symbols))
    ]
    return state_lines, icu_lines


def _trace_icnd_jac_body(icnd_integrands, ndim, nint, icu, icnd_jac):
    """Returns a pair (state_derivative_lines, icu_derivative_lines) -
    DINT's own icu-derivative columns start at ndim+icu[k], the
    literal, real PAR(*) index, never a runtime ICP(k) lookup - see
    _trace_jac_body's own docstring for the general shape/guard
    convention this follows and why.

    icnd_jac is either AUTO_JACOBIAN (derive via _auto_derive_icnd_jac,
    from icnd_integrands - icnd's own already-traced list of nint raw
    sympy expressions, see _trace_icnd_equations) or a real icnd_jac
    callable (see bifpy.auto._worker's own module docstring for its
    real icnd_jac(state, state_at_previous_step, tangent,
    tangent_at_previous_step, parameters) -> (d_integrand_d_state,
    d_integrand_d_icu) convention - only state is ever differentiated
    against, matching icnd's own docstring) - icnd_integrands goes
    unused in that case, the same way _trace_jac_body's own
    func_equations does.
    """
    if icnd_jac is AUTO_JACOBIAN:
        return _auto_derive_icnd_jac(icnd_integrands, ndim, icu)

    nicu = len(icu)
    state = _symbolic_array(ndim, "u")
    state_at_previous_step = _symbolic_array(ndim, "uold")
    tangent = _symbolic_array(ndim, "udot")
    tangent_at_previous_step = _symbolic_array(ndim, "upold")
    parameters = _symbolic_array(_capi.NPARX, "par")
    d_state, d_icu = _trace(
        "icnd_jac", icnd_jac, state, state_at_previous_step, tangent, tangent_at_previous_step, parameters
    )
    d_state = _as_matrix("icnd_jac", d_state, nint, ndim, "d_integrand_d_state")
    d_icu = _as_matrix("icnd_jac", d_icu, nint, nicu, "d_integrand_d_icu")

    state_lines = [
        _fortran_assignment(f"dint({i + 1},{j + 1})", d_state[i][j])
        for i in range(nint) for j in range(ndim)
    ]
    icu_lines = [
        _fortran_assignment(f"dint({i + 1},{ndim + icu[k]})", d_icu[i][k])
        for i in range(nint) for k in range(nicu)
    ]
    return state_lines, icu_lines


def _auto_derive_fopt_jac(objective, ndim, icu):
    """The AUTO_JACOBIAN equivalent of tracing a real fopt_jac callback
    - see _trace_fopt_jac_body's own docstring for the shape this
    returns and why. objective is fopt's own already-traced single raw
    sympy expression (_trace_fopt_equation's own return value)."""
    u_symbols = [sympy.Symbol(_symbol_name("u", j), real=True) for j in range(1, ndim + 1)]
    icu_symbols = _icu_symbols(icu)
    state_lines = [
        _fortran_assignment(f"dfdu({j + 1})", derivative)
        for j, derivative in enumerate(_differentiate(objective, u_symbols))
    ]
    icu_lines = [
        _fortran_assignment(f"dfdp({icu[k]})", derivative)
        for k, derivative in enumerate(_differentiate(objective, icu_symbols))
    ]
    return state_lines, icu_lines


def _trace_fopt_jac_body(fopt_objective, ndim, icu, fopt_jac):
    """Returns a pair (state_derivative_lines, icu_derivative_lines)
    for FOPT's own DFDU(j)/DFDP(icu[k]) - both plain vectors, not
    matrices, since fopt itself only ever returns one number; the
    parameter-derivative column is the literal, real PAR(*) index
    (never a runtime ICP(k) lookup - see _trace_jac_body's own
    docstring for why), not a row-indexed DFDU(1,I)/DFDP(1,I) the way
    FUNC's own two-dimensional DFDU/DFDP are (confirmed directly from
    auto/src/optimization.f90's own FOPI, which declares DFDU(NDIM)/
    DFDP(*)). FOPI's own real
    dispatch (read in full, not assumed) confirms FOPT follows exactly
    the same IJAC==0/1/2 guard convention FUNC/BCND/ICND already do:
    IJC is set to the real requested IJAC value whenever
    settings["jac"] is nonzero, so a caller-supplied FOPT must itself
    respect IJAC, not assume it is always fully wanted.

    fopt_jac is either AUTO_JACOBIAN (derive via _auto_derive_fopt_jac,
    from fopt_objective - fopt's own already-traced single raw sympy
    expression, see _trace_fopt_equation) or a real fopt_jac callable
    (see bifpy.auto._worker's own module docstring for its real
    fopt_jac(state, parameters) -> (d_objective_d_state,
    d_objective_d_icu) convention) - fopt_objective goes unused in
    that case, the same way _trace_jac_body's own func_equations does.
    """
    if fopt_jac is AUTO_JACOBIAN:
        return _auto_derive_fopt_jac(fopt_objective, ndim, icu)

    nicu = len(icu)
    state = _symbolic_array(ndim, "u")
    parameters = _symbolic_array(_capi.NPARX, "par")
    d_state, d_icu = _trace("fopt_jac", fopt_jac, state, parameters)
    d_state = list(d_state)
    d_icu = list(d_icu)
    if len(d_state) != ndim:
        raise TranspileError(
            f"could not transpile fopt_jac: its own d_objective_d_state has "
            f"{len(d_state)} entries, expected ndim={ndim}"
        )
    if len(d_icu) != nicu:
        raise TranspileError(
            f"could not transpile fopt_jac: its own d_objective_d_icu has "
            f"{len(d_icu)} entries, expected len(icu)={nicu}"
        )

    state_lines = [_fortran_assignment(f"dfdu({j + 1})", d_state[j]) for j in range(ndim)]
    icu_lines = [_fortran_assignment(f"dfdp({icu[k]})", d_icu[k]) for k in range(nicu)]
    return state_lines, icu_lines


def _indent(lines):
    """Indents each of lines (already-complete Fortran statements, one
    per traced equation/residual/integrand) to match this module's own
    generated subroutines' body indentation."""
    return "\n".join(f"      {line}" for line in lines)


def _derivative_block(state_lines, icu_lines):
    """Returns state_lines/icu_lines (a ``*_jac`` tracer's own two halves -
    see _trace_jac_body's own docstring) wrapped in Auto-07p's own
    real IJAC==0/1/2 guard: IJAC==0 means only the plain residual was
    wanted (return before touching any derivative buffer at all);
    IJAC==1 means state derivatives only (return before touching the
    parameter-derivative columns); IJAC==2 means both. Getting this
    guard right is not optional politeness - AGENTS.md's own "Never
    build a numpy view..." note documents a real, previously-confirmed
    SIGSEGV from writing to a parameter-derivative buffer Auto-07p only
    ever allocated as a one-element placeholder for an IJAC==1 call
    (periodic.f90's own torus-continuation FNTR) - the exact same
    buffer-size assumption a generated FUNC/BCND/ICND/FOPT here must
    never violate either, just enforced in Fortran directly instead of
    bifpy's own ctypes trampoline."""
    lines = ["IF (IJAC .EQ. 0) RETURN"]
    lines.extend(state_lines)
    lines.append("IF (IJAC .EQ. 1) RETURN")
    lines.extend(icu_lines)
    return lines


def _bcnd_subroutine(bcnd, ndim, nbc, bcnd_jac, icu):
    """Returns the complete text of a real BCND subroutine - either a
    traced one (bcnd is not None) or Auto-07p's own real empty-stub
    convention (bcnd is None) - see generate_equation_file's own
    docstring for why every generated equation file always defines
    this subroutine regardless of whether the problem type at hand
    uses it. bcnd_jac (only meaningful when bcnd is also given; either
    AUTO_JACOBIAN or a real callable - see _trace_bcnd_jac_body's own
    docstring) adds the DBC derivative block, guarded by
    _derivative_block's own real IJAC convention - omitted entirely
    (no IF(IJAC...) guard at all) when bcnd_jac is None, matching a
    real settings["jac"]=0 demo file's own BCND, which never touches
    DBC or even looks at IJAC. icu is the model's own real,
    already-resolved list of PAR(*) indices - only meaningful, and
    only used, when bcnd_jac is given (see generate_equation_file's
    own docstring)."""
    if bcnd is None:
        return "      SUBROUTINE BCND\n      END SUBROUTINE BCND\n"
    residuals = _trace_bcnd_equations(bcnd, ndim, nbc)
    lines = [_fortran_assignment(f"fb({i})", value) for i, value in enumerate(residuals, start=1)]
    if bcnd_jac is not None:
        lines = lines + _derivative_block(*_trace_bcnd_jac_body(residuals, ndim, nbc, icu, bcnd_jac))
    body = _indent(lines)
    return f"""\
      SUBROUTINE BCND(NDIM,PAR,ICP,NBC,U0,U1,FB,IJAC,DBC)
      IMPLICIT NONE
      INTEGER, INTENT(IN) :: NDIM, ICP(*), NBC, IJAC
      DOUBLE PRECISION, INTENT(IN) :: PAR(*), U0(NDIM), U1(NDIM)
      DOUBLE PRECISION, INTENT(OUT) :: FB(NBC)
      DOUBLE PRECISION, INTENT(INOUT) :: DBC(NBC,*)
{body}
      END SUBROUTINE BCND
"""


def _icnd_subroutine(icnd, ndim, nint, icnd_jac, icu):
    """Returns the complete text of a real ICND subroutine - see
    _bcnd_subroutine's own docstring for the stub-vs-traced convention
    and icnd_jac/icu's own role, identical here (DINT in place of
    DBC)."""
    if icnd is None:
        return "      SUBROUTINE ICND\n      END SUBROUTINE ICND\n"
    integrands = _trace_icnd_equations(icnd, ndim, nint)
    lines = [_fortran_assignment(f"fi({i})", value) for i, value in enumerate(integrands, start=1)]
    if icnd_jac is not None:
        lines = lines + _derivative_block(*_trace_icnd_jac_body(integrands, ndim, nint, icu, icnd_jac))
    body = _indent(lines)
    return f"""\
      SUBROUTINE ICND(NDIM,PAR,ICP,NINT,U,UOLD,UDOT,UPOLD,FI,IJAC,DINT)
      IMPLICIT NONE
      INTEGER, INTENT(IN) :: NDIM, ICP(*), NINT, IJAC
      DOUBLE PRECISION, INTENT(IN) :: PAR(*)
      DOUBLE PRECISION, INTENT(IN) :: U(NDIM), UOLD(NDIM), UDOT(NDIM), UPOLD(NDIM)
      DOUBLE PRECISION, INTENT(OUT) :: FI(NINT)
      DOUBLE PRECISION, INTENT(INOUT) :: DINT(NINT,*)
{body}
      END SUBROUTINE ICND
"""


def _fopt_subroutine(fopt, ndim, fopt_jac, icu):
    """Returns the complete text of a real FOPT subroutine - see
    _bcnd_subroutine's own docstring for the stub-vs-traced convention
    and fopt_jac/icu's own role, identical here (DFDU/DFDP in place of
    DBC, and both plain vectors rather than matrices - see
    _trace_fopt_jac_body's own docstring)."""
    if fopt is None:
        return "      SUBROUTINE FOPT\n      END SUBROUTINE FOPT\n"
    objective = _trace_fopt_equation(fopt, ndim)
    lines = [_fortran_assignment("fs", objective)]
    if fopt_jac is not None:
        lines = lines + _derivative_block(*_trace_fopt_jac_body(objective, ndim, icu, fopt_jac))
    body = _indent(lines)
    return f"""\
      SUBROUTINE FOPT(NDIM,U,ICP,PAR,IJAC,FS,DFDU,DFDP)
      IMPLICIT NONE
      INTEGER, INTENT(IN) :: NDIM, ICP(*), IJAC
      DOUBLE PRECISION, INTENT(IN) :: U(NDIM), PAR(*)
      DOUBLE PRECISION, INTENT(OUT) :: FS
      DOUBLE PRECISION, INTENT(INOUT) :: DFDU(NDIM),DFDP(*)
{body}
      END SUBROUTINE FOPT
"""


# PVLS is always a stub: reading live solution state mid-run (Auto-07p's
# own GETP) is not a pure function of (state, parameters) sympy can
# trace at all, unlike every other callback this module traces - see
# docs/TODO.md's own design notes on why pvls is out of scope for
# transpile=True entirely, not just deferred.
_STUB_PVLS = "      SUBROUTINE PVLS\n      END SUBROUTINE PVLS\n"


def generate_equation_file(
    func, stpnt, ndim, bcnd=None, icnd=None, fopt=None, nbc=0, nint=0,
    jac=None, bcnd_jac=None, icnd_jac=None, fopt_jac=None, icu=(), stpnt_state_length=None,
):
    """Returns the complete text of a real Auto-07p equation file
    (what a real demo's own <name>.f90 is - see auto/native/main.f90's
    own docstring and docs/TODO.md's native-execution fast path entry)
    for this model, ready to be written to a .f90 file and compiled
    exactly the way a real demo file is: `SUBROUTINE FUNC`/`STPNT`/
    `BCND`/`ICND`/`FOPT` with Auto-07p's own real, plain (non-bind(c))
    argument list - unrelated to auto/src/user_c.f90's own func_c/
    stpnt_c/... bind(c) abstract interfaces, which are specifically
    for the ctypes/interpreted path (see auto/vendor-manifest.txt's own
    comment on auto/native/main.f90 for the full explanation of why
    this path needs neither bind(c) nor a module wrapper at all).

    func is always traced (see _trace_func_body); stpnt/bcnd/icnd/fopt
    are only traced when given (None emits Auto-07p's own real
    empty-subroutine stub instead - see _trace_stpnt_body's own
    docstring for stpnt, _bcnd_subroutine/_icnd_subroutine/
    _fopt_subroutine for the other three) - matching
    bifpy.auto._process.run/restart's own convention that bcnd/icnd are
    only meaningful for a general
    boundary value problem (nbc/nint > 0) and fopt only for an
    optimization problem. pvls is never traced at all - see
    _STUB_PVLS's own comment for why. Raises TranspileError, naming
    whichever callback failed and why, if any given callback cannot be
    traced - always before returning any Fortran text at all, matching
    bifpy.auto's own "fails loud, before compiling or running
    anything" policy for transpile=True (see bifpy.auto._process.run/
    restart's own docstrings).

    ndim is the model's own state dimension (settings["ndim"]); nbc/nint
    are settings["nbc"]/settings["nint"] - both 0 by default, matching
    bcnd/icnd being None by default (a model with no boundary value
    problem to speak of).

    jac/bcnd_jac/icnd_jac/fopt_jac supply the analytic derivatives
    pairing with func/bcnd/icnd/fopt respectively - only meaningful,
    and only used, when the callback they pair with is itself given (a
    bcnd_jac with no bcnd is never used, matching
    bifpy.auto._process.run/restart's own convention). Only relevant
    once settings["jac"] is nonzero - every subroutine's own generated
    Fortran follows Auto-07p's own real IJAC==0/1/2 guard exactly (see
    _derivative_block's own docstring for why this matters beyond mere
    correctness: writing to a parameter-derivative buffer Auto-07p
    only allocated for a state-derivatives-only call is a real,
    previously-confirmed crash risk). Omitting all four (the default)
    generates exactly the same Fortran as before analytic-derivative
    support existed: no subroutine touches its own derivative
    buffer(s) or looks at IJAC at all, exactly matching a real
    settings["jac"]=0 demo file, where Auto-07p's own driver
    finite-differences everything itself (auto/src/interfaces.f90's
    own FUNI/BCNI/ICNI and auto/src/optimization.f90's own FOPI).

    Each of the four may instead be AUTO_JACOBIAN (this module's own
    sentinel - see its own module-level comment) to have that
    derivative derived automatically via sympy.diff, straight from
    func/bcnd/icnd/fopt's own already-traced expression tree, rather
    than requiring a caller to hand-write a jac/bcnd_jac/icnd_jac/
    fopt_jac callback of their own - an exact symbolic result, not a
    finite-difference approximation, and always consistent with
    whatever func/bcnd/icnd/fopt actually computes, since it is
    differentiated directly from that same already-traced expression,
    never retraced or re-derived from anything else. This is
    genuinely new capability specific to transpile=True: it is exactly
    what made symbolic tracing the chosen transpilation approach over
    an AST-based one in the first place (see docs/TODO.md's own
    native-execution fast path entry) - bifpy.auto's own interpreted
    path has no symbolic representation of a model to differentiate at
    all, so it always requires an explicit callable there.

    icu is the model's own real, already-resolved list of PAR(*)
    indices (bifpy.auto._process.run/restart's own icu, resolved: a
    str entry - a name registered via parnames - must already be
    turned into its real integer index before reaching this function,
    since sympy differentiates against a real par_<i> Symbol, which no
    str name would ever match) - only meaningful, and only used, when
    at least one of jac/bcnd_jac/icnd_jac/fopt_jac is given: each entry
    both selects which parameter a callable's own icu-derivative half
    is differentiated against (or, for a real callable, simply how
    many columns to expect) and, unlike U/PAR themselves, is baked
    directly into the generated Fortran as a literal column index
    (never read back from the ICP dummy argument at Fortran runtime -
    see _trace_jac_body's own docstring for why that distinction is a
    real one, not a stylistic preference).

    stpnt_state_length overrides ndim for the length of the state
    array stpnt itself is traced with, when Auto-07p's own real
    dispatch calls STPNT with a different array length than
    func/bcnd/icnd/fopt's own ndim - see _trace_stpnt_body's own
    docstring for exactly which two problem-type families need this
    (IPS_OPTIMIZATION, and every parabolic-PDE sub-mode) and why. None
    (the default) uses ndim itself, correct for every other problem
    type. bifpy.auto._process is expected to compute the right value
    from settings["ips"] before calling this function - this module
    itself has no settings dict to consult.
    """
    func_equations = _trace_func_equations(func, ndim)
    func_lines = [_fortran_assignment(f"f({i})", value) for i, value in enumerate(func_equations, start=1)]
    if jac is not None:
        func_lines = func_lines + _derivative_block(*_trace_jac_body(func_equations, ndim, icu, jac))
    func_body = _indent(func_lines)
    stpnt_body = _indent(_trace_stpnt_body(stpnt, ndim, stpnt_state_length))
    bcnd_source = _bcnd_subroutine(bcnd, ndim, nbc, bcnd_jac, icu)
    icnd_source = _icnd_subroutine(icnd, ndim, nint, icnd_jac, icu)
    fopt_source = _fopt_subroutine(fopt, ndim, fopt_jac, icu)

    return f"""\
      SUBROUTINE FUNC(NDIM,U,ICP,PAR,IJAC,F,DFDU,DFDP)
      IMPLICIT NONE
      INTEGER, INTENT(IN) :: NDIM, ICP(*), IJAC
      DOUBLE PRECISION, INTENT(IN) :: U(NDIM), PAR(*)
      DOUBLE PRECISION, INTENT(OUT) :: F(NDIM)
      DOUBLE PRECISION, INTENT(INOUT) :: DFDU(NDIM,NDIM), DFDP(NDIM,*)
{func_body}
      END SUBROUTINE FUNC

      SUBROUTINE STPNT(NDIM,U,PAR,T)
      IMPLICIT NONE
      INTEGER, INTENT(IN) :: NDIM
      DOUBLE PRECISION, INTENT(INOUT) :: U(NDIM),PAR(*)
      DOUBLE PRECISION, INTENT(IN) :: T
{stpnt_body}
      END SUBROUTINE STPNT

{bcnd_source}
{icnd_source}
{fopt_source}
{_STUB_PVLS}"""
