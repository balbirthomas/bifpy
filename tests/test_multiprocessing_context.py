"""Regression tests for bifpy._process's own choice of multiprocessing
start method: "fork" on Linux, "spawn" everywhere else (macOS,
Windows) - see bifpy._process's own module docstring for the full
platform rationale. This machine is Linux, so the "spawn" behaviour
intended for macOS/Windows is exercised here by directly forcing
bifpy._process._multiprocessing_context to return a spawn context,
rather than by actually running on a different platform - "spawn"
itself is available on Linux too (just not bifpy's default there), so
this is a real, not simulated, exercise of that code path.

Deliberately imports bifpy._process directly throughout, not
bifpy.auto - one of two intentional exceptions to this project's own
standing practice that tests use only the public bifpy/bifpy.auto API
(see docs/TODO.md's Guidelines section). fork vs. spawn is genuinely
unobservable through the public API alone - run_continuation returns
byte-identical results either way, by design - so monkeypatching
_multiprocessing_context (a private function with no public
equivalent) to force the untaken branch is the only way to actually
exercise it at all.
"""

import math
import multiprocessing
import pathlib
import tempfile

import pytest

from bifpy import _capi, _process


def _func(state, parameters):
    return [state[0] ** 2 - parameters[0]]


def _stpnt(state, parameters, normalized_time):
    state[0] = 1.0
    parameters[0] = 1.0


def _default_settings():
    return dict(
        ips=_capi.IPS_ALGEBRAIC_SYSTEM,
        ndim=1, nicu=1, npar=1, nmx=50,
        ntst=20, ncol=4, iad=3,
        ilp=1, isp=2, iads=1, itmx=9, itnw=5, nwtn=3, jac=0,
        ds=0.1, dsmin=0.001, dsmax=0.5,
        rl0=0.0, rl1=10.0, a0=-1e300, a1=1e300,
        epsl=1e-7, epsu=1e-7, epss=1e-5,
    )


def _force_spawn(monkeypatch):
    monkeypatch.setattr(
        _process, "_multiprocessing_context",
        lambda: multiprocessing.get_context("spawn"),
    )


def test_multiprocessing_context_is_fork_on_linux():
    """The one branch of _multiprocessing_context that runs for real,
    unforced, everywhere else in the suite - this is the actual
    regression guard confirming Linux still gets "fork" (unchanged
    from bifpy's original Linux-only implementation) after adding the
    "spawn" branch for other platforms.
    """
    ctx = _process._multiprocessing_context()
    assert ctx.get_start_method() == "fork"


def test_spawn_context_runs_a_real_continuation_with_a_plain_function(monkeypatch):
    """Forces the "spawn" branch on this Linux machine and confirms a
    full continuation still completes correctly through it, using
    module-level functions - the only kind "spawn" can pickle -
    exactly like a macOS/Windows caller would have to.
    """
    _force_spawn(monkeypatch)

    result = _process.run_continuation(_func, _stpnt, _default_settings(), icu=[1])

    assert len(result.branches) == 1
    for point in result.branches[0].points:
        assert math.isclose(point.state[0], math.sqrt(point.parameters[0]), rel_tol=1e-6)


def test_spawn_context_rejects_a_lambda_with_a_clear_error_and_cleans_up(monkeypatch):
    """A lambda is exactly the kind of callback "fork" tolerates but
    "spawn" cannot pickle - confirms this fails with bifpy's own clear
    TypeError (see _process._run_process) rather than a raw pickle
    traceback, and that the empty output directory left behind by the
    failed process.start() is cleaned up rather than leaked.
    """
    _force_spawn(monkeypatch)

    created_dirs = []
    original_mkdtemp = tempfile.mkdtemp

    def _tracking_mkdtemp(*args, **kwargs):
        path = original_mkdtemp(*args, **kwargs)
        created_dirs.append(path)
        return path

    monkeypatch.setattr(_process.tempfile, "mkdtemp", _tracking_mkdtemp)

    unpicklable_stpnt = lambda state, parameters, normalized_time: None

    with pytest.raises(TypeError, match="plain, top-level function"):
        _process.run_continuation(_func, unpicklable_stpnt, _default_settings(), icu=[1])

    assert created_dirs
    assert not pathlib.Path(created_dirs[0]).exists()
