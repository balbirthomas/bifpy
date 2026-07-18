"""End-to-end test of the algebraic-system continuation path: the
bind(c) shim in fortran/capi/bifpy_capi.f90, the Python callback
trampolines in bifpy._worker, and the subprocess isolation in
bifpy._process, driving Auto-07p's actual continuation algorithm on a
model with a known analytic solution.

The model is f(u, p) = u^2 - p = 0, whose solution branch is
u = sqrt(p) for p >= 0. Starting at (u, p) = (1, 1) and continuing in
p, every point Auto-07p finds should lie on that branch.

This reads Auto-07p's raw fort.7 output directly with a small
throwaway parser rather than a real one, since bifpy does not have a
proper result-parsing API yet - that is a separate, later piece of
work (see docs/TODO.md).
"""

import math
import pathlib

from bifpy import _process


def _func(u, par):
    return [u[0] ** 2 - par[0]]


def _stpnt(u, par):
    u[0] = 1.0
    par[0] = 1.0


def _read_fort7_points(output_dir):
    """Returns a list of (par1, u1) pairs from the data rows of
    Auto-07p's fort.7. Header/metadata lines all start with "   0";
    data rows start with a branch number and have 7 whitespace
    separated fields: BR, PT, TY, LAB, PAR(1), L2-NORM, U(1).
    """
    points = []
    text = (pathlib.Path(output_dir) / "fort.7").read_text()
    for line in text.splitlines():
        if line.startswith("   0"):
            continue
        fields = line.split()
        if len(fields) != 7:
            continue
        _, _, _, _, par1, _, u1 = fields
        points.append((float(par1), float(u1)))
    return points


def test_algebraic_continuation_follows_sqrt_branch():
    settings = dict(
        ndim=1, nicu=1, npar=1, nmx=100,
        ilp=1, isp=2, iads=1, itmx=9, itnw=5, nwtn=3, jac=0,
        ds=0.1, dsmin=0.001, dsmax=0.5,
        rl0=0.0, rl1=10.0, a0=-1e300, a1=1e300,
        epsl=1e-7, epsu=1e-7, epss=1e-5,
    )

    output_dir = _process.run_continuation(_func, _stpnt, settings, icu=[1])
    points = _read_fort7_points(output_dir)

    assert len(points) > 10
    for par1, u1 in points:
        assert math.isclose(u1, math.sqrt(par1), rel_tol=1e-6)
    # the run should have progressed roughly up to the rl1 = 10.0 bound
    assert points[-1][0] > 9.0
