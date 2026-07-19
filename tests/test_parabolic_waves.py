"""End-to-end test of parabolic-wave continuation (Auto-07p's
IPS_PARABOLIC_WAVES, its IPS=11) - bifpy's seventh new problem type
this session, after maps, general BVP, time integration, HomCont, and
optimization (see tests/test_maps.py, tests/test_general_bvp.py,
tests/test_time_integration.py, tests/test_homcont.py,
tests/test_optimization.py).

This problem type continues *spatially-homogeneous* (constant in
space) solutions of a parabolic PDE's own associated travelling-wave
ODE - not a travelling wave profile directly - and reports the
eigenvalues of that wave ODE's own linearization at each one, the same
way IPS_EQUILIBRIUM reports eigenvalues of a continuous system's own
linearization (auto/src/parabolic.f90's FNCSWS reuses
equilibrium.f90's own FNCSEQF wholesale - confirmed by reading both
directly). A Hopf-type bifurcation there marks where a genuine,
non-constant travelling wave (a periodic wave train) would bifurcate
off - not computed by this problem type itself.

The model is u_t = D*u_xx + f(u), with f(u) = -r*u (linear decay, r a
free parameter) - deliberately linear, for the same reason the maps
milestone's own logistic map and the time-integration milestone's own
linear decay model were: linearizing Auto-07p's own generated
equations exactly, by hand, gives a closed form to check every
reported point against, not just an eventual answer.

func returns f(u) alone (the reaction term) - the same convention
every other problem type's func uses; auto/src/parabolic.f90's own
FNWS builds the associated travelling-wave ODE around it internally:

    du/dxi = v
    dv/dxi = -(C*v + f(u))/D

where C is the wave's own speed (Auto-07p's reserved PAR(10) - see
bifpy._capi.WAVE_SPEED_PARAMETER_INDEX_1_BASED) and D is the
diffusion coefficient (PAR(15) here - see
bifpy._capi.WAVE_DIFFUSION_COEFFICIENT_START_INDEX_1_BASED). u = 0 is
a spatially-homogeneous equilibrium for every r (f(0) = -r*0 = 0
always), so this test - like the maps milestone's own logistic map -
starts a family exactly on that trivial branch and checks the
eigenvalues Auto-07p reports there.

Linearizing the wave ODE at (u, v) = (0, 0) gives the Jacobian
[[0, 1], [r/D, -C/D]], whose characteristic polynomial is
lambda**2 + (C/D)*lambda - r/D = 0 - solved directly below (the
quadratic formula) as the closed-form check, independent of anything
Auto-07p itself reports.
"""

import cmath
import math

from bifpy import _capi, _process


_WAVE_SPEED = 1.0
_DIFFUSION_COEFFICIENT = 1.0


def _linear_reaction_func(state, parameters):
    u = state[0]
    r = parameters[0]
    return [-r * u]


def _linear_reaction_stpnt(state, parameters, normalized_time):
    parameters[0] = 0.1
    parameters[_capi.WAVE_SPEED_PARAMETER_INDEX_1_BASED - 1] = _WAVE_SPEED
    parameters[_capi.WAVE_DIFFUSION_COEFFICIENT_START_INDEX_1_BASED - 1] = _DIFFUSION_COEFFICIENT
    # state is twice func's own length for this problem type - see
    # bifpy._worker's own docstring - both halves are 0 here, matching
    # the trivial (u, v) = (0, 0) equilibrium for every r.
    state[0] = 0.0
    state[1] = 0.0


def _expected_eigenvalues(r):
    c_over_d = _WAVE_SPEED / _DIFFUSION_COEFFICIENT
    discriminant = c_over_d ** 2 + 4 * r / _DIFFUSION_COEFFICIENT
    root = cmath.sqrt(discriminant)
    return {(-c_over_d + root) / 2, (-c_over_d - root) / 2}


def _settings():
    return dict(
        ips=_capi.IPS_PARABOLIC_WAVES,
        ndim=1, nicu=1, npar=_capi.WAVE_DIFFUSION_COEFFICIENT_START_INDEX_1_BASED,
        nbc=0, nint=0, nmx=30,
        ntst=20, ncol=4, iad=3,
        ilp=0, isp=2, iads=1, itmx=8, itnw=5, nwtn=3, jac=0,
        ds=0.05, dsmin=0.001, dsmax=0.2,
        rl0=-1e300, rl1=1e300, a0=-1e300, a1=1e300,
        epsl=1e-7, epsu=1e-7, epss=1e-5,
        iid=2, iplt=0,
    )


def test_trivial_branch_eigenvalues_match_closed_form():
    result = _process.run_continuation(
        _linear_reaction_func, _linear_reaction_stpnt, _settings(), icu=[1],
    )
    branch = result.branches[0]
    assert len(branch.points) > 5

    for point in branch.points:
        r = point.parameters[0]
        # func's own state is undoubled - see bifpy._worker's own
        # docstring for the asymmetry between func and stpnt here
        assert len(point.state) == 1
        assert point.state[0] == 0.0

        assert point.eigenvalues is not None
        assert len(point.eigenvalues) == 2
        actual = set(point.eigenvalues)
        expected = _expected_eigenvalues(r)
        assert len(actual) == 2
        for value in actual:
            assert any(
                math.isclose(value.real, e.real, abs_tol=1e-4)
                and math.isclose(value.imag, e.imag, abs_tol=1e-4)
                for e in expected
            )
