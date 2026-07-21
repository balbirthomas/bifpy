"""End-to-end test of HomCont's ISTART=3 (docs/TODO.md's "Task #88"):
Auto-07p's own "homotopy" starting method for approaching a homoclinic
orbit, rather than supplying an explicit orbit guess in stpnt
(ISTART=2, every other HomCont test in this project) or reading one
from a restart file.

Unlike Task #86/#87, this needed no bifpy code changes at all -
auto/capi/bifpy_capi.f90's setup_and_call_autoho already threads
settings["istart"] through to Auto-07p's own ISTART AUTO-constant
completely generically (one INSTRHO('ISTART', ...) call, no special-
casing for any particular value - confirmed by reading it directly),
the same way NUNSTAB/NSTAB/IEQUIB/ITWIST already do. This is a pure
verification task: does ISTART=3 actually work end to end, given a
model's own stpnt sets up what the homotopy method expects?

THE MODEL AND METHOD: this ports Auto-07p's own real "kpr" demo
(Koper's extended Van der Pol model - demos/kpr/kpr.f90 in the Auto-07p
git clone), the exact demo the manual's own "Starting Strategies"
section (auto.tex, describing ISTART=3) and HomCont_kpr chapter use as
the worked example.

ISTART=3's own idea (manual, section "Starting Strategies", item (iv)):
rather than supplying an already-good guess at the whole homoclinic
orbit, start from a tiny displacement along the saddle equilibrium's
own unstable manifold (a mathematically much easier starting point to
construct - just a short segment of the *linearized* problem, not the
full nonlinear orbit) and let continuation grow it into a genuine
homoclinic connection. Concretely, with IEQUIB=0 or 1 and
IP=12+NDIM*IEQUIB:

    PAR(IP)      = eps_0 (a small user-chosen distance, negative here
                   to point away from the equilibrium along the
                   unstable manifold - kpr.f90's own STPNT uses -1e-5)
    PAR(IP+i)    = xi_i, i=1..NUNSTAB (dummy coordinates in the
                   tangent space to the unstable manifold, subject to
                   xi_1^2 + ... + xi_NUNSTAB^2 = eps_0^2 - not set
                   directly by stpnt; Auto-07p's own homotopy machinery
                   solves for these)
    PAR(IP+NUNSTAB+i) = omega_i, i=1..NUNSTAB (how far the right-hand
                   end point still is from the saddle's stable
                   manifold - driving these to 0, e.g. via uzr, is
                   exactly "the orbit has closed the loop")

kpr's own saddle has NUNSTAB=1 (one unstable eigenvalue - left as -1,
Auto-07p's own autodetection, matching every other HomCont test in
this project), so IP=12+3*1=15 (PAR(15)=eps_0, PAR(16)=xi_1,
PAR(17)=omega_1) - continuing in PAR(11) (the truncated orbit length)
and PAR(17) (driving omega_1 towards 0, via uzr={17: 0.0}) grows the
tiny initial displacement into a genuine, increasingly long homoclinic
orbit, exactly reproducing the real demo's own real Auto-07p output
(see this module's own reference numbers below, from
AUTO_DIR=/usr/lib/auto-07p /usr/bin/auto run directly against
demos/kpr/kpr.f90 and demos/kpr/c.kpr - not through bifpy).
"""

import math

from bifpy import _capi, _process, results


_NDIM = 3
_IEQUIB = 1
# IP = 12 + NDIM*IEQUIB (manual's own formula, "Starting Strategies",
# valid only for IEQUIB in {0, 1} - the well-defined case for ISTART=3;
# see docs/TODO.md's own note on IEQUIB<0/IEQUIB=2 being unsupported).
_HOMOTOPY_DISTANCE_INDEX = 12 + _NDIM * _IEQUIB       # PAR(15): eps_0
_HOMOTOPY_OMEGA_INDEX = _HOMOTOPY_DISTANCE_INDEX + 2  # PAR(17): omega_1 (NUNSTAB=1)


def _kpr_func(state, parameters):
    u1, u2, u3 = state[0], state[1], state[2]
    lam, kappa, inv_eps = parameters[0], parameters[1], parameters[2]
    return [
        inv_eps * (kappa * u2 - u1 ** 3 + 3.0 * u1 - lam),
        u1 - 2 * u2 + u3,
        u2 - u3,
    ]


def _kpr_stpnt(state, parameters, normalized_time):
    parameters[0] = -1.851185124  # lambda
    parameters[1] = -0.15         # kappa
    parameters[2] = 10.0          # 1/epsilon_1
    parameters[_capi.HOMCONT_ORBIT_LENGTH_INDEX - 1] = 0.1  # truncated time interval
    equilibrium_index = _capi.HOMCONT_EQUILIBRIUM_STATE_INDEX - 1
    parameters[equilibrium_index] = -0.9591016
    parameters[equilibrium_index + 1] = -0.9591016
    parameters[equilibrium_index + 2] = -0.9591016
    # ISTART=3: a small, negative distance along the unstable manifold.
    parameters[_HOMOTOPY_DISTANCE_INDEX - 1] = -0.00001


def _kpr_settings():
    """Mirrors demos/kpr/c.kpr directly (ICP=[11, 17], NTST=15, IAD=1,
    ITMX=10, ITNW=7, EPSL=EPSU=1e-7, EPSS=1e-5, DS=0.1, DSMIN=0.001,
    DSMAX=2.0) - jac=0 (not the real file's JAC=1, unrelated to this
    task - see docs/TODO.md's own Task #86, already verified
    separately).
    """
    return dict(
        ips=_capi.IPS_HOMCONT,
        ndim=_NDIM, nicu=2, npar=15,
        nbc=0, nint=0, nmx=35,
        ntst=15, ncol=4, iad=1,
        ilp=0, isp=0, iads=1, itmx=10, itnw=7, nwtn=3, jac=0,
        ds=0.1, dsmin=0.001, dsmax=2.0,
        rl0=-1e300, rl1=1e300, a0=-1e300, a1=1e300,
        epsl=1e-7, epsu=1e-7, epss=1e-5,
        iid=0, iplt=0,
        nunstab=-1, nstab=-1,  # detect the saddle's unstable manifold dimension automatically
        iequib=_IEQUIB,        # the equilibrium is solved for during continuation (the default)
        itwist=0,
        istart=3,              # the homotopy method under test
    )


def test_istart_3_matches_real_auto07p():
    result = _process.run_continuation(
        _kpr_func, _kpr_stpnt, _kpr_settings(),
        icu=[_capi.HOMCONT_ORBIT_LENGTH_INDEX, _HOMOTOPY_OMEGA_INDEX],
        uzr={_HOMOTOPY_OMEGA_INDEX: 0.0},
    )
    branch = result.branches[0]

    # Reference numbers from the real, separately-installed Auto-07p
    # binary (AUTO_DIR=/usr/lib/auto-07p /usr/bin/auto), run directly
    # against demos/kpr/kpr.f90 with its own real c.kpr (ISTART=3):
    #
    #   BR PT TY LAB   PERIOD      ...      PAR(17)
    #    1  1 EP   1  1.00000E-01  ...  -9.42699E-06
    #    1 29 UZ   2  1.90018E+01  ...   4.43601E-09
    #    1 35 EP   3  2.05528E+01  ...   3.19182E-03
    uz_points = [point for point in branch.points if point.point_type == results.PointType.USER_SPECIFIED_VALUE]
    assert len(uz_points) == 1
    uz_point = uz_points[0]
    assert math.isclose(uz_point.all_parameters[_capi.HOMCONT_ORBIT_LENGTH_INDEX - 1], 19.0018, rel_tol=1e-3)
    assert math.isclose(uz_point.all_parameters[_HOMOTOPY_OMEGA_INDEX - 1], 0.0, abs_tol=1e-6)

    end_point = branch.points[-1]
    assert math.isclose(end_point.all_parameters[_capi.HOMCONT_ORBIT_LENGTH_INDEX - 1], 20.5528, rel_tol=1e-3)
    assert math.isclose(end_point.all_parameters[_HOMOTOPY_OMEGA_INDEX - 1], 0.0031918, rel_tol=1e-1)


def test_orbit_grows_from_the_tiny_initial_displacement():
    """The whole point of the homotopy method: continuation should
    grow the truncated orbit length (PAR(11)) monotonically from the
    tiny starting guess (0.1) up to a genuine, much longer homoclinic
    connection - checked directly, not just at the two reference
    points above.
    """
    result = _process.run_continuation(
        _kpr_func, _kpr_stpnt, _kpr_settings(),
        icu=[_capi.HOMCONT_ORBIT_LENGTH_INDEX, _HOMOTOPY_OMEGA_INDEX],
        uzr={_HOMOTOPY_OMEGA_INDEX: 0.0},
    )
    branch = result.branches[0]
    assert len(branch.points) > 20

    # parameters (not all_parameters): icu[0] is HOMCONT_ORBIT_LENGTH_INDEX,
    # so parameters[0] is PAR(11) for every point, labeled or not -
    # unlike all_parameters, which is only populated for labeled ones.
    orbit_lengths = [point.parameters[0] for point in branch.points]
    assert orbit_lengths[0] == 0.1
    assert all(later >= earlier for earlier, later in zip(orbit_lengths, orbit_lengths[1:]))
    assert orbit_lengths[-1] > 20.0
