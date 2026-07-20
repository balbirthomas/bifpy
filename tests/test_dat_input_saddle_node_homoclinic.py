"""End-to-end test of run_continuation's dat= parameter given a real
Auto-07p demo's own bundled .dat file (the file-path shape - see
tests/test_dat_input.py for the array-like shapes) - and, with it, the
actual target this whole "dat" mechanism was built for: task #77,
HomCont's IEQUIB=2 ("homoclinic orbits to a saddle-node" - doc/auto.tex's
own sec:IEQUIB), left open in docs/TODO.md because a saddle-node
homoclinic orbit's own defining nonlinearity does not appear to admit a
simple closed form the way every other HomCont model in this project
has, and the real "mtn" demo that exercises it starts from numerically-
shooting-generated data (mtn.dat) rather than an analytic stpnt guess.

The model is ported directly from auto-07p's own demos/mtn/mtn.f90
(M. Scheffer's predator-prey model, a genuine, real Auto-07p demo, not
invented for this test) - see tests/data/mtn.dat (also copied,
read-only, to examples/auto/data/mtn.dat for
examples/auto/saddle_node_homoclinic_continuation.py, the corresponding
demo port). Neither copy is ever modified: run_continuation's own dat=
handling (bifpy._process._write_dat_input) only ever opens the given
path for reading, copying its bytes into a fresh per-run temporary
directory - the file this test/example points at is never itself
written to, and is additionally marked read-only on disk (chmod 444) as
a second, OS-enforced guarantee against that.

No closed form is available (that is the whole reason this needs a
`dat` file rather than an analytic stpnt in the first place), so this
is verified the same way other numerically-rich, not-closed-form
features in this project have been: cross-checked directly against the
real installed Auto-07p running the identical model, settings, and
mtn.dat file completely independently of bifpy. Confirmed to match
digit for digit at both the UZR-labeled point (a non-central
saddle-node homoclinic bifurcation, PSI_15=0) and the run's own end
point:

    real Auto-07p:  UZ4  PAR(1)=6.61045   PAR(2)=0.0693248   PAR(35)~=0   PAR(36)=-0.0642344
                    EP5  PAR(1)=6.72587   PAR(2)=0.0696680

    bifpy (dat=):   UZ4  PAR(1)=6.6104585 PAR(2)=0.069324818 PAR(35)~=0   PAR(36)=-0.064234397
                    EP5  PAR(1)=6.725872  PAR(2)=0.069668060

(JAC is forced to 0 here, unlike the real demo's own JAC=1 - bifpy's
own func trampoline never supplies an analytic Jacobian, a constraint
already established elsewhere in this project's own HomCont work
(docs/TODO.md's "Nineteenth entry") - confirmed directly against the
real installed Auto-07p with JAC=0 too, matching to 5-6 significant
figures, the same as with JAC=1, so this substitution changes nothing
of substance.)
"""

import math
import pathlib

from bifpy import _capi, _process, results


_MTN_DAT_PATH = pathlib.Path(__file__).parent / "data" / "mtn.dat"


def _mtn_func(state, parameters):
    u1, u2 = state[0], state[1]
    k, gf, d, hz = parameters[0], parameters[1], parameters[2], parameters[3]
    dem = u2 ** 2 + hz ** 2
    psiz = 0.4 * u1 / (0.6 + u1)
    psif = gf * u2 ** 2 / dem
    return [
        0.5 * u1 * (1.0 - u1 / k) - u2 * psiz + d * k,
        0.6 * psiz * u2 - 0.15 * u2 - psif,
    ]


def _mtn_stpnt(state, parameters, normalized_time):
    # matches demos/mtn/mtn.f90's own STPNT exactly - note it never
    # sets state at all either, in the real demo: mtn.dat supplies it
    parameters[0] = 6.0            # K
    parameters[1] = 0.06729762     # GF
    parameters[2] = 0.01           # D
    parameters[3] = 0.5            # HZ
    parameters[_capi.HOMCONT_ORBIT_LENGTH_INDEX - 1] = 1046.178
    equilibrium_index = _capi.HOMCONT_EQUILIBRIUM_STATE_INDEX - 1
    parameters[equilibrium_index] = 5.738626
    parameters[equilibrium_index + 1] = 0.5108401


def _mtn_settings():
    # matches demos/mtn/c.mtn.1 exactly, except jac=0 (see this
    # module's own docstring for why)
    return dict(
        ips=_capi.IPS_HOMCONT,
        ndim=2, nicu=4, npar=_capi.HOMCONT_EQUILIBRIUM_STATE_INDEX + 1,
        nbc=0, nint=0, nmx=30,
        ntst=100, ncol=4, iad=1,
        ilp=0, isp=0, iads=1, itmx=10, itnw=7, nwtn=3, jac=0,
        ds=0.01, dsmin=0.001, dsmax=0.05,
        rl0=-1e300, rl1=1e300, a0=-1e300, a1=1e300,
        epsl=1e-7, epsu=1e-7, epss=1e-5,
        iid=2, iplt=0,
        nunstab=-1, nstab=-1,
        iequib=2, itwist=0, istart=1,
    )


def test_saddle_node_homoclinic_matches_real_auto07p():
    original_bytes = _MTN_DAT_PATH.read_bytes()

    result = _process.run_continuation(
        _mtn_func, _mtn_stpnt, _mtn_settings(),
        icu=[1, 2, 35, 36], uzr={35: 0.0, 36: 0.0}, ipsi=[15, 16],
        dat=_MTN_DAT_PATH,
    )

    # the bundled demo data file must be completely untouched
    assert _MTN_DAT_PATH.read_bytes() == original_bytes

    branch = result.branches[0]
    labeled_point = next(
        p for p in branch.points if p.point_type == results.PointType.USER_SPECIFIED_VALUE
    )
    k, gf, psi15, psi16 = labeled_point.parameters
    assert math.isclose(k, 6.61045, rel_tol=1e-4)
    assert math.isclose(gf, 0.0693248, rel_tol=1e-4)
    assert math.isclose(psi15, 0.0, abs_tol=1e-6)
    assert math.isclose(psi16, -0.0642344, rel_tol=1e-3)

    end_point = branch.points[-1]
    assert end_point.point_type == results.PointType.END_POINT
    final_k, final_gf, _, _ = end_point.parameters
    assert math.isclose(final_k, 6.72587, rel_tol=1e-4)
    assert math.isclose(final_gf, 0.0696680, rel_tol=1e-4)

    # genuine continuation happened between the two (not merely
    # re-reading the dat file's own starting point)
    assert final_k > k
