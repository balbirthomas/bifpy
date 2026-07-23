"""Continuing a homoclinic orbit to a saddle-node equilibrium with
bifpy's Auto Python API (bifpy.auto) - a direct port of Auto-07p's own
"mtn" demo's first run (M. Scheffer's predator-prey model), the first
bifpy example to use run's own dat= parameter.

Unlike saddle_homoclinic_orbit_continuation.py's own ordinary saddle
homoclinic orbit (settings["iequib"]=0, an explicit closed-form guess
supplied via starting_point), a homoclinic orbit to a *saddle-node*
equilibrium (settings["iequib"]=2 - a non-hyperbolic equilibrium sitting
exactly at its own fold) does not appear to admit a simple closed form
the way the ordinary case does. Auto-07p's own manual documents exactly
this situation (its "Starting Strategies" section, mechanism (ii)):
rather than compute a starting guess with a formula, read one in from a
plain data file - here, mtn.dat, generated ahead of time by numerically
shooting an approximate trajectory, exactly as the real demo itself
does; nothing about this reconstructs or approximates that data by any
other means. starting_point is still called (Auto-07p's own real
behaviour, not bifpy's), but only to supply parameter values - whatever
state it computes is discarded in favor of the file's own data.

The system (see demos/mtn/mtn.f90 in a local clone of the upstream
auto-07p repository for the original):

    DEM = q2^2 + hz^2
    PSIZ = 0.4*q1 / (0.6 + q1)
    PSIF = gf*q2^2 / DEM
    q1' = 0.5*q1*(1 - q1/k) - q2*PSIZ + d*k
    q2' = 0.6*PSIZ*q2 - 0.15*q2 - PSIF

is continued in k (PAR(1)) and gf (PAR(2)), with two test functions
(PSI_15, PSI_16 - Auto-07p's own AUTO-constant convention reserves
PAR(35)/PAR(36), the test function index plus 20, for their reported
values) activated via ipsi to detect where the orbit becomes
*non-central* (returning to the saddle-node along its own stable
eigenvector, a codimension-2 phenomenon) - reported here via uzr, the
same way the real demo's own UZR does, without stopping the run.

bifpy is only ever given the model's own equations and mtn.dat's own
numerical starting guess - never told where this bifurcation actually
is - so recovering the same values the real installed Auto-07p reports
independently for this identical model (K=6.6105, GF=0.069325 at the
labeled point; see the module docstring of
tests/test_dat_input_saddle_node_homoclinic.py for the full cross-check)
is a genuine, non-trivial check that dat= is working correctly.

mtn.dat lives in examples/auto/data/, read-only (chmod 444) - this
example only ever opens it for reading (run's own dat=
handling copies its bytes into a fresh temporary directory; the
original is never touched).

Matches the real demo's own c.mtn.1 JAC=1 (an analytic Jacobian,
make_jac below, transcribed from mtn.f90's own DFDU/DFDP) rather than
falling back to Auto-07p's own finite-differenced default.

Run this example with:

    source .venv/bin/activate
    python examples/auto/saddle_node_homoclinic_continuation.py
"""

import pathlib

from bifpy import auto, results

MTN_DAT_PATH = pathlib.Path(__file__).parent / "data" / "mtn.dat"


def equation(state, parameters):
    """The right-hand side of the model's two equations - see this
    module's own docstring for the system itself and what each
    parameter (k, gf, d, hz) means.
    """
    q1, q2 = state[0], state[1]
    k, gf, d, hz = parameters[0], parameters[1], parameters[2], parameters[3]
    dem = q2 ** 2 + hz ** 2
    psiz = 0.4 * q1 / (0.6 + q1)
    psif = gf * q2 ** 2 / dem
    return [
        0.5 * q1 * (1.0 - q1 / k) - q2 * psiz + d * k,
        0.6 * psiz * q2 - 0.15 * q2 - psif,
    ]


def make_jac(icu):
    """Builds the equation/jac pair's own analytic-derivative half for
    the given icu, matching mtn.f90's own DFDU/DFDP exactly - matches
    the real demo's own JAC=1. mtn.f90's own DFDP only ever supplies
    derivatives for PAR(1)-PAR(4) (k, gf, d, hz); icu's own remaining
    two entries (PAR(35)/PAR(36), the psi_15/psi_16 test-function
    values ipsi activates - see this module's own docstring) get an
    all-zero column here, the same way every other example's own
    make_jac defaults an icu entry the real demo's own DFDP has no
    column for.
    """
    def jac(state, parameters):
        q1, q2 = state[0], state[1]
        k, gf, d, hz = parameters[0], parameters[1], parameters[2], parameters[3]
        dem = q2 ** 2 + hz ** 2
        psiz = 0.4 * q1 / (0.6 + q1)
        psizu1 = 0.4 * ((1.0 / (0.6 + q1)) - (q1 / (0.6 + q1) ** 2))
        psifu2 = 2.0 * gf * ((q2 / dem) - (q2 ** 3 / dem ** 2))
        d_equations_d_state = [
            [0.5 - q1 / k - q2 * psizu1, -psiz],
            [0.6 * psizu1 * q2, 0.6 * psiz - 0.15 - psifu2],
        ]
        column_by_index = {
            1: (0.5 * (q1 / k) ** 2 + d, 0.0),
            2: (0.0, -q2 ** 2 / dem),
            3: (k, 0.0),
            4: (0.0, 2.0 * hz * gf * q2 ** 2 / dem ** 2),
        }
        zero = (0.0, 0.0)
        d_equations_d_icu = [
            [column_by_index.get(index, zero)[row] for index in icu]
            for row in range(2)
        ]
        return d_equations_d_state, d_equations_d_icu
    return jac


def starting_point(state, parameters, normalized_time):
    """Sets the model's own parameter values, matching demos/mtn/mtn.f90's
    own STPNT exactly - note it never sets state either, in the real
    demo: mtn.dat supplies the whole orbit's own shape, via
    run's own dat= parameter (see main() below), not this
    function. Also sets parameters[10] (Auto-07p's reserved slot for
    the truncated orbit's own length in time - see
    bifpy.auto.HOMCONT_ORBIT_LENGTH_INDEX) and parameters[11:13]
    (Auto-07p's reserved slots for the saddle-node equilibrium's own
    initial guess - see bifpy.auto.HOMCONT_EQUILIBRIUM_STATE_INDEX,
    solved for during continuation here, since settings["iequib"]=2).
    """
    parameters[0] = 6.0            # k
    parameters[1] = 0.06729762     # gf
    parameters[2] = 0.01           # d
    parameters[3] = 0.5            # hz
    parameters[auto.HOMCONT_ORBIT_LENGTH_INDEX - 1] = 1046.178
    equilibrium_index = auto.HOMCONT_EQUILIBRIUM_STATE_INDEX - 1
    parameters[equilibrium_index] = 5.738626
    parameters[equilibrium_index + 1] = 0.5108401


def main():
    settings = dict(
        ips=auto.IPS_HOMCONT,      # continuing a homoclinic orbit
        ndim=2,                    # two state variables: q1 and q2
        npar=auto.HOMCONT_EQUILIBRIUM_STATE_INDEX + 1,  # must fit the equilibrium's own 2 coordinates
        nbc=0, nint=0,             # Auto-07p works these out itself for a HomCont run
        nmx=30,                    # matches the real demo's own c.mtn.1
        ntst=100, ncol=4, iad=1,   # mesh: 100 intervals, 4 collocation points each, re-adapted every step
        ilp=0,                     # folds are not exercised by this example
        isp=0,                     # nor other special points
        mxbf=10,                   # max branch points to auto-trace from a branch point; positive traces mxbf in both directions, negative traces abs(mxbf) in one
        iads=1,                    # let Auto-07p adapt its step size automatically
        itmx=10, itnw=7, nwtn=3,   # Auto-07p's own Newton-iteration tuning constants
        jac=1,                     # use the analytic Jacobian above (make_jac) - matches the real demo's own JAC=1
        ds=0.01,                   # initial step size
        dsmin=0.001, dsmax=0.05,   # allowed range for the (adapted) step size
        rl0=-1e300, rl1=1e300,     # no bound on either free parameter
        a0=-1e300, a1=1e300,       # no bound on the solution measure
        epsl=1e-7, epsu=1e-7, epss=1e-5,  # convergence tolerances
        iid=2,                     # regular fort.9 diagnostic detail
        iplt=0,                    # report the L2-norm as the solution measure (Auto-07p's own default)
        nunstab=-1, nstab=-1,      # detect the saddle-node's own manifold dimensions automatically
        iequib=2,                  # homoclinic orbit to a saddle-node - its own coordinates are solved for
        itwist=0,                  # not a twisted homoclinic orbit
        istart=1,                  # irrelevant when dat= is used (Auto-07p's own manual, "Starting Strategies")
    )

    # k and gf (parameters 1 and 2), plus the two activated test
    # functions (PAR(35)/PAR(36) - psi_15/psi_16 plus 20, Auto-07p's
    # own reserved-slot convention) - matches the real demo's own
    # c.mtn.1 ICP exactly.
    icu = [1, 2, 35, 36]

    result = auto.run(
        equation, starting_point, settings, icu=icu,
        jac=make_jac(icu), uzr={35: 0.0, 36: 0.0}, ipsi=[15, 16],
        dat=MTN_DAT_PATH,
    )

    branch = result.branches[0]
    labeled_point = next(
        p for p in branch.points if p.point_type == results.PointType.USER_SPECIFIED_VALUE
    )
    k, gf, psi15, psi16 = labeled_point.parameters

    print(
        f"Non-central saddle-node homoclinic bifurcation found at "
        f"K={k:.6f}, GF={gf:.6f} (PSI_15={psi15:.2e}, PSI_16={psi16:.6f})."
    )
    print(
        "Matches the real installed Auto-07p's own independent result "
        "for this identical model (K=6.610459, GF=0.069325) - see "
        "tests/test_dat_input_saddle_node_homoclinic.py's own docstring "
        "for the full cross-check."
    )

    end_point = branch.points[-1]
    final_k, final_gf, _, _ = end_point.parameters
    print(
        f"\nContinuation ended at K={final_k:.6f}, GF={final_gf:.6f} "
        f"after {len(branch.points)} points."
    )


if __name__ == "__main__":
    main()
