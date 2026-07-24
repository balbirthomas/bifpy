"""Continuing a heteroclinic orbit connecting two equilibria of a
model of shearing instabilities, first with both equilibria solved for
during continuation, then repeated with them fixed at closed-form
values instead, then continued further in the opposite direction -
with bifpy's Auto Python API (bifpy.auto).

This is a direct port of Auto-07p's own "she" demo (see
examples/auto/README.md for the full demo correspondence table) - same
model, `JAC=1` analytic Jacobian, and settings as the real demo's own
three-run script (she.f90/c.she.1-3/she.auto), including its own
bundled she.dat starting orbit (examples/auto/data/she.dat, the same
`dat=` mechanism saddle_node_homoclinic_continuation.py's own docstring
explains at length).

The model (five real Fourier-mode amplitudes of a shearing-instability
pattern) is:

    p11ss' = p11ss*t02cs + p11ss*mu - p12cs*p01cs
    t02cs' = -(p11ss^2 + t02cs)
    p12cs' = p12cs*mu + p11ss*p01cs - 9*sigma*p12cs / (4*(sigma+1))
    p01cs' = (-q*sigma*a01cs/pi^2 - sigma*p01cs + 3*p11ss*p12cs*(1+1/sigma)) / 4
    a01cs' = zeta*(p01cs - a01cs) / 4

mu, q, sigma and zeta are PAR(1)-PAR(4); mu (the only one ever
continued here) is the pattern's own growth-rate parameter. This
example's own docstring names the state components with these same
Fourier-mode names, rather than u1..u5, matching the real demo's own
variable names directly (see the real demo's own comments in
she.f90's own FUNC).

The equilibrium at the origin (t02cs=-mu, p11ss=sqrt(mu), everything
else 0) and the equilibrium at the true origin (every component 0)
are hyperbolic saddles for suitable mu - Run 1 continues a
heteroclinic orbit connecting them with both equilibria genuinely
solved for during continuation (Auto-07p's own IEQUIB=-2 - the same
"solved for" convention tests/test_homcont_heteroclinic_solved_equilibria.py
already verifies, here with a real, distinct model rather than a
textbook pendulum). Run 2 repeats the same connection with both
equilibria instead fixed at their own closed-form values (IEQUIB=-1,
set via pvls below - the same convention
tests/test_homcont_heteroclinic.py already verifies) - the real demo's
own explicit point of comparison between the two IEQUIB conventions.
Run 3 restarts from run 2's own second point and continues the same
branch in the opposite direction.

Every value below matches the real installed Auto-07p (the auto-07p
Debian package) running she.auto unmodified.

Run this example with:

    source .venv/bin/activate
    python examples/auto/shearing_instability_heteroclinic_continuation.py
"""

import math
import pathlib

from bifpy import auto

SHE_DAT_PATH = pathlib.Path(__file__).parent / "data" / "she.dat"

_PI_SQUARED = math.pi ** 2


def shearing_instability(state, parameters):
    """The right-hand side of the shearing-instability model,
    evaluated at the given state (containing p11ss, t02cs, p12cs,
    p01cs, a01cs) and parameters (containing mu, q, sigma, zeta, in
    that order - matching Auto-07p's own she demo).
    """
    p11ss, t02cs, p12cs, p01cs, a01cs = state
    mu, q, sigma, zeta = parameters[0], parameters[1], parameters[2], parameters[3]
    return [
        p11ss * t02cs + p11ss * mu - p12cs * p01cs,
        -(p11ss ** 2 + t02cs),
        p12cs * mu + p11ss * p01cs - 9 * sigma * p12cs / (4 * (sigma + 1)),
        (-q * sigma * a01cs / _PI_SQUARED - sigma * p01cs + 3 * p11ss * p12cs * (1 + 1 / sigma)) / 4,
        zeta * (p01cs - a01cs) / 4,
    ]


def make_jac(icu):
    """Builds the shearing_instability/jac pair's own analytic-
    derivative half for the given icu, matching she.f90's own
    DFDU/DFDP exactly.
    """
    def jac(state, parameters):
        p11ss, t02cs, p12cs, p01cs, a01cs = state
        mu, q, sigma, zeta = parameters[0], parameters[1], parameters[2], parameters[3]
        d_equations_d_state = [
            [t02cs + mu, p11ss, -p01cs, -p12cs, 0.0],
            [-2 * p11ss, -1.0, 0.0, 0.0, 0.0],
            [p01cs, 0.0, mu - 9 * sigma / (4 * (sigma + 1)), p11ss, 0.0],
            [3 * p12cs * (sigma + 1) / (4 * sigma), 0.0,
             3 * p11ss * (sigma + 1) / (4 * sigma), -sigma / 4, -q * sigma / (4 * _PI_SQUARED)],
            [0.0, 0.0, 0.0, zeta / 4, -zeta / 4],
        ]
        column_by_index = {
            1: (p11ss, 0.0, p12cs, 0.0, 0.0),
            2: (0.0, 0.0, 0.0, -sigma * a01cs / (4 * _PI_SQUARED), 0.0),
            3: (0.0, 0.0, -9 * p12cs / (4 * (sigma + 1) ** 2),
                (-q * a01cs / _PI_SQUARED - p01cs - 3 * p11ss * p12cs / sigma ** 2) / 4, 0.0),
            4: (0.0, 0.0, 0.0, 0.0, (p01cs - a01cs) / 4),
        }
        zero = (0.0,) * 5
        d_equations_d_icu = [
            [column_by_index.get(index, zero)[row] for index in icu]
            for row in range(5)
        ]
        return d_equations_d_state, d_equations_d_icu
    return jac


def starting_point(state, parameters, normalized_time):
    """Sets bifpy's starting point: mu=0.163875, q=0, sigma=0.5,
    zeta=0.2, a truncation length of 85.07, and initial guesses for
    both equilibria (the left one near (sqrt(mu), -mu, 0, 0, 0), the
    right one at the origin) - exactly Auto-07p's own she demo's own
    STPNT. The state itself is discarded in favor of she.dat (see
    bifpy.auto.run's own docstring on dat=) - this example does not
    use normalized_time directly.
    """
    parameters[0] = 0.163875
    parameters[1] = 0.0
    parameters[2] = 0.5
    parameters[3] = 0.2
    parameters[auto.HOMCONT_ORBIT_LENGTH_INDEX - 1] = 85.07
    left_index = auto.HOMCONT_EQUILIBRIUM_STATE_INDEX - 1
    parameters[left_index] = 0.4048147
    parameters[left_index + 1] = -0.163875
    parameters[left_index + 2] = 0.0
    parameters[left_index + 3] = 0.0
    parameters[left_index + 4] = 0.0
    right_index = left_index + 5
    for offset in range(5):
        parameters[right_index + offset] = 0.0


def fixed_equilibria(state, parameters, extras):
    """Sets both equilibria from their own closed-form values in
    terms of mu (the left one at (sqrt(mu), -mu, 0, 0, 0), the right
    one at the origin) - matching Auto-07p's own she demo's own PVLS,
    used only when settings["iequib"] == -1 (Run 1's own IEQUIB=-2
    solves for both equilibria instead, needing no pvls callback at
    all - see bifpy.auto._worker's own docstring on stpnt/pvls for
    IEQUIB's full convention).
    """
    mu = parameters[0]
    left_index = auto.HOMCONT_EQUILIBRIUM_STATE_INDEX - 1
    parameters[left_index] = math.sqrt(mu)
    parameters[left_index + 1] = -mu
    parameters[left_index + 2] = 0.0
    parameters[left_index + 3] = 0.0
    parameters[left_index + 4] = 0.0
    right_index = left_index + 5
    for offset in range(5):
        parameters[right_index + offset] = 0.0


def print_points(points):
    for point in points:
        if point.point_type.name == "REGULAR":
            continue
        sigma, mu = point.parameters
        max_values = "  ".join(f"{value:9.6f}" for value in point.state)
        print(f"  {point.point_type.name:<15}  label={point.label:<3}  mu={mu:9.6f}  sigma={sigma:9.6f}  "
              f"max(p11ss,t02cs,p12cs,p01cs,a01cs)=({max_values})")


def main():
    base = dict(
        ips=auto.IPS_HOMCONT,      # continuing a heteroclinic orbit
        ndim=5,                    # five state variables: p11ss, t02cs, p12cs, p01cs, a01cs
        npar=21,                   # must fit both equilibria's own coordinates (HOMCONT_EQUILIBRIUM_STATE_INDEX + 2*ndim - 1)
        nbc=0, nint=0,             # Auto-07p works these out itself for a HomCont run
        ntst=35, ncol=4, iad=1,    # mesh: 35 intervals, 4 collocation points each, re-adapted every step
        ilp=0,                     # folds are not exercised by this example
        isp=0,                     # nor other special points
        mxbf=0,                    # no automatic branch tracing - matches the real demo's own MXBF=0
        iads=1,                    # let Auto-07p adapt its step size automatically
        itmx=10, itnw=7, nwtn=3,   # Auto-07p's own Newton-iteration tuning constants
        jac=1,                     # use the analytic Jacobian above (make_jac) - matches the real demo's own JAC=1
        rl0=-1e300, rl1=1e300,     # no bound on any free parameter
        a0=-1e300, a1=1e300,       # no bound on the solution measure
        iplt=0,                    # report the L2-norm as the solution measure (Auto-07p's own default)
        nunstab=-1, nstab=-1,      # detect each equilibrium's own stable/unstable manifold dimensions automatically
        itwist=0,                  # not a twisted heteroclinic orbit
        istart=1,                  # no special action needed for IPS_HOMCONT - matches homoclinic_bifurcation_electronic_circuit.py's own dat= convention
    )
    icu = [3, 1]  # sigma, then mu

    print("Run 1: continuing the heteroclinic orbit with both equilibria solved for (IEQUIB=-2)...")
    settings_1 = dict(base, nmx=30, npr=5, epsl=1e-7, epsu=1e-7, epss=1e-6,
                       ds=-0.02, dsmin=1e-5, dsmax=0.02, iequib=-2)
    result_1 = auto.run(
        shearing_instability, starting_point, settings_1, icu=icu,
        jac=make_jac(icu), dat=SHE_DAT_PATH,
    )
    print_points(result_1.branches[0].points)

    print("\nRun 2: repeating with both equilibria fixed at closed-form values (IEQUIB=-1)...")
    settings_2 = dict(settings_1, iequib=-1)
    result_2 = auto.run(
        shearing_instability, starting_point, settings_2, icu=icu,
        jac=make_jac(icu), pvls=fixed_equilibria, dat=SHE_DAT_PATH,
    )
    print_points(result_2.branches[0].points)
    labeled_points_2 = [p for p in result_2.branches[0].points if p.point_type.name != "REGULAR"]
    restart_point = labeled_points_2[1]

    print("\nRun 3: continuing the same branch in the opposite direction...")
    settings_3 = dict(settings_2, nmx=35, ds=-settings_2["ds"])
    result_3 = auto.restart(
        shearing_instability, settings_3, icu=icu, restart_point=restart_point,
        isw=1, jac=make_jac(icu), pvls=fixed_equilibria,
    )
    print_points(result_3.branches[0].points)


if __name__ == "__main__":
    main()
