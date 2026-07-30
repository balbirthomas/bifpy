"""Computing a 1-reinjection homoclinic orbit near a saddle-node Hopf
bifurcation, via a heteroclinic homotopy start followed by an ordinary
two-parameter continuation, with bifpy's Auto Python API (bifpy.auto).

This is a direct port of Auto-07p's own "snh" demo's own `h1b` stage
(see examples/auto/README.md for the full demo correspondence table) -
same model, parameters, and settings as the real demo's own snh.f90/
h1b.auto, following its own three-run script exactly. `snh` is by far
the largest remaining demo in the reference clone's own `demos/`
directory - three genuinely independent sub-demos (`h1b`, `cb`, `tb`,
each its own `.auto` script, none restarting from either of the
others' own output) sharing one model. This module ports only `h1b`,
the smallest and simplest of the three (no `c.*` AUTO-constants file
exists for any of them, like `p2c`/`c2c` - every AUTO-constant is a
keyword argument to `run()`/`load()` here too) - `cb` and `tb` remain
unported for now.

The model (a normal-form-like unfolding of a saddle-node Hopf
bifurcation with global reinjection, in cylindrical-like coordinates
(x, y, phi), phi periodic) is

    x' = nu1*x - y - (-x)*sin(phi) - (x^2+y^2)*x + d*(2*cos(phi)+nu2)^2
    y' = nu1*y + x - (-y)*sin(phi) - (x^2+y^2)*y + pi*d*(2*cos(phi)+nu2)^2
    phi' = nu2 - (x^2+y^2) + 2*cos(phi)

with PAR(1..3) = (nu1, nu2, d). Two equilibria exist at x=y=0 for any
nu2 in (-2, 2): "a" at phi = -acos(-nu2/2) (equivalently
2*pi - acos(-nu2/2), the form this module's own `starting_point`
below uses to match `snh.f90`'s own `STPNT` exactly) and "b" at
phi = +acos(-nu2/2) - this run computes a homoclinic-like orbit that
leaves equilibrium "b", winds once around the periodic phi direction
("1-reinjection"), and returns to (a phase-shifted copy of) the same
equilibrium.

Run 1 starts from a small step away from equilibrium "b" along its
own unstable manifold, using Auto-07p's own `ISTART=3` homotopy method
(the same general idiom kdv/fnb/kpr already establish for a real
leading eigenvalue - here, matching this model's own saddle-node-Hopf
structure, the relevant eigenvalue pair is genuinely complex, so the
homotopy's own dummy parameters include an extra one, `omega =
PAR(20)`, this directory's first use of it) with `IEQUIB=-2`
(heteroclinic: both `snh.f90`'s own `STPNT` sets an explicit initial
guess for. Continuing backwards in time (`T = PAR(11)`, negative)
alongside `omega`, this run finds a genuine zero of `omega` - the
point where the orbit's own trajectory stops winding around the
unstable manifold's own rotating direction and settles onto the
straight-line approach to equilibrium "b" itself.

Run 2 continues that same orbit further backwards in time (`T`) and
`nu1` together, growing the truncated interval to `T=-2000` - a much
longer, more accurate approximation of the true heteroclinic
connection.

Run 3 restarts from there, switching `IEQUIB` from `-2` (heteroclinic,
solved for) to `1` (an ordinary homoclinic orbit - matching the by-now
familiar "collapse a homotopy-derived orbit back into an ordinary
one" idiom kdv's own final run and sib's own Runs 9/13/14 already
establish, `ISTART` switching from `3` back to `1` at the same time)
and continues the resulting orbit in `nu1` and `nu2` together, in both
directions from the same restart point - forwards, crossing twenty
folds in a row (`ILP=1`, `STOP=['LP20']` - a signature of the many
closely-spaced homoclinic tangencies this kind of reinjection
structure is known to produce), and backwards, to `nu2=-1.999`.

Every value below matches the real installed Auto-07p (the auto-07p
Debian package) running h1b.auto unmodified to 5-7 significant digits
throughout all three runs, at every labeled point along the way,
including every one of the twenty folds found in Run 3's own forward
direction.

Run this example with:

    source .venv/bin/activate
    python examples/auto/saddle_node_hopf_reinjection_homoclinic_continuation.py
"""

import math

from bifpy import auto


def saddle_node_hopf_rhs(state3, parameters):
    """The saddle-node-Hopf-with-reinjection model's own right-hand
    side - matching snh.f90's own RHS exactly. The four coefficients
    (alpha, s, c, beta) are fixed at their own literal values in the
    real source (-1, -1, 0, 0); `omega_coefficient` (the model's own
    local "omega" - a fixed constant equal to 1, unrelated to the
    reserved parameter PAR(20) of the same name Run 1 below continues)
    is renamed here to avoid confusion with that unrelated parameter.
    """
    x, y, phi = state3[0], state3[1], state3[2]
    nu1, nu2, d = parameters[0], parameters[1], parameters[2]
    alpha, s, c, omega_coefficient, beta = -1.0, -1.0, 0.0, 1.0, 0.0
    fp = 4.0 * math.atan(1.0) * d
    sphi = math.sin(phi)
    x2y2 = x * x + y * y
    cphinu = 2.0 * math.cos(phi) + nu2
    cphinu2 = cphinu * cphinu
    return [
        nu1 * x - omega_coefficient * y - (alpha * x - beta * y) * sphi - x2y2 * x + d * cphinu2,
        nu1 * y + omega_coefficient * x - (alpha * y + beta * x) * sphi - x2y2 * y + fp * cphinu2,
        nu2 + s * x2y2 + 2.0 * math.cos(phi) + c * x2y2 * x2y2,
    ]


def saddle_node_hopf_equations(state, parameters):
    """h1b's own FUNC - matching snh.f90's own FUNC restricted to its
    own NDIM==3 case (h1b never extends the system further; `cb`/`tb`
    would need the doubled/tripled NDIM==6/9/12 cases this module does
    not implement).
    """
    return saddle_node_hopf_rhs(state[0:3], parameters)


def starting_point(state, parameters, normalized_time):
    """Sets nu1=0.5, nu2=-1.88, d=0.01 (Run 1's own values here,
    matching h1b.auto's own `PAR={'nu1':0.5,'nu2':-1.88}` override -
    the real demo's own STPNT unconditionally computes every one of
    its own dependent quantities, below, from whatever nu1/nu2 are
    already set to by the time it runs, so this override needs to
    happen first, not after), codim=1 (PAR(4)), delta=-1e-5 (PAR(5)),
    eps=1e-6 (PAR(6)), the two homotopy equilibrium coordinates
    (PAR(11)-PAR(18) - equilibrium "b" is fully accounted for via
    `PAR(14)`/`PAR(17)`, its own plain and phase-shifted-by-2*pi phi
    coordinates) and the state at equilibrium "a" - matching snh.f90's
    own STPNT exactly (its own NDIM==3 base branch; the NDIM==9/12
    branches, needed only by `cb`/`tb`, are not implemented here).
    """
    nu1, nu2, d = 0.5, -1.88, 0.01
    parameters[0] = nu1
    parameters[1] = nu2
    parameters[2] = d
    parameters[3] = 1.0
    parameters[4] = -1e-5
    parameters[5] = 1e-6
    parameters[20] = 0.0
    parameters[21] = 0.0
    pi = math.pi
    parameters[10] = -0.1
    parameters[11] = 0.0
    parameters[12] = 0.0
    parameters[13] = math.acos(-nu2 / 2)
    parameters[14] = 0.0
    parameters[15] = 0.0
    parameters[16] = math.acos(-nu2 / 2) + 2 * pi
    parameters[17] = 0.01
    state[0] = 0.0
    state[1] = 0.0
    state[2] = 2 * pi - math.acos(-nu2 / 2)


def print_points(points, columns):
    for point in points:
        if point.point_type.name == "REGULAR":
            continue
        parameter_values = "  ".join(f"{name}={point.all_parameters[index]:14.8g}" for name, index in columns)
        print(f"  {point.point_type.name:<21}  label={point.label:<3}  {parameter_values}")


def _last_usable_point(points):
    return next(
        point for point in reversed(points)
        if point.point_type.name not in ("REGULAR", "ABNORMAL_TERMINATION")
    )


def main():
    base = dict(
        ips=auto.IPS_HOMCONT,
        ndim=3,
        npar=26,
        nbc=0, nint=0,
        ilp=0,
        itnw=7,
    )

    print("Run 1: homotopy backwards in time from equilibrium b (ISTART=3, IEQUIB=-2)...")
    settings_1 = dict(base, istart=3, iequib=-2, ds=-0.01)
    result_1 = auto.run(
        saddle_node_hopf_equations, starting_point, settings_1,
        icu=[11, 20], uzstop={20: 0.0},
    )
    print_points(result_1.branches[0].points, [("T", 10), ("omega", 19)])
    seed_2 = _last_usable_point(result_1.branches[0].points)

    print("\nRun 2: improving the connection, growing T to -2000...")
    settings_2 = dict(base, istart=3, iequib=-2, ds=-0.01, dsmax=10.0)
    result_2 = auto.restart(
        saddle_node_hopf_equations, settings_2,
        restart_point=seed_2, isw=1,
        icu=[11, 1], uzstop={11: -2000.0},
    )
    print_points(result_2.branches[0].points, [("T", 10), ("nu1", 0)])
    seed_3 = _last_usable_point(result_2.branches[0].points)

    print("\nRun 3: following the connection forwards and backwards (IEQUIB=1, ISTART=1)...")
    settings_3 = dict(base, iequib=1, istart=1, dsmin=1e-9, dsmax=0.005, ilp=1)
    result_forward = auto.restart(
        saddle_node_hopf_equations, dict(settings_3, ds=-0.005, ntst=200),
        restart_point=seed_3, isw=1,
        icu=[1, 2], uzstop={}, stop=["LP20"],
    )
    print("  forward (20 folds):")
    print_points(result_forward.branches[0].points, [("nu1", 0), ("nu2", 1)])

    result_backward = auto.restart(
        saddle_node_hopf_equations, dict(settings_3, ds=0.005, ntst=50),
        restart_point=seed_3, isw=1,
        icu=[1, 2], uzstop={2: -1.999},
    )
    print("  backward:")
    print_points(result_backward.branches[0].points, [("nu1", 0), ("nu2", 1)])


if __name__ == "__main__":
    main()
