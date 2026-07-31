"""The Hopf bifurcation: a steady state losing stability to a family
of small periodic oscillations.

Builds on pitchfork_bifurcation.py - read that one first for branch
switching, though this example does not itself switch branches (see
periodic_orbit_from_hopf.py for switching directly onto the family of
periodic orbits this Hopf bifurcation gives rise to). This one
introduces a system with genuinely complex eigenvalues, and
bifpy.results.PointType.HOPF_BIFURCATION.

THE MODEL
=========

The textbook "supercritical Hopf normal form":

    x' = p*x - y - x*(x**2 + y**2)
    y' = x + p*y - y*(x**2 + y**2)

The origin (x, y) = (0, 0) is an equilibrium for every value of p (the
right-hand side of both equations is exactly zero there, regardless of
p). Linearizing the system at the origin gives the matrix
[[p, -1], [1, p]], whose eigenvalues are exactly p +/- i (a complex
conjugate pair, not a single real number the way
transcritical_bifurcation.py/pitchfork_bifurcation.py's own models
had) - so the origin is a stable spiral for p < 0 and an unstable one
for p > 0, with a Hopf bifurcation exactly at p = 0: the point where a
family of small periodic oscillations branches off. This is a
fundamentally different kind of bifurcation from a fold, transcritical,
or pitchfork - none of those needed complex eigenvalues at all, and
none of them produce oscillations.

bifpy is never told the eigenvalue formula above - it only ever sees
the two equations - so recovering the exact bifurcation location
(p = 0) and the exact eigenvalues p +/- i numerically, at every point,
is this example's own check that everything is working correctly.

This example also asks Auto-07p for its own diagnostic output
(settings["iid"] = 2), which lets bifpy report the actual eigenvalues
at every point (point.eigenvalues) - not just the STABLE/UNSTABLE
classification point.stability already gives, but the literal complex
numbers underneath it.

Run this example with:

    source .venv/bin/activate
    python examples/manual/hopf_bifurcation.py
"""

import matplotlib.pyplot as plt

from bifpy import auto, diagrams


def equation(state, parameters):
    """The right-hand side of the model's two equations, evaluated at
    the given state (containing x and y) and parameters (containing
    p).
    """
    x, y = state[0], state[1]
    p = parameters[0]
    return [
        p * x - y - x * (x ** 2 + y ** 2),
        x + p * y - y * (x ** 2 + y ** 2),
    ]


def starting_point(state, parameters, normalized_time):
    """Starts at the origin, p = -1 (stable there - see this module's
    own docstring)."""
    state[0] = 0.0
    state[1] = 0.0
    parameters[0] = -1.0


def main():
    settings = dict(
        ips=auto.IPS_EQUILIBRIUM,  # continuing equilibria of a system of ODEs
        ndim=2,                    # two state variables: x and y
        npar=1,                    # the model has one parameter: p
        nmx=50,                    # stop after at most 50 computed points
        ntst=20, ncol=4, iad=3,    # unused for an equilibrium; Auto-07p's own defaults
        ilp=1,                     # detect folds too, though none occur in this example
        isp=2,                     # detect every kind of special point Auto-07p knows about, including Hopf bifurcations
        mxbf=10,                   # max branch points to auto-trace from a branch point; not reached here
        iads=1,                    # let Auto-07p adapt its step size automatically
        itmx=9, itnw=5, nwtn=3,    # Auto-07p's own Newton-iteration tuning constants
        jac=0,                     # let Auto-07p compute the equations' Jacobian itself, by finite differences
        ds=0.1,                    # initial step size along the branch
        dsmin=0.001, dsmax=0.3,    # allowed range for the (adapted) step size
        rl0=-1.0, rl1=1.0,         # stop once p leaves the range [-1, 1]
        a0=-1e300, a1=1e300,       # no bound on the solution measure
        epsl=1e-7, epsu=1e-7, epss=1e-5,  # convergence tolerances
        iid=2,                     # write regular diagnostic output to fort.9 - this is what populates point.eigenvalues below
        iplt=0,                    # report the L2-norm as the solution measure (Auto-07p's own default)
    )

    result = auto.run(equation, starting_point, settings, icu=[1], unames={1: "x", 2: "y"})

    branch = result.branches[0]
    print(f"Computed {len(branch.points)} points along the branch of equilibria:")
    print()
    print(f"{'p':>10}  {'x':>10}  {'y':>10}  {'eigenvalues':<24}  {'stability':<10}  {'point type':<18}")
    for point in branch.points:
        p = point.parameters[0]
        x, y = point.state[0], point.state[1]
        # point.eigenvalues is a tuple of Python complex numbers, one
        # per state variable (two here) - the model's own
        # linearization eigenvalues at this exact point, populated
        # because settings["iid"] = 2 was requested above. Every
        # eigenvalue here should be p +/- i, exactly - printed
        # alongside p and the state itself as this example's own
        # check.
        eigenvalues = ", ".join(f"{v.real:+.4f}{v.imag:+.4f}j" for v in point.eigenvalues)
        print(
            f"{p:10.6f}  {x:10.6f}  {y:10.6f}  {eigenvalues:<24}  "
            f"{point.stability.name:<10}  {point.point_type.name:<18}"
        )

    # A single bifurcation_diagram call, using its own default y axis
    # (the solution_measure column - Auto-07p's own L2-norm,
    # sqrt(x**2 + y**2) here) rather than naming x or y specifically,
    # since the origin's own x and y are both exactly zero along this
    # entire branch (there is nothing to see plotting either one
    # alone) - only the solution measure and the Hopf marker itself
    # are informative here. Compare periodic_orbit_from_hopf.py, where
    # the amplitude sqrt(x**2 + y**2) becomes genuinely nonzero once
    # bifpy switches onto the family of periodic orbits bifurcating
    # from this same point.
    ax = diagrams.bifurcation_diagram(result, x=0)
    ax.set_title("Hopf bifurcation: equilibrium branch of x' = p*x - y - x*(x^2+y^2), ...")

    plt.show()


if __name__ == "__main__":
    main()
