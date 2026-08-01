"""Continuing five decoupled, identical copies of a Bratu-like
second-order boundary value problem - with bifpy's Auto Python API
(bifpy.auto).

This is a direct port of Auto-07p's own "tim" demo (see
examples/auto/README.md for the full demo correspondence table) - same
model and settings as the real demo's own single-run script
(tim.f90/c.tim/tim.auto). The real demo's own name for it: "A test
problem for timing AUTO" - Auto-07p's own internal benchmark for how
its own performance scales with `NDIM`, not a model from a specific
application; still a genuine boundary value problem, so it is ported
here like any other general-BVP demo.

The model is five independent copies of the same equation,
u1''=-PAR(1)*exp(u1) (the same nonlinearity `bratu_equation_fold_
continuation.py`'s own "exp" demo continues, here as a second-order
boundary value problem rather than a discretized PDE), each with u1=0
at both ends of the domain - a nonlinear eigenvalue-type nonlinearity,
turned into a first-order system of 10 state variables
(position/velocity pairs) by Auto-07p's own already-established
convention (see `linear_ode_eigenvalue_continuation.py`'s own
docstring for the general technique). Since every copy is identical,
every one of the five position components stays equal throughout (and
likewise for the five velocity components) - visible directly in the
values below.

The real demo's own `FUNC` computes `exp` itself via a manually
truncated 25-term Taylor series (its own `FEXP` function) rather than
calling a library `exp` - `fexp` below reproduces that exact
truncation (negligibly different from `math.exp` at the small
argument values this demo reaches, but the real demo's own algorithm
nonetheless, not merely a floating-point-precision quirk - see
examples/auto/README.md's own note on `float(numpy.float32(...))` for
a related but different kind of small, deliberate discrepancy).

Every value below matches the real installed Auto-07p (the auto-07p
Debian package) running tim.auto unmodified, digit for digit.

Ends by plotting the branch with bifpy.diagrams.bifurcation_diagram:
the reaction rate (icu[0], PAR(1)) against the solution measure. tim
ships no plaut04.rc of its own and its own tim.auto never calls plot()
either - this matches abc's own axis choice (a plain 2D bifurcation
diagram, first icu entry against the solution measure), the same
default this directory already uses whenever a real demo has no view
of its own to match. Uses coloring="type" rather than stability -
IPS_GENERAL_BVP has no evaluated stability, matching
bratu_equation_fold_continuation.py's own reasoning.

Run this example with:

    source .venv/bin/activate
    python examples/auto/replicated_bratu_timing_benchmark_continuation.py
"""

import matplotlib.pyplot as plt

from bifpy import auto, diagrams

OSCILLATOR_COUNT = 5


def fexp(u):
    """Auto-07p's own tim demo's own FEXP: a manually truncated
    25-term Taylor series for exp(u), not a call to a library exp -
    see the module's own docstring for why this is reproduced exactly
    rather than simplified to `math.exp`.
    """
    terms = 25
    result = 1.0
    term = result
    for k in range(1, terms + 1):
        term = term * u / k
        result += term
    return result


def replicated_bratu(state, parameters):
    """Five decoupled copies of u1''=-PAR(1)*exp(u1), each turned into
    a first-order pair (position, velocity) - matching Auto-07p's own
    tim demo's own FUNC exactly, including its own FEXP (see above).
    """
    reaction_rate = parameters[0]
    field = [0.0] * (2 * OSCILLATOR_COUNT)
    for i in range(OSCILLATOR_COUNT):
        position_index, velocity_index = 2 * i, 2 * i + 1
        field[position_index] = state[velocity_index]
        field[velocity_index] = -reaction_rate * fexp(state[position_index])
    return field


def starting_point(state, parameters, normalized_time):
    """The trivial all-zero starting point - matching Auto-07p's own
    tim demo's own STPNT exactly.
    """
    for i in range(2 * OSCILLATOR_COUNT):
        state[i] = 0.0


def boundary_conditions(state_at_left, state_at_right, parameters):
    """Each copy's own position component is 0 at both ends of the
    domain - matching Auto-07p's own tim demo's own BCND exactly.
    """
    residuals = [0.0] * (2 * OSCILLATOR_COUNT)
    for i in range(OSCILLATOR_COUNT):
        position_index, velocity_index = 2 * i, 2 * i + 1
        residuals[position_index] = state_at_left[position_index]
        residuals[velocity_index] = state_at_right[position_index]
    return residuals


def print_points(points):
    for point in points:
        if point.point_type.name == "REGULAR":
            continue
        print(f"  {point.point_type.name:<21}  label={point.label:<3}  "
              f"reaction_rate={point.parameters['PAR(1)']:12.6f}  state={list(point.state)}")


def main():
    settings = dict(
        ips=auto.IPS_GENERAL_BVP, ndim=2 * OSCILLATOR_COUNT, npar=1,
        nbc=2 * OSCILLATOR_COUNT,  # position = 0 at both ends, for each of the five copies
        nint=0,                    # no integral constraints
        ntst=100, ncol=4, iad=3,   # mesh discretization settings
        isp=1, isw=1, mxbf=10,     # inert for this problem type, kept for settings-fidelity with the real demo's own c.tim
        iads=0,                    # fixed step size - the real demo's own timing benchmark keeps this constant on purpose
        itmx=8, itnw=5, nwtn=3,    # Auto-07p's own Newton-iteration tuning constants
        jac=0,                     # let Auto-07p compute the equations' Jacobian itself
        ds=0.01, dsmin=0.01, dsmax=0.05,  # a fixed step size (dsmin == dsmax == ds), matching iads=0 above
        epsl=1e-4, epsu=1e-4, epss=1e-4,  # convergence tolerances
        iid=2,                     # write regular diagnostic output to fort.9
        iplt=0,                    # report the L2-norm as the solution measure (Auto-07p's own default)
        nmx=10, npr=10,            # stop after at most 10 computed points; print every 10th
    )
    result = auto.run(
        replicated_bratu, starting_point, settings, icu=[1],
        bcnd=boundary_conditions,
    )
    print_points(result.branches[0].points)

    ax = diagrams.bifurcation_diagram(result, x=0, y="solution_measure")
    ax.set_xlabel("reaction rate")
    ax.set_title("tim: replicated Bratu timing benchmark")
    plt.show()


if __name__ == "__main__":
    main()
