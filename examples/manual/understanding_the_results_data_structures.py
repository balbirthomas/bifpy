"""A guided tour of bifpy.results - the object model every bifpy.auto
call returns, and every bifpy.diagrams function consumes - using only
plain matplotlib to display it, not bifpy.diagrams itself.

The first four examples in this manual (saddle_node_bifurcation.py,
transcritical_bifurcation.py, pitchfork_bifurcation.py,
hopf_bifurcation.py) each used a handful of fields from this object
model - point.parameters, point.state, point.point_type, and so on -
introducing each one only as it became relevant. This example instead
stops and looks at the whole model directly, field by field, using the
same Hopf normal form from hopf_bifurcation.py as familiar, already-
understood data to point at.

Every later example in this manual keeps using this same object model
- periodic_orbit_continuation.py adds one more piece of it
(bifpy.results.PeriodicOrbit, for when a single "point" is itself a
whole orbit rather than a single value) once that becomes relevant,
and homoclinic_orbit_continuation.py adds one further piece
(bifpy.results.HomoclinicOrbit) the same way - this example is the
place to come back to for everything else.

THE OBJECT MODEL, TOP TO BOTTOM
================================

    ContinuationResult          - what auto.run/auto.restart returns
        .branches                   - a tuple of SolutionBranch
            SolutionBranch
                .branch_number       - Auto-07p's own branch identifier
                .points              - a tuple of SolutionPoint, in computed order
                .labeled_points      - the subset actually saved with a label
                SolutionPoint
                    .parameters      - the continued parameter(s), a NamedValues
                    .state           - the state variable(s), a NamedValues
                    .solution_measure    - one summary number (Auto-07p's own L2-norm, by default)
                    .stability       - STABLE / UNSTABLE / NOT_EVALUATED
                    .point_type      - REGULAR, FOLD, HOPF_BIFURCATION, ...
                    .label           - 0, or a positive whole number if labeled
                    .tangent         - the curve's own direction here (for restarting)
                    .periodic_orbit, .homoclinic_orbit, ... - None for this example's
                        own problem type (an equilibrium) - see periodic_orbit_continuation.py
                        and homoclinic_orbit_continuation.py for when these are populated instead

Run this example with:

    source .venv/bin/activate
    python examples/manual/understanding_the_results_data_structures.py
"""

import matplotlib.pyplot as plt

from bifpy import auto, results


def equation(state, parameters):
    """x' = p*x - y - x*(x**2+y**2), y' = x + p*y - y*(x**2+y**2) - the
    same Hopf normal form as hopf_bifurcation.py; see that example for
    the model's own closed-form background."""
    x, y = state[0], state[1]
    p = parameters[0]
    return [
        p * x - y - x * (x ** 2 + y ** 2),
        x + p * y - y * (x ** 2 + y ** 2),
    ]


def starting_point(state, parameters, normalized_time):
    state[0] = 0.0
    state[1] = 0.0
    parameters[0] = -1.0


def main():
    settings = dict(
        ips=auto.IPS_EQUILIBRIUM, ndim=2, npar=1, nmx=50,
        ntst=20, ncol=4, iad=3,
        ilp=1, isp=2, mxbf=10, iads=1, itmx=9, itnw=5, nwtn=3, jac=0,
        ds=0.1, dsmin=0.001, dsmax=0.3,
        rl0=-1.0, rl1=1.0, a0=-1e300, a1=1e300,
        epsl=1e-7, epsu=1e-7, epss=1e-5,
        iid=2, iplt=0,
    )

    # --- 1. ContinuationResult ----------------------------------------
    #
    # Both of bifpy's two entry points (auto.run, used here, and
    # auto.restart - see pitchfork_bifurcation.py) return one of these.
    # Its only field of real interest is branches: almost always a
    # 1-tuple, as here, but Auto-07p can compute more than one branch
    # within a single run, when it automatically switches onto a newly
    # found branch point on its own (something a caller does not ask
    # for - contrast with auto.restart's own isw=-1, an explicit,
    # separate switch bifpy makes when told to, one run at a time -
    # see pitchfork_bifurcation.py).
    result = auto.run(equation, starting_point, settings, icu=[1], unames={1: "x", 2: "y"})
    print(f"result is a {type(result).__name__}")
    print(f"result.branches has {len(result.branches)} branch(es)")
    print(f"result.output_directory = {result.output_directory!r} "
          f"(None unless keep_output=True was passed to auto.run)")
    print()

    # --- 2. SolutionBranch ---------------------------------------------
    #
    # branch_number is Auto-07p's own identifier for this branch (not
    # necessarily 0 or 1 - it is whatever Auto-07p itself assigned).
    # points is a tuple of every SolutionPoint Auto-07p computed along
    # this branch, in the order it computed them - including ones that
    # were *not* specially saved (see SolutionPoint.label below).
    # labeled_points is the subset that were.
    branch = result.branches[0]
    print(f"branch.branch_number = {branch.branch_number}")
    print(f"branch has {len(branch.points)} points, of which "
          f"{len(branch.labeled_points)} are labeled")
    print()

    # SolutionBranch also supports name-based column access directly,
    # mirroring real Auto-07p's own Pointset - useful for a quick plot
    # without writing out a Python loop by hand (see part 5 below,
    # where this exact mechanism builds the plotted arrays):
    #
    #   branch['x']            -> a plain tuple, x at every point
    #   branch[3]               -> the SolutionPoint at position 3 (not label 3 - see PT vs LAB below)
    #   branch[3, 'x']          -> the same value as branch[3].state['x']
    #   branch[:5]              -> a new SolutionBranch holding just the first 5 points
    #   branch[['x', 'y']]      -> {'x': (...), 'y': (...)}
    print("branch['x'][:3] =", branch["x"][:3])
    print("branch[0] is a", type(branch[0]).__name__)
    print()

    # --- 3. SolutionPoint -----------------------------------------------
    #
    # Look closely at one single point: the Hopf bifurcation itself.
    hopf_point = next(p for p in branch.points if p.point_type == results.PointType.HOPF_BIFURCATION)

    print("One SolutionPoint in detail - the Hopf bifurcation found above:")
    print(f"  .branch_number  = {hopf_point.branch_number}  (which branch this point is on)")
    print(f"  .point_number   = {hopf_point.point_number}  (this point's own position along the branch, counting from 1 - Auto-07p's own \"PT\" column)")
    print(f"  .label          = {hopf_point.label}  (0 means \"not specially saved\"; a positive number is Auto-07p's own unique id for a saved point - see .is_labeled)")
    print(f"  .is_labeled     = {hopf_point.is_labeled}  (shorthand for label != 0)")
    print(f"  .point_type     = {hopf_point.point_type}  (one of the results.PointType members - see part 4 below)")
    print(f"  .point_type_code= {hopf_point.point_type_code}  (Auto-07p's own raw numeric code for point_type - its \"TY\" column, for cross-referencing the manual directly)")
    print(f"  .stability      = {hopf_point.stability}  (one of results.Stability - see part 4 below)")
    print(f"  .solution_measure = {hopf_point.solution_measure:.6f}  (one summary number - Auto-07p's own L2-norm of state, by default)")
    print()

    # .parameters and .state are this point's own values - a
    # results.NamedValues each (part 4 below explains that type
    # itself). parameters has one entry per parameter icu asked to
    # continue (just p here); state has one entry per state variable
    # the model declares (x and y here, in the same order as the state
    # argument to equation/starting_point above).
    print(f"  .parameters     = {hopf_point.parameters}  (this run's own continued parameter(s))")
    print(f"  .state          = {hopf_point.state}  (this model's own state variable(s))")
    print()

    # .tangent is the direction the solution curve was heading in at
    # this exact point (see results.Tangent's own docstring for the
    # full mathematical picture) - not usually inspected directly, but
    # it is exactly what bifpy passes along internally when this same
    # point is later used as an auto.restart call's own restart_point
    # argument (see pitchfork_bifurcation.py), letting Auto-07p resume
    # computing in the same direction rather than needing to
    # rediscover it from scratch.
    print(f"  .tangent.parameters = {hopf_point.tangent.parameters}")
    print(f"  .tangent.state      = {hopf_point.tangent.state}")
    print()

    # .all_parameters holds every one of the model's own parameter
    # values, including any this run held fixed rather than continuing
    # (there is only one parameter total in this model, so it is the
    # same single value as .parameters here - see
    # cusp_catastrophe_continuation.py for a model with more than one
    # parameter, where the two genuinely differ).
    print(f"  .all_parameters = {hopf_point.all_parameters}  (every model parameter, not just the continued one(s))")
    print()

    # .periodic_orbit, .homoclinic_orbit, .optimality_orbit, and
    # .boundary_value_solution are all None here - this model is a
    # plain equilibrium, where a "point" really is just a single (x, y)
    # value, with no extra shape of its own to store. These fields
    # exist for problem types where a single labeled point *is* an
    # entire orbit (a whole periodic cycle, for instance) - see
    # periodic_orbit_continuation.py for the first example where one of
    # these is actually populated, and what its own fields mean.
    print(f"  .periodic_orbit = {hopf_point.periodic_orbit}  (None - this problem type has no orbit shape of its own)")
    print()

    # A handful of further fields (.extended_state,
    # .active_parameter_count, .isw, .mesh_point_count, and others) hold
    # low-level restart bookkeeping bifpy.auto.restart itself needs to
    # write a correct restart file - see each field's own docstring in
    # bifpy/results.py if you need one of them directly; almost no
    # ordinary use of bifpy touches them, so they are not toured here.

    # --- 4. The three supporting types: NamedValues, PointType, Stability

    print("NamedValues - what .parameters/.state (and several other fields) actually are:")
    print(f"  type: {type(hopf_point.state).__name__}, a tuple subclass")
    print(f"  hopf_point.state[0]     = {hopf_point.state[0]}       (plain 0-indexed access, exactly like an ordinary tuple)")
    print(f"  hopf_point.state['x']   = {hopf_point.state['x']}       (the SAME value, looked up by the name given to unames={{1: 'x', 2: 'y'}} above)")
    print(f"  hopf_point.state.names  = {hopf_point.state.names}  (every position's own name - a real one where registered, else an auto-generated placeholder like \"U(2)\")")
    print()

    print("PointType - what kind of point Auto-07p reports finding:")
    print(f"  every point in this run: {sorted({p.point_type.name for p in branch.points})}")
    print("  the full vocabulary (see results.PointType's own docstring for what each one means):")
    print(f"  {[member.name for member in results.PointType]}")
    print()

    # Stability is deliberately three-valued rather than a plain
    # True/False: NOT_EVALUATED matters as its own, third answer for a
    # problem type (like saddle_node_bifurcation.py's own bare
    # algebraic equation) with no associated dynamics to be stable or
    # unstable in the first place - collapsing that into either True or
    # False would silently claim something Auto-07p never determined.
    # (Enum members do not carry their own individual docstrings at
    # runtime the way a class or function does - see each member's own
    # explanation directly in bifpy/results.py for the full picture;
    # summarized here instead of introspected.)
    stability_meanings = {
        results.Stability.STABLE: "every eigenvalue/Floquet multiplier indicates stability",
        results.Stability.UNSTABLE: "at least one eigenvalue/Floquet multiplier indicates instability",
        results.Stability.NOT_EVALUATED: "this problem type has no associated notion of stability at all",
    }
    print("Stability - a deliberately three-valued classification, not True/False:")
    for stability, meaning in stability_meanings.items():
        print(f"  {stability.name}: {meaning}")
    print()

    # --- 5. Plotting the branch directly with plain matplotlib ----------
    #
    # bifpy.diagrams.bifurcation_diagram (see every earlier example)
    # does exactly this kind of thing already, with far more
    # capability (styling, 3D, multiple branches, ...) - shown here by
    # hand instead, once, to make clear it is not magic: every value it
    # plots comes from the fields toured above, reachable the same way
    # in your own code whenever bifpy.diagrams does not already do
    # exactly what you need.
    fig, (measure_axes, eigenvalue_axes) = plt.subplots(1, 2, figsize=(10, 4))

    # "p" was never registered as a name (only unames was given to
    # auto.run above, not parnames), so it is read off position 0 in
    # each point's own .parameters directly, rather than by name.
    p_values = [point.parameters[0] for point in branch.points]
    measures = [point.solution_measure for point in branch.points]
    measure_axes.plot(p_values, measures, color="tab:blue")
    measure_axes.plot(
        hopf_point.parameters[0], hopf_point.solution_measure,
        marker="o", color="tab:red", linestyle="None", label="Hopf bifurcation",
    )
    measure_axes.set_xlabel("p")
    measure_axes.set_ylabel("solution_measure")
    measure_axes.set_title("Solution measure vs. p")
    measure_axes.legend()

    # Separating stable from unstable points by hand, the way
    # bifurcation_diagram's own stability=True option does internally,
    # to plot the real part of the leading eigenvalue - crossing zero
    # exactly at the Hopf point, the signature of this bifurcation.
    stable = [point for point in branch.points if point.stability == results.Stability.STABLE]
    unstable = [point for point in branch.points if point.stability == results.Stability.UNSTABLE]
    eigenvalue_axes.plot(
        [point.parameters[0] for point in stable],
        [point.eigenvalues[0].real for point in stable],
        marker="o", color="tab:blue", label="stable",
    )
    eigenvalue_axes.plot(
        [point.parameters[0] for point in unstable],
        [point.eigenvalues[0].real for point in unstable],
        marker="o", color="tab:orange", label="unstable",
    )
    eigenvalue_axes.axhline(0.0, color="gray", linestyle=":")
    eigenvalue_axes.set_xlabel("p")
    eigenvalue_axes.set_ylabel("Re(eigenvalue)")
    eigenvalue_axes.set_title("Real part of the leading eigenvalue vs. p")
    eigenvalue_axes.legend()

    fig.tight_layout()
    plt.show()


if __name__ == "__main__":
    main()
