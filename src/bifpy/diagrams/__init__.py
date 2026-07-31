"""bifpy.diagrams: visualization for bifpy's own results (see
bifpy.results) - Auto-07p's own solution and bifurcation diagrams,
drawn with matplotlib, matching the feature set of Auto-07p's own
PyPLAUT and PLAUT04 visualization tools (see the manual's "Plotting
Tool"/"The Plotting Tool PLAUT04" chapters).

Two functions cover Auto-07p's own two diagram types:

    bifurcation_diagram(result, x=0, y="solution_measure", z=None, ...)
        A computed quantity against a continuation parameter, across
        one or more solution branches.

    solution_diagram(orbit, x=0, y=1, z=None, ...)
        The shape of one or more computed solutions - a periodic
        orbit, a homoclinic orbit, a general boundary value problem's
        full mesh profile, or a single algebraic point - in phase
        space or against the independent variable.

Both draw a 2D diagram by default, or a 3D one (on a
mpl_toolkits.mplot3d.Axes3D) whenever a z axis is given - matching how
Auto-07p's own PyPLAUT plotting window already supports either from the
same function, rather than needing a separate 3D-specific entry point.
(That role is instead reserved for a future, still unbuilt, PLAUT04-
equivalent interactive viewer, with capabilities - real-time rotation,
tube rendering, orbit animation, Floquet-multiplier picking - that
matplotlib's own 3D projection cannot support.) Neither function calls
matplotlib.pyplot.show() itself; both return the Axes drawn on, so a
caller controls when (or whether) anything is displayed, and can keep
customizing or saving it afterward - matching Auto-07p's own
plot(hide=True) convention.

Example: run a continuation, then plot both of Auto-07p's own diagram
types for it side by side::

    import matplotlib.pyplot as plt
    from bifpy import auto, diagrams

    result = auto.run(func, stpnt, settings, icu=[1])

    fig, (bifurcation_axes, solution_axes) = plt.subplots(1, 2)
    diagrams.bifurcation_diagram(result, ax=bifurcation_axes)
    diagrams.solution_diagram(result.branches[0], ax=solution_axes, labels=True)
    plt.show()
"""

from bifpy.diagrams._bifurcation import bifurcation_diagram
from bifpy.diagrams._solution import solution_diagram

__all__ = ["bifurcation_diagram", "solution_diagram"]
