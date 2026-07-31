"""bifpy.views: an interactive 3D viewer for bifpy's own results (see
bifpy.results), built on PyVista - Auto-07p's own PLAUT04 tool's
direct equivalent (see the manual's "The Plotting Tool PLAUT04"
chapter).

This is a separate package from bifpy.diagrams (matplotlib-based
static 2D/3D plots) deliberately, not just for naming symmetry with
that package's own convention ("diagram" means static, "view" means
interactive - see bifpy.diagrams's own module docstring) but for a
concrete dependency reason: PyVista pulls in VTK, one of the heavier
dependency additions in the scientific Python stack, and
bifpy.diagrams has no need for it at all. Installing bifpy itself
never requires PyVista; only importing bifpy.views does (install with
`pip install bifpy[views]`).

One class, Viewer, covers both of Auto-07p's own diagram types, the
same way bifpy.diagrams's own two functions do:

    viewer = Viewer()
    viewer.bifurcation_view(result, x=0, y="solution_measure", z="branch_number")
    viewer.solution_view(orbit, x=0, y=1, z="t")
    viewer.show()

Unlike bifpy.diagrams's own functions (each a single, static-until-
redrawn call), a Viewer is a persistent object - it remembers what it
last drew, so a second call either overlays onto the first or replaces
it, depending on which method was called last (see Viewer.solution_view/
bifurcation_view's own clear argument for the exact rule) - the same
role Auto-07p's own PLAUT04 application plays. A Viewer is exclusively
3D - solution_view/bifurcation_view always need x, y, and z; for 2D, or
for an axis that is not meaningful in 3D, use bifpy.diagrams instead.

Two top-level convenience functions, solution_view/bifurcation_view,
are also provided for the common "just show me this one thing" case -
each one creates a fresh Viewer, draws, displays it immediately, and
returns the Viewer in case you want to keep using it (the same
"always fresh" pattern pyvista.plot() itself uses, confirmed directly
against its own source):

    from bifpy import views
    views.solution_view(orbit, x=0, y=1, z=2)

Neither Viewer.show() nor these convenience functions are lazy in the
same way bifpy.diagrams is about matplotlib.pyplot.show() - Viewer's
own solution_view/bifurcation_view *methods* never display anything on
their own (matching bifpy.diagrams's convention exactly), but these
two top-level *functions* do display immediately, by design - see each
one's own docstring.
"""

from bifpy.views._viewer import Viewer, bifurcation_view, solution_view

__all__ = ["Viewer", "bifurcation_view", "solution_view"]
