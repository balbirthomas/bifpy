Developer Reference
====================

This part is for contributing to bifpy itself, not for using it - see
:doc:`../tutorial/index`/:doc:`../guide/index` for that, and
:doc:`../api/index` for the generated API reference (also useful while
developing, but organized for a *user* looking something up, not for
a newcomer trying to understand the codebase as a whole). It gives
enough of an overview of bifpy's own code structure and design for a
new contributor to find their way around and start making changes
confidently - including the reasoning behind non-obvious design
choices, and the gotchas each one guards against, not just a tour of
what exists.

It assumes ordinary Python familiarity, but not necessarily any prior
exposure to :mod:`ctypes`, PyVista/VTK, or the numerical-continuation/
bifurcation-theory domain itself - each of those gets a short,
self-contained explanation the first time it matters. For the
mathematics itself (what a fold or a Hopf bifurcation is, what
pseudo-arclength continuation does), :doc:`../tutorial/index` and
:doc:`../guide/index` are the places that teach it properly, with
:doc:`../bibliography` for the primary literature; this part links to
them rather than re-explaining.

Read the chapters below in order for a first pass through the
codebase - each ends with a pointer to the next:

.. toctree::
   :maxdepth: 2

   package_layout
   vendoring
   worker_architecture
   file_formats
   native_execution_architecture
   visualization_architecture
   testing_conventions
