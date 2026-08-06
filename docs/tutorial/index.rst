Tutorial
========

This tutorial teaches numerical continuation and bifurcation analysis
with bifpy from first principles, building up one idea at a time. It
assumes the calculus, linear algebra, and ordinary differential
equations background of a typical undergraduate science or
engineering degree, but *not* any prior exposure to bifurcation theory
or to Auto-07p itself - every mathematical idea is explained as it is
first needed, alongside the bifpy code that puts it to work.

If you already know Auto-07p and just want a systematic reference to
bifpy's own API and conventions, skip ahead to :doc:`../guide/index`
instead - the User Guide assumes the concepts this tutorial teaches
and instead documents the *complete* space of what bifpy can do,
chapter for chapter alongside Auto-07p's own manual. Coming back here
first is still worthwhile even for an experienced Auto-07p user,
since bifpy's own Python calling convention (plain functions and
dicts, not files) differs enough from Auto-07p's own CLUI that a few
chapters here will save time later.

Work through the chapters in order - each one builds directly on the
concepts (and often the exact running example) of the ones before it:

.. toctree::
   :maxdepth: 2

   introduction
   first_run
   following_a_branch
   special_points
   branch_switching
   periodic_orbits
   two_parameter_continuation
   general_bvps_and_connecting_orbits
   visualization
   next_steps
