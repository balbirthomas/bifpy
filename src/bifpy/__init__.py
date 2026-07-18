"""bifpy: a Python interface to Auto-07p.

Auto-07p is continuation and bifurcation software for ordinary
differential equations. Given an algebraic system f(u, p) = 0, or a
system of ordinary differential equations u'(t) = f(u(t), p), subject
to one or more free parameters p, Auto-07p follows ("continues")
families of solutions as a parameter is varied, and locates and
classifies the bifurcation points encountered along the way (folds,
branch points, Hopf bifurcations, period doublings, and so on). The
same boundary value algorithms used for ODEs also let Auto-07p analyse
periodic and connecting (homoclinic/heteroclinic) orbits, and certain
stationary and travelling wave solutions of parabolic partial
differential equations.

bifpy lets a user define such a model as ordinary Python functions,
using the same argument conventions as Scipy, and have that model
analysed by Auto-07p's Fortran continuation and bifurcation analysis
routines. bifpy talks to those Fortran routines directly through
Python's built-in ctypes module, with no generated wrapper code and no
third party binding tool.

This package is under active development. See docs/TODO.md in the
project repository for the current project plan and status.
"""
