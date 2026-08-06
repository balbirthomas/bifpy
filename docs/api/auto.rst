bifpy.auto
============

The Auto API - see :doc:`../tutorial/first_run` and
:doc:`../guide/running_continuations` for a guided introduction to
everything below; this page is the generated reference to its
docstrings directly.

Public API
--------------

.. automodule:: bifpy.auto
   :members:
   :undoc-members:
   :special-members: __init__

Internals
-------------

The modules below implement :mod:`bifpy.auto`'s public API above; see
:doc:`../reference/worker_architecture` for how the interpreted/ctypes
path's own modules fit together (in particular, why
:mod:`bifpy.auto._worker`/:mod:`bifpy.auto._capi` only ever run inside
a dedicated subprocess, never in the process a :mod:`bifpy.auto`
caller is running in), and
:doc:`../reference/native_execution_architecture` for
:mod:`bifpy.auto._transpile` and the ``transpile=True`` fast path's own
architecture.

.. automodule:: bifpy.auto._process
   :members:
   :undoc-members:

.. automodule:: bifpy.auto._worker
   :members:
   :undoc-members:

.. automodule:: bifpy.auto._capi
   :members:
   :undoc-members:

.. automodule:: bifpy.auto._parsing
   :members:
   :undoc-members:

.. automodule:: bifpy.auto._transpile
   :members:
   :undoc-members:
