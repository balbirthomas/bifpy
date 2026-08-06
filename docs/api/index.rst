API Reference
=============

This part documents every public (and private) name in bifpy directly
from its own docstrings, using :mod:`sphinx.ext.autodoc` - a precise
lookup reference, not a tutorial. If you are looking for a guided
introduction instead, see :doc:`../tutorial/index`; for a systematic
but example-driven reference, see :doc:`../guide/index`.

Every private module (a leading underscore, e.g.
:mod:`bifpy.auto._capi`) is documented here to the same standard as
bifpy's public API, not hidden - see :doc:`../reference/package_layout`
for why bifpy's own internal structure is intentionally this
transparent, and for a guided tour of how these modules fit together
(this part, by contrast, is organized by *package*, alphabetically
within each, exactly mirroring bifpy's own source layout).

.. toctree::
   :maxdepth: 2

   auto
   results
   diagrams
   views
