# Configuration file for the Sphinx documentation builder.
#
# For the full list of built-in configuration values, see the documentation:
# https://www.sphinx-doc.org/en/master/usage/configuration.html

import importlib.metadata

# -- Project information -----------------------------------------------------
# https://www.sphinx-doc.org/en/master/usage/configuration.html#project-information

project = "bifpy"
copyright = "2026, Balbir Thomas"
author = "Balbir Thomas"

# Read from the installed package's own metadata (which pyproject.toml's
# own [project] table is the single source of truth for) rather than
# repeating the version number a second place here, where it could
# silently drift out of sync.
release = importlib.metadata.version("bifpy")
version = release

# -- General configuration ---------------------------------------------------
# https://www.sphinx-doc.org/en/master/usage/configuration.html#general-configuration

extensions = [
    # Renders LaTeX equations (both inline, :math:`...`/\(...\), and
    # display, .. math::/\[...\]) via MathJax - see "MathJax configuration"
    # below for the URL it loads.
    "sphinx.ext.mathjax",
    # Pulls the API Reference part's own pages from bifpy's docstrings
    # (already written in native Sphinx/reST - see AGENTS.md's own
    # Documentation Guidelines) rather than duplicating them by hand.
    "sphinx.ext.autodoc",
    # Adds a "source" link from each autodoc entry to its own
    # highlighted source. No network access needed (unlike
    # sphinx.ext.intersphinx, deliberately not used here, which fetches
    # remote inventories at build time - this documentation must also
    # build offline, e.g. in a future Debian package build).
    "sphinx.ext.viewcode",
]

# Every autodoc'd member (not just public ones) - bifpy's own private
# API (bifpy.auto._capi, bifpy.auto._worker, ...) is documented to the
# same standard as its public API (see AGENTS.md's own Documentation
# Guidelines: "both public and private API surface should be
# completely and extensively documented") and belongs in the reference
# too, not just what a leading underscore would otherwise hide.
autodoc_default_options = {
    "members": True,
    "private-members": True,
    "special-members": "__init__",
    "undoc-members": True,
}
# Document parameters/return values from each docstring's own
# :param:/:type:/:return:/:rtype: field list, in the order they were
# written, rather than alphabetizing them.
autodoc_member_order = "bysource"

templates_path = ["_templates"]
exclude_patterns = ["_build", "Thumbs.db", ".DS_Store"]

language = "en"

# -- Options for HTML output -------------------------------------------------
# https://www.sphinx-doc.org/en/master/usage/configuration.html#options-for-html-output

# alabaster is Sphinx's own built-in default theme - no separate
# install needed.
html_theme = "alabaster"
html_static_path = ["_static"]

# alabaster's own sidebar logo - path relative to _static/, not confdir
# (see alabaster's own about.html: `pathto('_static/' ~ theme_logo, 1)`).
html_theme_options = {
    "logo": "images/logo.svg",
    "logo_name": True,
}

# The browser-tab icon - a plain top-level Sphinx setting, unrelated to
# the theme option above, and resolved relative to confdir (this file's
# own directory) rather than _static/.
html_favicon = "_static/images/logo.svg"

# -- MathJax configuration ----------------------------------------------------
# https://www.sphinx-doc.org/en/master/usage/extensions/math.html#module-sphinx.ext.mathjax
#
# MathJax v2, loaded from its own CDN. Override with
# `sphinx-build -D mathjax_path=...` to load a different copy instead.
mathjax_path = (
    "https://cdnjs.cloudflare.com/ajax/libs/mathjax/2.7.9/"
    "MathJax.js?config=TeX-AMS-MML_HTMLorMML"
)
