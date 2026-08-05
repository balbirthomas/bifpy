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
]

templates_path = ["_templates"]
exclude_patterns = ["_build", "Thumbs.db", ".DS_Store"]

language = "en"

# -- Options for HTML output -------------------------------------------------
# https://www.sphinx-doc.org/en/master/usage/configuration.html#options-for-html-output

# alabaster is Sphinx's own built-in default theme - no separate
# install needed.
html_theme = "alabaster"
html_static_path = ["_static"]

# -- MathJax configuration ----------------------------------------------------
# https://www.sphinx-doc.org/en/master/usage/extensions/math.html#module-sphinx.ext.mathjax
#
# MathJax v2, loaded from its own CDN. Override with
# `sphinx-build -D mathjax_path=...` to load a different copy instead.
mathjax_path = (
    "https://cdnjs.cloudflare.com/ajax/libs/mathjax/2.7.9/"
    "MathJax.js?config=TeX-AMS-MML_HTMLorMML"
)
