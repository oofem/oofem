# Configuration file for the Sphinx documentation builder.
#
# This file only contains a selection of the most common options. For a full
# list see the documentation:
# https://www.sphinx-doc.org/en/master/usage/configuration.html

# -- Path setup --------------------------------------------------------------

# If extensions (or modules to document with autodoc) are in another directory,
# add these directories to sys.path here. If the directory is relative to the
# documentation root, use os.path.abspath to make it absolute, like shown here.
#
import os
import sys
sys.path.insert(0, os.path.abspath('..'))
# doc/_ext holds the extensions shared by the OOFEM manuals.
sys.path.insert(0, os.path.abspath(os.path.join('..', '_ext')))

# Import shared settings
from global_conf import *


# -- Project information -----------------------------------------------------

project = 'OOFEM Theory Manual'

# -- General configuration ---------------------------------------------------

# Add any Sphinx extension module names here, as strings. They can be
# extensions coming with Sphinx (named 'sphinx.ext.*') or your custom
# ones.
extensions = ['oofemlatex']

# Add any paths that contain templates here, relative to this directory.
templates_path = ['_templates']

# List of patterns, relative to source directory, that match files and
# directories to ignore when looking for source files.
# This pattern also affects html_static_path and html_extra_path.
# templates/ holds a skeleton for authors of new chapters (template.rst and
# its LaTeX counterpart); it is not part of the manual.
exclude_patterns = ['_build', 'Thumbs.db', '.DS_Store', 'templates']


# -- Options for HTML output -------------------------------------------------

# The theme (alabaster), the page width and the figure sizing come from
# global_conf.py and doc/_static/oofem.css; do not set them per manual here.

# Add any paths that contain custom static files (such as style sheets) here,
# relative to this directory. They are copied after the builtin static files,
# so a file named "default.css" will overwrite the builtin "default.css".
html_static_path = ['../_static']
master_doc = 'index'