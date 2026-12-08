# Configuration file for the Sphinx documentation builder.
#
# This file only contains a selection of the most common options. For a full
# list see the documentation:
# https://www.sphinx-doc.org/en/master/usage/configuration.html

import os
import subprocess

# -- Path setup --------------------------------------------------------------

# If extensions (or modules to document with autodoc) are in another directory,
# add these directories to sys.path here. If the directory is relative to the
# documentation root, use os.path.abspath to make it absolute, like shown here.
#
# import os
# import sys
# sys.path.insert(0, os.path.abspath('.'))


# -- Project information -----------------------------------------------------

project = 'Zeltron++'
copyright = '2026, Benoit Cerutti'
author = 'Benoit Cerutti'

# The full version, including alpha/beta/rc tags
release = '1.0'

# Retrieve the current git branch and commit hash for versioning
def _run_git_command(args):
    """Return git command output from repo root, or 'unknown' on failure."""
    repo_root = os.path.abspath(os.path.join(os.path.dirname(__file__), '..'))
    try:
        with open(os.devnull, 'w') as devnull:
            return subprocess.check_output(
                ['git'] + args,
                cwd=repo_root,
                universal_newlines=True,
                stderr=devnull,
            ).strip()
    except Exception:
        return 'unknown'


git_branch = _run_git_command(['rev-parse', '--abbrev-ref', 'HEAD'])
git_commit = _run_git_command(['rev-parse', '--short=10', 'HEAD'])

rst_epilog = """
.. |git_branch| replace:: {git_branch}
.. |git_commit| replace:: {git_commit}
""".format(
    git_branch=git_branch,
    git_commit=git_commit,
)

# -- Master document ---------------------------------------------------------
# Explicitly set the master document to 'index' to avoid older Sphinx
# versions looking for 'contents.rst'.
master_doc = 'index'


# -- General configuration ---------------------------------------------------

# Add any Sphinx extension module names here, as strings. They can be
# extensions coming with Sphinx (named 'sphinx.ext.*') or your custom
# ones.
extensions = [
]

# Add any paths that contain templates here, relative to this directory.
templates_path = ['_templates']

# List of patterns, relative to source directory, that match files and
# directories to ignore when looking for source files.
# This pattern also affects html_static_path and html_extra_path.
exclude_patterns = ['_build', 'Thumbs.db', '.DS_Store']


# -- Options for HTML output -------------------------------------------------

# The theme to use for HTML and HTML Help pages.  See the documentation for
# a list of builtin themes.
#
html_theme = 'sphinx_rtd_theme'

# Add any paths that contain custom static files (such as style sheets) here,
# relative to this directory. They are copied after the builtin static files,
# so a file named "default.css" will overwrite the builtin "default.css".
html_static_path = ['_static']

html_css_files = [
    'my_theme.css',
]