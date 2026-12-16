"""Sphinx configuration for the uac-py documentation."""

import shutil
from importlib import metadata
from pathlib import Path

from sphinx.application import Sphinx

# -- Project information ---------------------------------------------------------------------------
project = "uac-py"
author = "Maximilian Kruse"
copyright = "2025, Maximilian Kruse"  # noqa: A001
try:
    release = metadata.version("uac-py")
except metadata.PackageNotFoundError:
    release = "unknown"

# -- General configuration -------------------------------------------------------------------------
extensions = [
    "sphinx.ext.autodoc",
    "sphinx.ext.autosummary",
    "sphinx.ext.napoleon",
    "sphinx.ext.intersphinx",
    "sphinx_copybutton",
    "sphinx_design",
    "myst_nb",
]
exclude_patterns = ["_build", "_templates", "**.ipynb_checkpoints"]
templates_path = ["_templates"]
default_role = "code"
nitpicky = True

# The key sequence types are aliases and are not documented as classes
nitpick_ignore_regex = [("py:class", r"uacpy\.common\.dict_utils\.KeySequence(Dict)?")]

# -- Markdown pages and notebooks ------------------------------------------------------------------
myst_enable_extensions = ["amsmath", "colon_fence", "dollarmath"]
myst_heading_anchors = 3
# The plots of the notebooks are interactive and need the example data, so the notebooks are
# rendered without executing them. They are executed by the test suite.
nb_execution_mode = "off"

# -- API documentation -----------------------------------------------------------------------------
autosummary_generate = True
autosummary_imported_members = False
# Types are documented in the docstrings
autodoc_typehints = "none"
autodoc_member_order = "bysource"
autodoc_default_options = {"members": True, "show-inheritance": True}
autodoc_class_signature = "separated"

napoleon_google_docstring = True
napoleon_numpy_docstring = False
napoleon_use_ivar = True

intersphinx_mapping = {
    "python": ("https://docs.python.org/3", None),
    "numpy": ("https://numpy.org/doc/stable", None),
    "scipy": ("https://docs.scipy.org/doc/scipy", None),
    "pyvista": ("https://docs.pyvista.org", None),
}
intersphinx_timeout = 10

# -- HTML output -----------------------------------------------------------------------------------
html_theme = "pydata_sphinx_theme"
html_title = "uac-py"
html_favicon = "images/logo_light.svg"
html_static_path = ["_static"]
html_css_files = ["custom.css"]
html_theme_options = {
    "github_url": "https://github.com/maximilian-kruse/uac-py",
    "logo": {"image_light": "images/logo_light.svg", "image_dark": "images/logo_dark.svg"},
    "navigation_with_keys": False,
    # The titles of the pages are long, further links go into a dropdown
    "header_links_before_dropdown": 3,
    "show_toc_level": 2,
    "footer_start": ["copyright"],
    "footer_end": ["theme-version"],
}


# -- Tutorial notebooks ----------------------------------------------------------------------------
def _copy_notebooks(app: Sphinx) -> None:
    """Copy the example notebooks into the source tree.

    The notebooks live in `examples/`. MyST resolves relative links against the real path of a
    document, which breaks for symlinks that point out of the source tree. Copies keep the
    relative links between the notebooks valid in the documentation and in Jupyter alike.
    """
    source = Path(app.confdir).parent / "examples"
    target = Path(app.confdir) / "tutorials"
    target.mkdir(exist_ok=True)
    for notebook in source.glob("*.ipynb"):
        shutil.copy2(notebook, target / notebook.name)


def setup(app: Sphinx) -> None:
    """Register the notebook copy step."""
    app.connect("builder-inited", _copy_notebooks)
