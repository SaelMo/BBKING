import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

project = "BBKING"
copyright = "2026, Saad el Morabit"
author = "Saad el Morabit"
release = "0.1.0a1"

extensions = [
    "sphinx.ext.autodoc",
    "sphinx.ext.napoleon",
    "sphinx.ext.viewcode",
    "sphinxcontrib.bibtex",
]

bibtex_bibfiles = [str(Path(__file__).parent / "refs.bib")]
bibtex_default_style = "unsrt"
bibtex_reference_style = "label"

templates_path = ["_templates"]
exclude_patterns = ["_build", "Thumbs.db", ".DS_Store"]

autodoc_typehints = "none"
napoleon_google_docstring = False
napoleon_numpy_docstring = True
add_module_names = False

html_theme = "sphinx_rtd_theme"
html_static_path = ["_static"]
html_theme_options = {
    "navigation_depth": 3,
    "collapse_navigation": False,
}
