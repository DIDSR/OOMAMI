"""Sphinx configuration for the implemented OOMAMI public API."""
from pathlib import Path
from shutil import which
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

import oomami

project = "OOMAMI"
author = "OOMAMI contributors"
release = oomami.__version__
version = release

extensions = [
    "sphinx.ext.autodoc",
    "sphinx.ext.autosummary",
    "sphinx.ext.doctest",
    "sphinx.ext.viewcode",
]
# Enable SVG-to-PDF conversion only for builds requested with ``-t pdf``.
if tags.has("pdf"):
    extensions.append("sphinxcontrib.inkscapeconverter")
    if sys.platform == "win32":
        # The console executable provides version output when stdout is piped.
        # Conda's Scripts/inkscape.exe launcher can return an empty response.
        inkscape_console = which("inkscape.com")
        if inkscape_console is None:
            conda_inkscape_console = Path(sys.prefix) / "Library" / "inkscape" / "inkscape.com"
            if conda_inkscape_console.is_file():
                inkscape_console = str(conda_inkscape_console)
        if inkscape_console is not None:
            inkscape_converter_bin = inkscape_console

root_doc = "index"
source_suffix = {".rst": "restructuredtext"}
exclude_patterns = ["_build", "_build_pdf", "Thumbs.db", ".DS_Store"]
language = "en"

autodoc_member_order = "bysource"
autodoc_typehints = "signature"
autodoc_class_signature = "mixed"
add_module_names = False
python_use_unqualified_type_names = True
autosummary_generate = False
default_role = "py:obj"

# No remote inventories or web assets are needed for a local HTML build.
html_theme = "alabaster"
html_title = f"OOMAMI {release} documentation"
html_short_title = "OOMAMI"
html_logo = "oomami-readme-logo.svg"
html_static_path = ["_static"]
html_css_files = ["custom.css"]
html_theme_options = {
    "description": "Outcome-Oriented Modeling of Adaptive, Marker-Informed therapy",
    "logo_name": False,
    "fixed_sidebar": True,
    "sidebar_width": "260px",
    "page_width": "1180px",
    "body_text": "#24343c",
    "head_font_family": "Georgia, serif",
    "font_family": "system-ui, sans-serif",
}
html_sidebars = {"**": ["about.html", "navigation.html", "searchfield.html"]}

latex_engine = "pdflatex"
latex_documents = [
    (root_doc, "pdf_version.tex", "OOMAMI Documentation", author, "manual"),
]

doctest_global_setup = "from oomami import *"
