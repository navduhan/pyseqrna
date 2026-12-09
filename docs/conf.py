# Configuration file for the Sphinx documentation builder.
import importlib.util
import os
import sys

sys.path.insert(0, os.path.abspath(".."))

project = "PySeqRNA"
copyright = "2026, Naveen Duhan, KAABiL, Utah State University"
author = "Naveen Duhan"
release = "1.0.0"

_HAS_RTD_THEME = importlib.util.find_spec("sphinx_rtd_theme") is not None

extensions = [
    "sphinx.ext.autodoc",
    "sphinx.ext.napoleon",
    "sphinx.ext.viewcode",
    "sphinx.ext.mathjax",
]
if _HAS_RTD_THEME:
    extensions.append("sphinx_rtd_theme")

templates_path = ["_templates"]
exclude_patterns = ["_build", "Thumbs.db", ".DS_Store"]

# Render Attributes sections as :ivar: fields so @dataclass fields are not double-indexed
napoleon_use_ivar = True

# Mock optional runtime libraries only when absent in lightweight doc-build environments
_OPTIONAL_DOC_DEPS = (
    "adjustText",
    "anndata",
    "docx",
    "matplotlib",
    "openpyxl",
    "patsy",
    "psutil",
    "pyfastx",
    "pysam",
    "requests",
    "rpy2",
    "scipy",
    "seaborn",
    "sklearn",
    "statsmodels",
    "tabulate",
)
autodoc_mock_imports = [pkg for pkg in _OPTIONAL_DOC_DEPS if importlib.util.find_spec(pkg) is None]

html_theme = "sphinx_rtd_theme" if _HAS_RTD_THEME else "alabaster"
html_static_path = ["_static"]
