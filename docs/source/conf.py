import os
import sys

# The repository root, so that autodoc imports the classes as users do
# (labothappy.component...), and the package directory, which its modules
# import from (component..., connector...).
sys.path.insert(0, os.path.abspath('../..'))
sys.path.insert(0, os.path.abspath('../../labothappy'))

master_doc = 'index'  # This assumes 'index.rst' is in the 'source' directory


# -- Project information -----------------------------------------------------
project = 'LaboThApPy'
copyright = '2025, UCLouvain, ULiège and UMONS'
author = 'Elise Neven, Basile Chaudoir'
release = '1.0'

# -- General configuration ---------------------------------------------------
extensions = [
    'sphinx.ext.autodoc',   # To generate documentation from docstrings
    'sphinx.ext.napoleon',  # For Google/NumPy style docstrings
    'sphinx.ext.viewcode',  # Add links to highlighted source code
    'sphinx.ext.todo',      # Support for TODO notes
    'sphinx.ext.mathjax',  # For mathematical equations
    'nbsphinx',  # For including Jupyter Notebooks
    'sphinx_design',  # Cards and grids (home page)
    'sphinx_copybutton',  # "Copy" button on code blocks
    'sphinxcontrib.bibtex',  # Citations from .bib files
]

# -- Bibliography ------------------------------------------------------------
# references.bib: sources shared by several pages; models/<family>/references.bib:
# sources of the models of one family. Both are cited with :footcite:p:`key`,
# listed at the bottom of each page, and gathered on the Bibliography page.
# research/publications.bib: work that uses LaboThApPy (Publications page).
# A key must appear in one file only.
import glob as _glob
_here = os.path.dirname(os.path.abspath(__file__))
bibtex_bibfiles = (['references.bib', 'research/publications.bib']
                   + sorted(os.path.relpath(p, _here).replace(os.sep, '/')
                            for p in _glob.glob(os.path.join(_here, 'models', '*', 'references.bib'))))
bibtex_default_style = 'plain'
bibtex_reference_style = 'author_year'

# Copy only the code from prompts such as ">>>" and "$", not the prompts themselves.
copybutton_prompt_text = r">>> |\.\.\. |\$ "
copybutton_prompt_is_regexp = True

autodoc_mock_imports = [
    "matplotlib",
    "matplotlib.pyplot",
    "CoolProp",
    "CoolProp.CoolProp",
    "numpy",
    "scipy",
    "pyswarms",
    "joblib",
    "pandas",  # the real pandas fails on the mocked numpy
    "tqdm",
    # Imported by ejector_csteff.py but removed from the library in August 2026;
    # mocked so that the API section of the ejector page can be built.
    "labothappy.correlations.properties.void_fraction",
]

# Configure nbsphinx
nbsphinx_execute = 'auto'  # Options are 'auto', 'always', 'never'
nbsphinx_allow_errors = True

autodoc_member_order = 'bysource'
autodoc_typehints = 'description'

templates_path = ['_templates']
exclude_patterns = ['_build', 'Thumbs.db', '.DS_Store', '**/.ipynb_checkpoints']

# -- Options for HTML output -------------------------------------------------
# Furo on a white ground; the logo's orange is the only colour, used for links,
# the current page in the menu and the "note" boxes. Links take a darker orange
# than the logo (#C2410C, contrast 5.2:1 on white) so that they stay readable.
# Fonts: Sora for headings, Inter for text, JetBrains Mono for code, served from
# _static/fonts (docs/branding/fetch_fonts.py) so that no third party is contacted.
# The logo files are built by docs/branding/make_logo.py.
html_theme = 'furo'
html_static_path = ['_static']
html_css_files = ["fonts/fonts.css", "custom.css"]
html_title = "LaboThApPy"
html_favicon = "_static/logo/favicon.svg"

_ORANGE, _ORANGE_DARK_GROUND = "#C2410C", "#FB923C"
html_theme_options = {
    "light_logo": "logo/labothappy-horizontal.svg",
    "dark_logo": "logo/labothappy-horizontal-dark.svg",
    "sidebar_hide_name": True,  # the logo already carries the name
    "light_css_variables": {
        "font-stack": "Inter, -apple-system, BlinkMacSystemFont, 'Segoe UI', Helvetica, Arial, sans-serif",
        "font-stack--headings": "Sora, Inter, -apple-system, 'Segoe UI', sans-serif",
        "font-stack--monospace": "'JetBrains Mono', SFMono-Regular, Menlo, Consolas, monospace",
        "color-brand-primary": _ORANGE,
        "color-brand-content": _ORANGE,
        "color-brand-visited": "#9A3412",
        # Furo colours every top-level menu entry; keep the orange for the current page.
        "color-sidebar-link-text--top-level": "var(--color-foreground-primary)",
        "color-highlighted-background": "#FDEAD7",
        "color-admonition-title--note": "#EA5A0C",
        "color-admonition-title-background--note": "rgba(234, 90, 12, 0.12)",
    },
    "dark_css_variables": {
        "color-brand-primary": _ORANGE_DARK_GROUND,
        "color-brand-content": _ORANGE_DARK_GROUND,
        "color-brand-visited": "#FDBA74",
        "color-sidebar-link-text--top-level": "var(--color-foreground-primary)",
        "color-highlighted-background": "#4A2410",
        "color-admonition-title--note": _ORANGE_DARK_GROUND,
        "color-admonition-title-background--note": "rgba(251, 146, 60, 0.15)",
    },
}


def setup(app):
    # allow including files anywhere in the project
    app.add_config_value('allow_literal_include', True, 'env')

# -- Options for mathematical equations ------------------------------------------------

# MathJax settings
mathjax_path = 'https://cdn.jsdelivr.net/npm/mathjax@3/es5/tex-mml-chtml.js'



