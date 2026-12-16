"""
Create the figures and compile the LaTeX files for this article.
"""

from . import (
    correction,
    dems,
    eclipses,
    entrance,
    figures,
    filters,
    flats,
    noise,
    sections,
    tables,
    thick_filter,
)
from ._acronyms import acronyms
from ._authors import authors
from ._document import document, pdf
from ._keywords import keywords
from ._preamble import preamble
from ._variables import variables

__all__ = [
    "acronyms",
    "authors",
    "correction",
    "dems",
    "document",
    "eclipses",
    "entrance",
    "figures",
    "filters",
    "flats",
    "keywords",
    "noise",
    "pdf",
    "preamble",
    "sections",
    "tables",
    "thick_filter",
    "variables",
]
