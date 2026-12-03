"""
A correction for the leak: a table of it, made from the fits to the
eclipses, for correcting images as their degradation is corrected.
"""

from ._table import extension, filename, leak, read, start, table, version, write

__all__ = [
    "extension",
    "filename",
    "leak",
    "read",
    "start",
    "table",
    "version",
    "write",
]
