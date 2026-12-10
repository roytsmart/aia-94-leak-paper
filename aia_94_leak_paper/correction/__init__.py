"""
A correction for the leak: a table of it, made from the fits to the
eclipses, for correcting images as their degradation is corrected.
"""

from ._table import (
    extension,
    filename,
    leak,
    published,
    read,
    sha256,
    start,
    table,
    url,
    version,
    wave_strs,
    write,
)
from ._update import report, update

__all__ = [
    "extension",
    "filename",
    "leak",
    "published",
    "read",
    "report",
    "sha256",
    "start",
    "table",
    "update",
    "url",
    "version",
    "wave_strs",
    "write",
]
