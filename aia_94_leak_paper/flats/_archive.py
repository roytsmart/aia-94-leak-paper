"""
Fetch the history of the flat fields of the 94 Å channel and read it.

The history is built by :func:`aia_94_leak_paper.flats.build` and published
as an asset of a release of this repository, so that the article needs
neither JSOC nor the flat fields.
"""

import pathlib

import astropy.table

import aia_94_leak_paper

from .. import _releases
from ._build import filename

__all__ = [
    "load",
    "path",
    "sha256",
    "url",
    "version",
]

version: str = "flats-v2"
"""The release of this repository the history is an asset of."""

url: str = (
    "https://github.com/roytsmart/aia-94-leak-paper/releases/download/"
    f"{version}/{filename}"
)
"""Where the history is published."""

sha256: str = "2ac5750fc73578ac6bff6647e4ef84401709b4deca074722f018ee6d71cf1a50"
"""The SHA-256 digest of the history, checked after every download."""


def path(directory: None | pathlib.Path = None) -> pathlib.Path:
    """
    The file of the history, downloaded and checked if needed.

    Parameters
    ----------
    directory
        Where the archives are kept,
        :data:`aia_94_leak_paper.eclipses.directory_default` if :obj:`None`.
    """
    if directory is None:
        directory = aia_94_leak_paper.eclipses.directory_default
    return _releases.download(url, sha256, pathlib.Path(directory) / version / filename)


def load(directory: None | pathlib.Path = None) -> astropy.table.QTable:
    """
    The periods of the flat fields of the 94 Å channel: for each focal-plane
    filter (``WAVE_STR``), the flat field level 1 named (``FLAT_REC``), when
    it began and stopped naming it (``T_START``, ``T_STOP``), and its value
    at disk center (``CENTER``).

    Parameters
    ----------
    directory
        Where the archives are kept,
        :data:`aia_94_leak_paper.eclipses.directory_default` if :obj:`None`.
    """
    return astropy.table.QTable.read(path(directory), format="ascii.ecsv")
