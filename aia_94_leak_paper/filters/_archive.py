"""
Fetch the archive of the noise of AIA 94 Å through each of its focal-plane
filters and read a group of frames from it.

The archive is built by :func:`aia_94_leak_paper.filters.build` and
published as an asset of a release of this repository.
"""

import pathlib

import aia_94_leak_paper

from .. import _releases
from ..eclipses._archive import directory_default
from ._build import filename

__all__ = [
    "archive",
    "run",
    "sha256",
    "url",
    "version",
]

version: str = "filters-v4"
"""The release of this repository the archive is an asset of."""

url: str = (
    "https://github.com/roytsmart/aia-94-leak-paper/releases/download/"
    f"{version}/aia-94-filters.tar"
)
"""Where the archive is published."""

sha256: str = "eccc912010f973ed6f4bf6ce31f2d55f33c7020f9bb90719a685f97e42e78a80"
"""The SHA-256 digest of the archive, checked after every download."""


def archive(directory: None | pathlib.Path = None) -> pathlib.Path:
    """
    The directory of the extracted archive, downloaded and checked if needed.

    Parameters
    ----------
    directory
        Where the archive is kept,
        :data:`aia_94_leak_paper.eclipses.directory_default` if :obj:`None`.
    """
    if directory is None:
        directory = directory_default
    return _releases.extract(url, sha256, pathlib.Path(directory) / version)


def run(
    group: str,
    directory: None | pathlib.Path = None,
) -> "aia_94_leak_paper.noise.Run":
    """
    Read the noise of a group of frames from the archive.

    Parameters
    ----------
    group
        One of :data:`aia_94_leak_paper.thick_filter.groups`.
    directory
        Where the archive is kept,
        :data:`aia_94_leak_paper.eclipses.directory_default` if :obj:`None`.
    """
    return aia_94_leak_paper.noise.read(archive(directory) / filename(group))
