"""
Fetch the archive of the frames of 94 Å around its switches between its
focal-plane filters and read it.

The archive is built by :func:`aia_94_leak_paper.switches.build` and
published as an asset of a release of this repository, so that building the
article needs neither JSOC nor the level-1 images.
"""

import dataclasses
import datetime
import pathlib

import astropy.time
import astropy.units as u
import named_arrays as na
import numpy as np
from astropy.io import fits

import aia_94_leak_paper

from .. import _releases
from ..eclipses._archive import _position, disk
from ._build import filename

__all__ = [
    "Switches",
    "load",
    "path",
    "read",
    "sha256",
    "url",
    "version",
]

version: str = "switches-v1"
"""The release of this repository the archive is an asset of."""

url: str = (
    "https://github.com/roytsmart/aia-94-leak-paper/releases/download/"
    f"{version}/{filename}"
)
"""Where the archive is published."""

sha256: str = "247faf2a383ab22f47fee6befffff5c9924efb1ddead9133aa25fb2afc7f3820"
"""The SHA-256 digest of the archive, checked after every download."""


def path(directory: None | pathlib.Path = None) -> pathlib.Path:
    """
    The file of the archive, downloaded and checked if needed.

    Parameters
    ----------
    directory
        Where the archives are kept,
        :data:`aia_94_leak_paper.eclipses.directory_default` if :obj:`None`.
    """
    if directory is None:
        directory = aia_94_leak_paper.eclipses.directory_default
    return _releases.download(url, sha256, pathlib.Path(directory) / version / filename)


@dataclasses.dataclass
class Switches:
    """
    The frames of 94 Å on each side of each end of its run through the thick
    focal-plane filter, averaged over square bins.

    Every image has the axes ``time``, ``y``, and ``x``, is level 0 (level 1
    put back into what the camera read,
    :func:`aia_94_leak_paper.eclipses.level_0`), and is not divided by the
    exposure time.
    """

    date: datetime.date
    """The day of the run."""

    images: dict[str, na.ScalarArray]
    """The frames of each group of :data:`aia_94_leak_paper.switches.groups`."""

    times: dict[str, na.ScalarArray]
    """The time each frame was observed (``T_OBS``), keyed as :attr:`images`."""

    exposures: dict[str, na.ScalarArray]
    """The exposure time of each frame, keyed as :attr:`images`."""

    closed: na.ScalarArray
    """
    The frames the camera took with its shutter closed on the days around
    the run, which are its dark.
    """

    flats: dict[str, na.ScalarArray]
    """
    The flat field level 1 was divided by through each filter, keyed
    ``THIN`` and ``THICK``, averaged over the same bins, with the axes ``y``
    and ``x``.
    """

    flat_records: dict[str, str]
    """The flat field of each filter as ``FLAT_REC`` names it, keyed as :attr:`flats`."""

    field: na.Cartesian2dVectorArray
    """
    The center of the field of the telescope, in bins from the corner of
    the first: the center of the circle the flat fields are defined within.
    """

    edge: u.Quantity
    """
    How far from the center of the field it ends, the radius of that circle:
    the flat fields are one beyond it.
    """

    binning: int
    """The side of the square bins, in pixels."""

    center: na.Cartesian2dVectorArray
    """The center of the solar disk, in bins from the corner of the first."""

    radius: float
    """The radius of the photosphere, in bins."""

    @property
    def position(self) -> na.Cartesian2dVectorArray:
        """The center of each bin, in solar radii from the center of the disk."""
        return _position(self.closed.shape, self.center, self.radius)

    @property
    def distance(self) -> na.ScalarArray:
        """How far the center of each bin is from the center of the field."""
        shape = self.closed.shape
        x = na.arange(0, shape["x"], axis="x") - self.field.x
        y = na.arange(0, shape["y"], axis="y") - self.field.y
        return np.sqrt(np.square(x) + np.square(y)) * self.binning * u.pix

    @property
    def quadrant(self) -> na.ScalarArray:
        """
        Which quadrant of the detector each bin is in, each read out by its
        own amplifier: 0 and 1 the left and right of the lower half, 2 and 3
        of the upper.
        """
        shape = self.closed.shape
        x, y = (na.arange(0, shape[a], axis=a) >= shape[a] / 2 for a in ("x", "y"))
        return 2 * y.astype(int) + x.astype(int)


def load(directory: None | pathlib.Path = None) -> Switches:
    """
    Read the archive.

    Parameters
    ----------
    directory
        Where the archives are kept,
        :data:`aia_94_leak_paper.eclipses.directory_default` if :obj:`None`.
    """
    return read(path(directory))


def read(path: pathlib.Path) -> Switches:
    """
    Read the file :func:`aia_94_leak_paper.switches.build` writes, from the
    archive or not.

    Parameters
    ----------
    path
        The file.
    """
    axes = ("time", "y", "x")
    images, times, exposures, flats, flat_records = {}, {}, {}, {}, {}
    with fits.open(path) as hdul:
        p = hdul[0].header
        for hdu in hdul[1:]:
            if hdu.name.endswith("_FRAMES"):
                key = hdu.name.removesuffix("_FRAMES")
                t = [s.strip().rstrip("Z") for s in hdu.data["T_OBS"]]
                times[key] = na.ScalarArray(
                    astropy.time.Time(t, scale="utc"), axes="time"
                )
                exposures[key] = na.ScalarArray(
                    np.array(hdu.data["EXPTIME"], dtype=float) * u.s, axes="time"
                )
            elif hdu.name.startswith("FLAT_"):
                key = hdu.name.removeprefix("FLAT_")
                flats[key] = na.ScalarArray(
                    np.array(hdu.data, dtype=float), axes=("y", "x")
                )
                flat_records[key] = hdu.header["FLAT_REC"]
            else:
                images[hdu.name] = na.ScalarArray(
                    np.array(hdu.data, dtype=float) * u.DN, axes=axes
                )
    binning = p["BINNING"]
    center, radius = disk(p, binning)
    closed = images.pop("CLOSED")
    times.pop("CLOSED")
    exposures.pop("CLOSED")
    return Switches(
        date=datetime.date.fromisoformat(p["DATE_RUN"]),
        images=images,
        times=times,
        exposures=exposures,
        closed=closed,
        flats=flats,
        flat_records=flat_records,
        field=na.Cartesian2dVectorArray(
            x=(p["FIELD_X"] - (binning - 1) / 2) / binning,
            y=(p["FIELD_Y"] - (binning - 1) / 2) / binning,
        ),
        edge=p["FIELD_R"] * u.pix,
        binning=binning,
        center=center,
        radius=radius,
    )
