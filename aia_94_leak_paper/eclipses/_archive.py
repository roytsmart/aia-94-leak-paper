"""
Fetch the archive of eclipse ingresses and read a day from it.

The archive is built by :func:`aia_94_leak_paper.eclipses.build` and
published as an asset of a release of this repository, so that building the
article needs neither JSOC nor the level-1 images.
"""

import collections.abc
import dataclasses
import datetime
import os
import pathlib

import astropy.time
import astropy.units as u
import named_arrays as na
import numpy as np
from astropy.io import fits

from .. import _releases

__all__ = [
    "Eclipse",
    "archive",
    "at_center",
    "directory_default",
    "disk",
    "load",
    "read",
    "sha256",
    "url",
    "version",
]

version: str = "eclipses-v4"
"""The release of this repository the archive is an asset of."""

url: str = (
    "https://github.com/roytsmart/aia-94-leak-paper/releases/download/"
    f"{version}/aia-94-eclipses.tar"
)
"""Where the archive is published."""

sha256: str = "51fbb7e9e49df012a2ff9ba0bd0791fffb48c17b956cdfec661954f30eedba21"
"""The SHA-256 digest of the archive, checked after every download."""

directory_default = pathlib.Path(
    os.environ.get(
        "AIA_94_LEAK_CACHE",
        pathlib.Path.home() / ".cache" / "aia_94_leak_paper",
    )
)
"""
Where the archive is kept, ``~/.cache/aia_94_leak_paper`` unless the
``AIA_94_LEAK_CACHE`` environment variable says otherwise.
"""


def archive(directory: None | pathlib.Path = None) -> pathlib.Path:
    """
    The directory of the extracted archive, downloaded and checked if needed.

    Parameters
    ----------
    directory
        Where the archive is kept, :data:`directory_default` if :obj:`None`.
    """
    if directory is None:
        directory = directory_default
    return _releases.extract(url, sha256, pathlib.Path(directory) / version)


def disk(
    header: collections.abc.Mapping[str, float], binning: int
) -> tuple[na.Cartesian2dVectorArray, float]:
    """
    The center of the solar disk, in bins from the corner of the first, and
    its radius, in bins, for images averaged over square bins.

    Parameters
    ----------
    header
        The center of the disk, ``CRPIX1`` and ``CRPIX2``, and its radius,
        ``R_SUN``, in the pixels of level 1.
    binning
        The side of the square bins, in pixels.
    """
    center = na.Cartesian2dVectorArray(
        x=((header["CRPIX1"] - 1) - (binning - 1) / 2) / binning,
        y=((header["CRPIX2"] - 1) - (binning - 1) / 2) / binning,
    )
    return center, header["R_SUN"] / binning


def _position(
    shape: dict[str, int], center: na.Cartesian2dVectorArray, radius: float
) -> na.Cartesian2dVectorArray:
    """The center of each bin of an image, in solar radii from the center of the disk."""
    index = na.Cartesian2dVectorArray(
        x=na.arange(0, shape["x"], axis="x"),
        y=na.arange(0, shape["y"], axis="y"),
    )
    return (index - center) / radius


def at_center(
    flat: na.ScalarArray, center: na.Cartesian2dVectorArray, radius: float
) -> float:
    """
    The value of a flat field averaged over square bins at disk center, its
    median within a tenth of a radius of disk center.

    Parameters
    ----------
    flat
        The flat field, with the axes ``y`` and ``x``.
    center
        The center of the disk, in bins, as :func:`disk` gives it.
    radius
        The radius of the disk, in bins.
    """
    position = _position(flat.shape, center, radius)
    r = np.sqrt(np.square(position.x) + np.square(position.y))
    axes = ("y", "x")
    inner = (r < 0.1).ndarray_aligned(axes)
    return float(np.median(flat.ndarray_aligned(axes)[inner]))


@dataclasses.dataclass
class Eclipse:
    """
    The ingress of one eclipse, averaged over square bins.

    Every image has the axes ``time``, ``y``, and ``x``, is level 0 (level 1
    put back into what the camera read, :func:`aia_94_leak_paper.eclipses.level_0`),
    and is not divided by the exposure time. Read without its images
    (:func:`load` with ``images=False``), :attr:`images`, :attr:`times`,
    and :attr:`exposures` are empty.
    """

    date: datetime.date
    """The day of the eclipse."""

    images: dict[str, na.ScalarArray]
    """
    The images of each window and channel, keyed ``PRE94``, ``INGRESS94``,
    ``UMBRA94``, ``PRE171``, ``INGRESS171``, and ``UMBRA171``.
    """

    times: dict[str, na.ScalarArray]
    """The time each image was observed (``T_OBS``), keyed as :attr:`images`."""

    exposures: dict[str, na.ScalarArray]
    """The exposure time of each image, keyed as :attr:`images`."""

    flat: na.ScalarArray
    """
    The flat field the 94 Å images were divided by in level 1, averaged
    over the same bins, with the axes ``y`` and ``x``.
    """

    flat_record: str
    """The flat field the 94 Å images were divided by in level 1, as their ``FLAT_REC`` names it."""

    start: astropy.time.Time
    """When the 171 Å disk mean began to fall."""

    gone: astropy.time.Time
    """When the 171 Å disk mean fell below a hundredth of what it was before."""

    binning: int
    """The side of the square bins, in pixels."""

    center: na.Cartesian2dVectorArray
    """The center of the solar disk, in bins from the corner of the first."""

    radius: float
    """The radius of the photosphere, in bins."""

    @property
    def position(self) -> na.Cartesian2dVectorArray:
        """The center of each bin, in solar radii from the center of the disk."""
        return _position(self.flat.shape, self.center, self.radius)

    @property
    def flat_center(self) -> float:
        """
        The flat field at disk center, :func:`at_center` of :attr:`flat`,
        by which level 1 there is in the units of the detector.
        """
        return at_center(self.flat, self.center, self.radius)


def load(
    date: datetime.date,
    directory: None | pathlib.Path = None,
    images: bool = True,
) -> Eclipse:
    """
    Read one day from the archive.

    Parameters
    ----------
    date
        A day of :data:`aia_94_leak_paper.eclipses.dates`.
    directory
        Where the archive is kept, :data:`directory_default` if :obj:`None`.
    images
        Whether to read the images, which takes most of the time, or only
        the flat field and the disk.
    """
    return read(archive(directory) / f"aia94_eclipse_{date:%Y%m%d}.fits", images)


def read(path: pathlib.Path, images: bool = True) -> Eclipse:
    """
    Read the file of one day, as :func:`aia_94_leak_paper.eclipses.build`
    writes it, from the archive or not.

    Parameters
    ----------
    path
        The file.
    images
        Whether to read the images, which takes most of the time, or only
        the flat field and the disk.
    """
    data, times, exposures = {}, {}, {}
    with fits.open(path) as hdul:
        p = hdul[0].header
        binning = p["BINNING"]
        for hdu in hdul[1:]:
            if hdu.name != "FLAT94" and not images:
                continue
            if hdu.name.endswith("_FRAMES"):
                key = hdu.name.removesuffix("_FRAMES")
                t = [s.strip().rstrip("Z") for s in hdu.data["T_OBS"]]
                times[key] = na.ScalarArray(
                    astropy.time.Time(t, scale="utc"), axes="time"
                )
                exposures[key] = na.ScalarArray(
                    np.array(hdu.data["EXPTIME"], dtype=float) * u.s, axes="time"
                )
            elif hdu.name == "FLAT94":
                flat = na.ScalarArray(np.array(hdu.data, dtype=float), axes=("y", "x"))
                flat_record = hdu.header["FLAT_REC"]
            else:
                data[hdu.name] = na.ScalarArray(
                    np.array(hdu.data, dtype=float) * u.DN, axes=("time", "y", "x")
                )
    center, radius = disk(p, binning)
    return Eclipse(
        date=datetime.date.fromisoformat(p["DATE_ECL"]),
        images=data,
        times=times,
        exposures=exposures,
        flat=flat,
        flat_record=flat_record,
        start=astropy.time.Time(p["T_START"], scale="utc"),
        gone=astropy.time.Time(p["T_GONE"], scale="utc"),
        binning=binning,
        center=center,
        radius=radius,
    )
