"""
Build the archive of eclipse ingresses from the AIA level-1 images at JSOC.

For each day in :data:`dates`, the ingress is found from the disk means of
the 171 Å channel, and the 94 Å and 171 Å images of three windows are
fetched: a few frames eight minutes before the ingress, every frame of the
ingress, and three minutes of the umbra just after the whole disk has set,
which are the dark reference.

Every image is put back into level 0 (:func:`level_0`), what the camera
read, and averaged over square bins. The flat field the 94 Å images were
divided by in level 1 is averaged over the same bins and kept with them.
Each day is written to a FITS file of its own.
"""

import datetime
import importlib.metadata
import pathlib

import numpy as np
from astropy.io import fits

from .. import _jsoc

__all__ = [
    "binned",
    "binning",
    "build",
    "channels",
    "ingress",
    "level_0",
]

binning: int = 16
"""The side of the square bins the images are averaged over, in pixels."""

channels: tuple[int, ...] = (94, 171)
"""The wavelengths of the channels in the archive, in angstroms."""


def binned(image: np.ndarray) -> np.ndarray:
    """
    An image averaged over square bins of :data:`binning` pixels on a side.

    Parameters
    ----------
    image
        The image, with the axes ``y`` and ``x``.
    """
    ny, nx = image.shape
    return image.reshape(ny // binning, binning, nx // binning, binning).mean(
        axis=(1, 3)
    )


def level_0(image: np.ndarray, flat: np.ndarray, dark: np.ndarray) -> np.ndarray:
    """
    An image of level 1 put back into level 0, what the camera read, in DN:
    the image times the flat field it was divided by, plus the dark of the
    pipeline it was less, rounded to whole DN.

    Where level 1 keeps quarters of a DN, as 94 Å does from 2018 August on,
    this is level 0 exactly. Where level 1 keeps whole DN, as 94 Å did before
    and 171 Å does, each pixel is within about a DN of it, which averaging
    over a bin makes small. The pixels the pipeline replaced as particle hits
    keep their replacements, since level 1 does not hold what they were.

    Parameters
    ----------
    image
        The image of level 1, with the axes ``y`` and ``x``.
    flat
        The flat field of the record its ``FLAT_REC`` names
        (:func:`aia_94_leak_paper._jsoc.flat`).
    dark
        The dark of the same record (:func:`aia_94_leak_paper._jsoc.dark`).
    """
    return np.round(image * flat + dark)


def ingress(date: datetime.date) -> tuple[np.datetime64, np.datetime64]:
    """
    When the 171 Å disk mean starts to fall on a day, and when it is gone.

    The disk mean is divided by the exposure time, since the automatic
    exposure control shortens the exposures in a flare, which would
    otherwise look like the start of an eclipse.

    Parameters
    ----------
    date
        A day of an eclipse season.
    """
    query = f"{_jsoc.series}[{date:%Y-%m-%d}T05:30:00Z/180m][171]"
    keys = _jsoc.retry(
        lambda: _jsoc.client().query(query, key="T_OBS,DATAMEAN,EXPTIME"),
        what=query,
    )
    keys = keys[keys.EXPTIME.astype(float) > 0.1]
    t = np.array([np.datetime64(s.rstrip("Z")) for s in keys.T_OBS])
    rate = (
        keys.DATAMEAN.astype(float).to_numpy() / keys.EXPTIME.astype(float).to_numpy()
    )
    order = np.argsort(t)
    t, rate = t[order], rate[order]
    before = np.median(rate[:60])
    falling = np.flatnonzero(rate < 0.97 * before)
    if not falling.size:
        raise ValueError(f"no eclipse on {date}")
    start = falling[0]
    gone = start + np.flatnonzero(rate[start:] < 0.01 * before)[0]
    return t[start], t[gone]


def build(
    date: datetime.date,
    cache: pathlib.Path,
    flats: pathlib.Path,
    output: pathlib.Path,
    darks: None | pathlib.Path = None,
) -> pathlib.Path:
    """
    Write the archive file of one day and return its path.

    Parameters
    ----------
    date
        A day of :data:`dates`.
    cache
        Where the level-1 images are kept, one directory per day. A file of
        the right name anywhere in the directory of its day is used rather
        than fetched again.
    flats
        Where the flat fields are kept.
    output
        Where to write the archive file.
    darks
        Where the darks are kept, ``flats`` if :obj:`None`.
    """
    if darks is None:
        darks = flats
    start, gone = ingress(date)
    # the dark is taken as soon as the visible disk has set everywhere, since
    # the offset of each readout quadrant drifts by about a hundredth of a DN
    # per second over minutes, a tenth of the leak in its first years
    windows = {
        "PRE": (start - np.timedelta64(8, "m"), 36),
        "INGRESS": (
            start - np.timedelta64(24, "s"),
            int((gone - start) / np.timedelta64(1, "s")) + 114,
        ),
        "UMBRA": (gone + np.timedelta64(120, "s"), 180),
    }
    day = cache / f"{date:%Y%m%d}"
    have = {p.name: p for p in day.rglob("aia*.fits")} if day.exists() else {}

    hdus = []
    header = None
    flat_records = set()
    calibration = {}
    for channel in channels:
        for group, (begin, seconds) in windows.items():
            records = _jsoc.records(begin, seconds, channel)
            images, rows = [], []
            for record in records:
                stamp = record["T_OBS"][:19].replace(":", "").replace("-", "")
                name = f"aia{channel}_{stamp}.fits"
                path = have.get(name) or _jsoc.fetch(
                    record["image"], day / str(channel) / name
                )
                with fits.open(path) as hdul:
                    h = hdul[1].header
                    image = hdul[1].data.astype(np.float32)
                if channel == 94:
                    flat_records.add(h["FLAT_REC"])
                if header is None:
                    header = h
                record_flat = h["FLAT_REC"]
                if record_flat not in calibration:
                    calibration[record_flat] = (
                        _jsoc.flat(record_flat, flats),
                        _jsoc.dark(record_flat, darks),
                    )
                images.append(binned(level_0(image, *calibration[record_flat])))
                rows.append(
                    (
                        h["T_OBS"],
                        h["EXPTIME"],
                        h["FSN"],
                        h["QUALITY"],
                        h["CRPIX1"],
                        h["CRPIX2"],
                        h["FLAT_REC"],
                    )
                )
            name = f"{group}{channel}"
            hdus.append(
                fits.CompImageHDU(
                    np.array(images),
                    name=name,
                    compression_type="GZIP_2",
                    quantize_level=0.0,
                )
            )
            columns = list(zip(*rows))
            hdus.append(
                fits.BinTableHDU.from_columns(
                    [
                        fits.Column("T_OBS", "26A", array=columns[0]),
                        fits.Column("EXPTIME", "E", unit="s", array=columns[1]),
                        fits.Column("FSN", "J", array=columns[2]),
                        fits.Column("QUALITY", "J", array=columns[3]),
                        fits.Column("CRPIX1", "E", array=columns[4]),
                        fits.Column("CRPIX2", "E", array=columns[5]),
                        fits.Column("FLAT_REC", "24A", array=columns[6]),
                    ],
                    name=f"{name}_FRAMES",
                )
            )

    # one flat field serves every 94 frame of an ingress
    if len(flat_records) != 1:
        raise ValueError(f"the 94 frames of {date} have flat fields {flat_records}")
    (flat_record,) = flat_records
    hdu = fits.CompImageHDU(
        binned(_jsoc.flat(flat_record, flats)),
        name="FLAT94",
        compression_type="GZIP_2",
        quantize_level=0.0,
    )
    hdu.header["FLAT_REC"] = (flat_record, "the flat field of the 94 frames")
    hdus.append(hdu)

    primary = fits.PrimaryHDU()
    p = primary.header
    p["DATE_ECL"] = (f"{date:%Y-%m-%d}", "the day of the eclipse")
    p["T_START"] = (
        np.datetime_as_string(start, unit="ms"),
        "171 disk mean begins to fall",
    )
    p["T_GONE"] = (
        np.datetime_as_string(gone, unit="ms"),
        "171 disk mean under 1% of before",
    )
    p["BINNING"] = (binning, "pixels averaged along each side of a bin")
    for key in (
        "CRPIX1",
        "CRPIX2",
        "CDELT1",
        "CDELT2",
        "R_SUN",
        "RSUN_OBS",
        "DSUN_OBS",
    ):
        p[key] = (header[key], "of the first 94 frame before the eclipse")
    p["UNITS94"] = ("DN", "94: level 0, despiked")
    p["UNITS171"] = ("DN", "171: level 0, despiked")
    p["CREATOR"] = (
        f"aia-94-leak-paper {importlib.metadata.version('aia-94-leak-paper')}",
        "",
    )

    output.mkdir(parents=True, exist_ok=True)
    path = output / f"aia94_eclipse_{date:%Y%m%d}.fits"
    fits.HDUList([primary] + hdus).writeto(path, overwrite=True)
    return path
