"""
Build the archive of the run of 94 Å through its thick focal-plane filter on
2026 December 3 from the AIA level-1 images at JSOC.

That day the channel observed through its thick focal-plane filter for an
hour and a half, while 304 Å, which shares its filter wheel, stayed on its
thin one, so that the wheel never crossed its open position and the frames
carry no artifact of it. The thick filter stops the leak and passes most of
the EUV, so the frames through the thin filter just before and after the
run, less those through the thick one beside them over what it passes of the
EUV, are the leak with the whole Sun up.

The frames on each side of each end of the run, the shutter-closed frames of
the same camera on the days around it, which are its dark, and the flat
fields of the two filters are put back into level 0
(:func:`aia_94_leak_paper.eclipses.level_0`), what the camera read, averaged
over square bins, and written to one FITS file.
"""

import datetime
import importlib.metadata
import pathlib

import numpy as np
import scipy.ndimage
from astropy.io import fits

from .. import _jsoc
from ..eclipses._build import binned, binning, level_0

__all__ = [
    "build",
    "date",
    "filename",
    "frames",
    "groups",
    "records",
]

date: datetime.date = datetime.date(2026, 12, 3)
"""The day of the run through the thick filter."""

frames: int = 12
"""How many frames are kept on each side of each end of the run."""

groups: tuple[str, ...] = ("START_THIN", "START_THICK", "END_THICK", "END_THIN")
"""
The groups of frames in the archive: the last through the thin filter before
the run and the first of the run, and the last of the run and the first
through the thin filter after it.
"""

filename: str = "aia94-thick-filter.fits"
"""The file the archive is written to and published as."""

_channel = 94
"""The wavelength of the channel, in angstroms."""

_windows = {
    "START": (np.datetime64("2026-12-03T17:47:00"), 660),
    "END": (np.datetime64("2026-12-03T19:20:00"), 840),
}
"""A window around each end of the run: when it begins and how many seconds it lasts."""

_closed = (np.datetime64("2026-12-02T00:00:00"), 4)
"""The days the shutter-closed frames are taken from: the first, and how many."""

_series_closed = "aia.lev1"
"""The series that holds the shutter-closed frames, which the series of EUV images leaves out."""


def _sides(records: list[dict]) -> dict[str, list[dict]]:
    """
    The frames on each side of the switch in a window: the last
    :data:`frames` through one filter and the first through the other,
    keyed ``THIN`` and ``THICK``.

    Frames whose ``QUALITY`` is not zero are left out and end a side: those
    of the routine check of the filters that followed the run are among
    them, and carry the artifact of the filter wheel.
    """
    clean = [r["QUALITY"] == 0 for r in records]
    filters = [r["WAVE_STR"].removeprefix(f"{_channel}_") for r in records]
    switch = next(i for i in range(1, len(records)) if filters[i] != filters[i - 1])
    before = []
    for i in range(switch - 1, -1, -1):
        if not clean[i] or filters[i] != filters[switch - 1]:
            if before:
                break
            continue
        before.insert(0, records[i])
    after = []
    for i in range(switch, len(records)):
        if not clean[i] or filters[i] == filters[switch - 1]:
            if after:
                break
            continue
        after.append(records[i])
    if len(before) < frames or len(after) < frames:
        raise ValueError(f"{len(before)} frames before the switch, {len(after)} after")
    return {
        before[0]["WAVE_STR"].removeprefix(f"{_channel}_"): before[-frames:],
        after[0]["WAVE_STR"].removeprefix(f"{_channel}_"): after[:frames],
    }


def records(segments: tuple[str, ...] = ("image",)) -> dict[str, list[dict]]:
    """
    The records of the frames of each group of :data:`groups`, as
    :func:`aia_94_leak_paper._jsoc.records` gives them.

    Parameters
    ----------
    segments
        The segments of each record to give the paths of.
    """
    result = {}
    for end, (begin, seconds) in _windows.items():
        sides = _sides(_jsoc.records(begin, seconds, _channel, segments))
        result |= {f"{end}_{side}": group for side, group in sides.items()}
    return {group: result[group] for group in groups}


def _records_closed() -> list[dict]:
    """The shutter-closed frames of the camera of the channel on the days of :data:`_closed`."""
    start, days = _closed
    query = (
        f"{_series_closed}[{np.datetime_as_string(start, unit='s')}Z/{days}d]"
        f"[? WAVELNTH = {_channel} AND IMG_TYPE = 'DARK' ?]"
    )
    keys, paths = _jsoc.retry(
        lambda: _jsoc.client().query(query, key="T_OBS,FSN", seg="image_lev1"),
        what=query,
    )
    result = [
        dict(k) | {"image": s.image_lev1}
        for (_, k), (_, s) in zip(keys.iterrows(), paths.iterrows())
        if "SUM" in str(s.image_lev1)
    ]
    return sorted(result, key=lambda r: r["T_OBS"])


def _group(
    records: list[dict],
    cache: pathlib.Path,
    flats: pathlib.Path,
    darks: pathlib.Path,
    closed: bool = False,
) -> tuple[np.ndarray, fits.BinTableHDU, fits.Header]:
    """
    The frames of some records in level 0, averaged over the bins, with
    the table of their keywords and the header of the first.
    """
    images, rows, first = [], [], None
    for record in records:
        stamp = record["T_OBS"][:19].replace(":", "").replace("-", "")
        prefix = "closed" if closed else "aia"
        path = _jsoc.fetch(record["image"], cache / f"{prefix}{_channel}_{stamp}.fits")
        with fits.open(path) as hdul:
            h = hdul[1].header
            image = hdul[1].data.astype(np.float32)
        if first is None:
            first = h
        dark = _jsoc.dark(h["FLAT_REC"], darks)
        if closed:
            # level 1 of a shutter-closed frame is level 0 less the dark of
            # the pipeline, with no flat field
            raw = np.round(image + dark)
        else:
            raw = level_0(image, _jsoc.flat(h["FLAT_REC"], flats), dark)
        images.append(binned(raw))
        rows.append(
            (
                h["T_OBS"],
                h["EXPTIME"],
                h["FSN"],
                h["QUALITY"],
                h["CRPIX1"],
                h["CRPIX2"],
                h["FLAT_REC"],
                h["WAVE_STR"],
            )
        )
    columns = list(zip(*rows))
    table = fits.BinTableHDU.from_columns(
        [
            fits.Column("T_OBS", "26A", array=columns[0]),
            fits.Column("EXPTIME", "E", unit="s", array=columns[1]),
            fits.Column("FSN", "J", array=columns[2]),
            fits.Column("QUALITY", "J", array=columns[3]),
            fits.Column("CRPIX1", "E", array=columns[4]),
            fits.Column("CRPIX2", "E", array=columns[5]),
            fits.Column("FLAT_REC", "24A", array=columns[6]),
            fits.Column("WAVE_STR", "12A", array=columns[7]),
        ]
    )
    return np.array(images, dtype=np.float32), table, first


def _field(flat: np.ndarray) -> tuple[float, float, float]:
    """
    The circle a flat field is defined within, beyond which it is one: the
    edge of the field of the telescope, as the center of the circle, ``x``
    and ``y`` in pixels from the corner of the first, and its radius.

    The circle is the one that best fits, by least squares, the pixels on
    the border of where the flat field is not one, in the corners of the
    detector, whose sides cut it.
    """
    defined = flat != 1
    border = defined & ~scipy.ndimage.binary_erosion(defined)
    # the sides of the detector are not the edge of the field
    border[0] = border[-1] = False
    border[:, 0] = border[:, -1] = False
    y, x = np.nonzero(border)
    # nor are the few pixels inside the field where the flat field is one:
    # keep the corners, beyond the circle that touches the sides
    middle = (np.array(flat.shape) - 1) / 2
    corners = np.hypot(y - middle[0], x - middle[1]) > 1.05 * flat.shape[0] / 2
    y, x = y[corners], x[corners]
    # x^2 + y^2 = 2 a x + 2 b y + c, with the center (a, b) and c = r^2 - a^2 - b^2
    design = np.stack([2 * x, 2 * y, np.ones(x.size)], axis=-1).astype(float)
    (a, b, c), *_ = np.linalg.lstsq(
        design, np.square(x, dtype=float) + np.square(y, dtype=float), rcond=None
    )
    return float(a), float(b), float(np.sqrt(c + a**2 + b**2))


def _image(data: np.ndarray, name: str) -> fits.CompImageHDU:
    """An image of the archive, compressed without loss."""
    return fits.CompImageHDU(
        data, name=name, compression_type="GZIP_2", quantize_level=0.0
    )


def build(
    cache: pathlib.Path,
    flats: pathlib.Path,
    output: pathlib.Path,
    darks: None | pathlib.Path = None,
) -> pathlib.Path:
    """
    Write the archive file and return its path.

    Parameters
    ----------
    cache
        Where the level-1 images are kept.
    flats
        Where the flat fields are kept.
    output
        Where to write the archive file.
    darks
        Where the darks of the pipeline are kept, ``flats`` if :obj:`None`.
    """
    if darks is None:
        darks = flats
    hdus = []
    header = fits.Header()
    records_flat = {}
    for name, group in records().items():
        side = name.split("_")[-1]
        images, table, first = _group(group, cache, flats, darks)
        if not header:
            header = first
        # one flat field serves every frame through a filter
        named = set(table.data["FLAT_REC"]) | {first["FLAT_REC"]}
        named.add(records_flat.setdefault(side, first["FLAT_REC"]))
        if len(named) != 1:
            raise ValueError(f"the {side} frames have flat fields {named}")
        table.name = f"{name}_FRAMES"
        hdus += [_image(images, name), table]

    images, table, _ = _group(_records_closed(), cache, flats, darks, closed=True)
    table.name = "CLOSED_FRAMES"
    hdus += [_image(images, "CLOSED"), table]

    # the flat fields are one beyond the edge of the field of the telescope
    fields = set()
    for side, record in records_flat.items():
        flat = _jsoc.flat(record, flats)
        hdu = _image(binned(flat), f"FLAT_{side}")
        hdu.header["FLAT_REC"] = (record, f"the flat field of the {side} frames")
        hdus.append(hdu)
        fields.add(tuple(round(v, 1) for v in _field(flat)))
    if len(fields) != 1:
        raise ValueError(f"the flat fields end at the circles {fields}")
    (field,) = fields

    primary = fits.PrimaryHDU()
    p = primary.header
    p["DATE_RUN"] = (f"{date:%Y-%m-%d}", "day of the run through the thick filter")
    p["BINNING"] = (binning, "pixels averaged along each side of a bin")
    p["FIELD_X"] = (field[0], "[pix] center of the field, from the first pixel")
    p["FIELD_Y"] = (field[1], "[pix] center of the field, from the first pixel")
    p["FIELD_R"] = (field[2], "[pix] radius of the field: flat fields end")
    for key in (
        "CRPIX1",
        "CRPIX2",
        "CDELT1",
        "CDELT2",
        "R_SUN",
        "RSUN_OBS",
        "DSUN_OBS",
    ):
        p[key] = (header[key], "of the first frame")
    p["UNITS"] = ("DN", "level 0, despiked")
    p["CREATOR"] = (
        f"aia-94-leak-paper {importlib.metadata.version('aia-94-leak-paper')}",
        "",
    )

    output.mkdir(parents=True, exist_ok=True)
    path = output / filename
    fits.HDUList([primary] + hdus).writeto(path, overwrite=True)
    return path
