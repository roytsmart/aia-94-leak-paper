"""
Find, from JSOC, which flat field level 1 of the 94 Å channel was divided by
at each time, through each focal-plane filter, and its value at disk center.

Level 1 names the flat field of each image in ``FLAT_REC``. An image takes
the flat fields that exist when it is processed, so the record does not
always change at the start of the validity of a new flat field, and the
same flat field was reissued under new record numbers that later images
name. So the history is read from level 1 itself: the first image through
the thin filter of each day, and, between two days whose records differ,
one image an hour and then every image of the hour in which it changed.
Each change is put halfway between the last image with the old record and
the first with the new one.

The images through the thick filter, taken in the routine checks every week
or two, are divided by flat fields of their own, issued with those of the
thin filter but not always taken up by level 1 at the same moments, so
their history is read from every image through the thick filter, found by
the position of the filter wheel (``AIFWEN``), each change put halfway
between the images on either side of it.

The value of a flat field at disk center is the median within a tenth of a
radius of disk center of the flat field averaged over the square bins of
:data:`aia_94_leak_paper.eclipses.binning`, as
:attr:`aia_94_leak_paper.eclipses.Eclipse.flat_center` takes it, with one
disk for the whole mission, the median over the periods of the thin filter
of the medians of the center and radius of the disk in the images of each.
So the ratio of two flat fields, by which the leak in level 1 steps where
one follows the other, is taken on the same pixels, and the moves of the
pointing within a period, which change the flat field at disk center by up
to a few tenths of a percent, are left out.
"""

import hashlib
import itertools
import json
import pathlib

import astropy.table
import astropy.time
import astropy.units as u
import numpy as np

import aia_94_leak_paper
from aia_94_leak_paper import _jsoc

__all__ = [
    "build",
    "filename",
    "first",
]

filename: str = "aia94-flats.ecsv"
"""The name of the file :func:`build` writes, published as the release asset."""

first: astropy.time.Time = astropy.time.Time("2010-04-01T00:00:00", scale="utc")
"""When the search for level-1 images starts, before the first of them."""

_keys = "T_OBS,WAVE_STR,FLAT_REC,CRPIX1,CRPIX2,R_SUN"
"""The keywords read of each image."""


def _images(
    cache: pathlib.Path,
    start: astropy.time.Time,
    seconds: float,
    step: None | str = None,
    condition: str = "",
    wave_str: str = "94_THIN",
) -> list[dict]:
    """
    The level-1 images of the 94 Å channel through one focal-plane filter in
    a window, sorted by time, with ``T_OBS`` as a time.

    Parameters
    ----------
    cache
        Where the answers of JSOC are kept, so that a build can be resumed.
    start
        The start of the window.
    seconds
        The length of the window.
    step
        Take one image per this step of ``T_REC`` (``"1d"``, ``"1h"``), or
        every image if :obj:`None`.
    condition
        A condition on the keywords of the series, such as
        ``"[? AIFWEN=12 ?]"``.
    wave_str
        The filter, by ``WAVE_STR``.
    """
    window = f"{start.strftime('%Y-%m-%dT%H:%M:%S')}Z/{int(np.ceil(seconds))}s"
    if step is not None:
        window += f"@{step}"
    query = f"{_jsoc.series}[{window}][94]{condition}"
    path = cache / f"{hashlib.sha256(query.encode()).hexdigest()[:20]}.json"
    if not path.exists():
        keys = _jsoc.retry(lambda: _jsoc.client().query(query, key=_keys), what=query)
        rows = [
            {
                "T_OBS": str(k.T_OBS),
                "WAVE_STR": str(k.WAVE_STR),
                "FLAT_REC": str(k.FLAT_REC),
                "CRPIX1": float(k.CRPIX1),
                "CRPIX2": float(k.CRPIX2),
                "R_SUN": float(k.R_SUN),
            }
            for _, k in keys.iterrows()
        ]
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(json.dumps({"query": query, "rows": rows}), encoding="utf-8")
    rows = json.loads(path.read_text(encoding="utf-8"))["rows"]
    result = [
        row | {"T_OBS": astropy.time.Time(row["T_OBS"].rstrip("Z"), scale="utc")}
        for row in rows
        if row["WAVE_STR"] == wave_str and row["FLAT_REC"].startswith("aia.flatfield")
    ]
    return sorted(result, key=lambda image: image["T_OBS"])


def _changes(
    cache: pathlib.Path, before: dict, after: dict
) -> list[tuple[astropy.time.Time, dict]]:
    """
    Where the record changes between two images, as the time halfway between
    the images on either side of each change and the first image after it.

    Parameters
    ----------
    cache
        Where the answers of JSOC are kept.
    before
        An image.
    after
        A later image, with a different record.
    """
    span = (after["T_OBS"] - before["T_OBS"]).to_value(u.s)

    def between(images: list[dict]) -> list[dict]:
        return [i for i in images if before["T_OBS"] < i["T_OBS"] < after["T_OBS"]]

    if span > 2 * 3600:
        hourly = between(_images(cache, before["T_OBS"], span, step="1h"))
        if hourly:
            return [
                change
                for a, b in itertools.pairwise([before, *hourly, after])
                if a["FLAT_REC"] != b["FLAT_REC"]
                for change in _changes(cache, a, b)
            ]
        # a gap in the data, any time in which is as good
        every = []
    else:
        every = between(_images(cache, before["T_OBS"], span + 1))
    return [
        (a["T_OBS"] + (b["T_OBS"] - a["T_OBS"]) / 2, b)
        for a, b in itertools.pairwise([before, *every, after])
        if a["FLAT_REC"] != b["FLAT_REC"]
    ]


def _periods(
    images: list[dict], changes: list[tuple[astropy.time.Time, dict]]
) -> list[dict]:
    """
    The periods between changes of the record, each with its record, start
    and stop, and the medians of the center and radius of the disk over the
    images in it.

    Parameters
    ----------
    images
        The images looked at, sorted by time.
    changes
        The changes of the record, as :func:`_changes` gives them.
    """
    starts = [images[0]["T_OBS"]] + [time for time, _ in changes]
    stops = [time for time, _ in changes] + [images[-1]["T_OBS"]]
    firsts = [images[0]] + [image for _, image in changes]
    result = []
    for start, stop, image in zip(starts, stops, firsts):
        within = [i for i in images if start <= i["T_OBS"] < stop] or [image]
        result.append(
            {
                "start": start,
                "stop": stop,
                "record": image["FLAT_REC"],
                **{
                    name: float(np.nanmedian([i[name] for i in within]))
                    for name in ("CRPIX1", "CRPIX2", "R_SUN")
                },
            }
        )
    return result


def _periods_thin(cache: pathlib.Path, until: astropy.time.Time) -> list[dict]:
    """
    The periods of the flat fields of the thin filter, as :func:`_periods`
    gives them.

    Parameters
    ----------
    cache
        Where the answers of JSOC are kept.
    until
        When to stop looking for level-1 images.
    """
    daily = []
    start = first
    while start < until:
        seconds = min(365 * 86400, (until - start).to_value(u.s))
        daily += _images(cache, start, seconds, step="1d")
        print(f"{start.isot[:10]}: {len(daily)} days", flush=True)
        start = start + seconds * u.s
    changes = [
        change
        for a, b in itertools.pairwise(daily)
        if a["FLAT_REC"] != b["FLAT_REC"]
        for change in _changes(cache, a, b)
    ]
    print(f"{len(changes)} changes of the flat field", flush=True)
    return _periods(daily, changes)


def _periods_thick(cache: pathlib.Path, until: astropy.time.Time) -> list[dict]:
    """
    The periods of the flat fields of the thick filter, as :func:`_periods`
    gives them.

    Parameters
    ----------
    cache
        Where the answers of JSOC are kept.
    until
        When to stop looking for level-1 images.
    """
    frames = []
    start = first
    while start < until:
        seconds = min(31 * 86400, (until - start).to_value(u.s))
        frames += _images(
            cache, start, seconds, condition="[? AIFWEN=12 ?]", wave_str="94_THICK"
        )
        start = start + seconds * u.s
    print(f"{len(frames)} images through the thick filter", flush=True)
    changes = [
        (a["T_OBS"] + (b["T_OBS"] - a["T_OBS"]) / 2, b)
        for a, b in itertools.pairwise(frames)
        if a["FLAT_REC"] != b["FLAT_REC"]
    ]
    print(f"{len(changes)} changes of its flat field", flush=True)
    return _periods(frames, changes)


def _center(flat: np.ndarray, image: dict) -> float:
    """
    The value of a flat field at disk center, as
    :attr:`aia_94_leak_paper.eclipses.Eclipse.flat_center` takes it.

    Parameters
    ----------
    flat
        The flat field.
    image
        The center of the disk, ``CRPIX1`` and ``CRPIX2``, and its radius,
        ``R_SUN``, in pixels.
    """
    binning = aia_94_leak_paper.eclipses.binning
    n = flat.shape[0] // binning
    binned = flat.reshape(n, binning, n, binning).mean(axis=(1, 3))
    center_x = ((image["CRPIX1"] - 1) - (binning - 1) / 2) / binning
    center_y = ((image["CRPIX2"] - 1) - (binning - 1) / 2) / binning
    radius = image["R_SUN"] / binning
    index = np.arange(n)
    x = (index[np.newaxis, :] - center_x) / radius
    y = (index[:, np.newaxis] - center_y) / radius
    return float(np.median(binned[np.hypot(x, y) < 0.1]))


def build(
    flats: pathlib.Path,
    output: pathlib.Path,
    until: None | astropy.time.Time = None,
) -> pathlib.Path:
    """
    Write the periods of the flat fields of the 94 Å channel, through each
    focal-plane filter, with their values at disk center, to
    ``output /`` :data:`filename`.

    Parameters
    ----------
    flats
        Where the flat fields are kept.
    output
        Where to write the file, and to keep the answers of JSOC (in
        ``queries/``), so that an interrupted build can be resumed.
    until
        When to stop looking for level-1 images, now if :obj:`None`.
    """
    if until is None:
        until = astropy.time.Time.now()
    cache = pathlib.Path(output) / "queries"
    periods = {
        "94_THIN": _periods_thin(cache, until),
        "94_THICK": _periods_thick(cache, until),
    }
    geometry = ("CRPIX1", "CRPIX2", "R_SUN")
    reference = {
        name: float(np.median([period[name] for period in periods["94_THIN"]]))
        for name in geometry
    }
    columns = {
        name: [] for name in ("WAVE_STR", "FLAT_REC", "T_START", "T_STOP", "CENTER")
    }
    loaded = {}
    for wave_str, periods_filter in periods.items():
        for period in periods_filter:
            record = period["record"]
            if record not in loaded:
                loaded[record] = _jsoc.flat(record, flats)
            columns["WAVE_STR"].append(wave_str)
            columns["FLAT_REC"].append(record)
            columns["T_START"].append(period["start"])
            columns["T_STOP"].append(period["stop"])
            columns["CENTER"].append(_center(loaded[record], reference))
            print(f"{wave_str} {record} from {period['start'].isot}", flush=True)
    table = astropy.table.QTable()
    for name, values in columns.items():
        if name in ("T_START", "T_STOP"):
            table[name] = astropy.time.Time(values, precision=3)
        else:
            table[name] = values
    descriptions = {
        "WAVE_STR": "the channel and its focal-plane filter",
        "FLAT_REC": "the flat field level 1 names",
        "T_START": "when level 1 began to use it, halfway between images",
        "T_STOP": "when level 1 stopped using it, or the last image looked at",
        "CENTER": "its value at disk center, with the disk of the meta",
    }
    for name, column in table.columns.items():
        column.info.description = descriptions[name]
    table.meta.update(reference)
    path = pathlib.Path(output) / filename
    table.write(path, format="ascii.ecsv", overwrite=True)
    return path
