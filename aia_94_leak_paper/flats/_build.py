"""
Find, from JSOC, which flat field level 1 of the 94 Å channel was divided by
at each time, through each focal-plane filter, and its value at disk center.

Level 1 names the flat field of each image in ``FLAT_REC``. An image takes
the flat fields that exist when it is processed, so the record does not
always change at the start of the validity of a new flat field, and the
same flat field was reissued under new record numbers that later images
name. So the history is read from level 1 itself: the first image through
the thin filter of each day, and, between two days whose records differ,
one image an hour and then every image of the hour in which it changed, or
every image between two whose records differ if no image an hour is found
between them. Each change is put halfway between the last image with the
old record and the first with the new one.

The images through the thick filter, taken in the routine checks every week
or two, are divided by flat fields of their own, issued with those of the
thin filter but not always taken up by level 1 at the same moments, so
their history is read from every image through the thick filter, found by
the position of the filter wheel (``AIFWEN``), each change put halfway
between the images on either side of it.

The value of a flat field at disk center is the median within a tenth of a
radius of disk center of the flat field averaged over the square bins of
:data:`aia_94_leak_paper.eclipses.binning`, as
:attr:`aia_94_leak_paper.eclipses.Eclipse.flat_center` takes it
(:func:`aia_94_leak_paper.eclipses.at_center`), with one disk for the whole
mission, the median over the periods of the thin filter of the medians of
the center and radius of the disk in the images of each.
So the ratio of two flat fields, by which the leak in level 1 steps where
one follows the other, is taken on the same pixels, and the moves of the
pointing within a period, which change the flat field at disk center by up
to a few tenths of a percent, are left out.
"""

import itertools
import pathlib

import astropy.table
import astropy.time
import astropy.units as u
import named_arrays as na
import numpy as np

import aia_94_leak_paper
from aia_94_leak_paper import _jsoc

__all__ = [
    "build",
    "extend",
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
    rows = [
        {
            "T_OBS": str(k["T_OBS"]),
            "WAVE_STR": str(k["WAVE_STR"]),
            "FLAT_REC": str(k["FLAT_REC"]),
            "CRPIX1": float(k["CRPIX1"]),
            "CRPIX2": float(k["CRPIX2"]),
            "R_SUN": float(k["R_SUN"]),
        }
        for k in _jsoc.keywords(query, _keys, cache)
    ]
    rows = [
        row
        for row in rows
        if row["WAVE_STR"] == wave_str and row["FLAT_REC"].startswith("aia.flatfield")
    ]
    if not rows:
        return []
    times = astropy.time.Time([row["T_OBS"].rstrip("Z") for row in rows], scale="utc")
    return [rows[k] | {"T_OBS": times[k]} for k in times.argsort()]


def _changes(
    cache: pathlib.Path, before: dict, after: dict
) -> list[tuple[astropy.time.Time, dict]]:
    """
    Where the record changes between two images, as the time halfway between
    the images on either side of each change and the first image after it.

    More than two hours apart, the images an hour are looked at, and then
    every image around each change among them. If no image an hour lies
    between the two, though other images may, every image between them is
    looked at.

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
    and stop, and the images looked at in it, or its first image if none.

    Parameters
    ----------
    images
        The images looked at, sorted by time.
    changes
        The changes of the record, as :func:`_changes` gives them.
    """
    starts = [images[0]["T_OBS"], *(time for time, _ in changes)]
    stops = [*(time for time, _ in changes), images[-1]["T_OBS"]]
    firsts = [images[0], *(image for _, image in changes)]
    times = astropy.time.Time([image["T_OBS"] for image in images]).datetime64
    lows = np.searchsorted(times, astropy.time.Time(starts).datetime64)
    highs = np.searchsorted(times, astropy.time.Time(stops).datetime64)
    return [
        {
            "start": start,
            "stop": stop,
            "record": first["FLAT_REC"],
            "images": images[low:high] or [first],
        }
        for start, stop, first, low, high in zip(starts, stops, firsts, lows, highs)
    ]


def _reference(periods: list[dict]) -> dict[str, float]:
    """
    One disk for the whole mission: the median over some periods of the
    medians of the center of the disk, ``CRPIX1`` and ``CRPIX2``, and its
    radius, ``R_SUN``, in the images of each.

    Parameters
    ----------
    periods
        The periods, as :func:`_periods` gives them.
    """
    return {
        name: float(
            np.median(
                [
                    np.nanmedian([i[name] for i in period["images"]])
                    for period in periods
                ]
            )
        )
        for name in ("CRPIX1", "CRPIX2", "R_SUN")
    }


def _periods_thin(
    cache: pathlib.Path, until: astropy.time.Time, since: astropy.time.Time = first
) -> list[dict]:
    """
    The periods of the flat fields of the thin filter, as :func:`_periods`
    gives them.

    Parameters
    ----------
    cache
        Where the answers of JSOC are kept.
    until
        When to stop looking for level-1 images.
    since
        When to start looking for them.
    """
    daily = []
    start = since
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
    return _periods(daily, changes) if daily else []


def _periods_thick(
    cache: pathlib.Path, until: astropy.time.Time, since: astropy.time.Time = first
) -> list[dict]:
    """
    The periods of the flat fields of the thick filter, as :func:`_periods`
    gives them.

    Parameters
    ----------
    cache
        Where the answers of JSOC are kept.
    until
        When to stop looking for level-1 images.
    since
        When to start looking for them.
    """
    frames = []
    start = since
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
    return _periods(frames, changes) if frames else []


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
    eclipses = aia_94_leak_paper.eclipses
    binned = na.ScalarArray(eclipses.binned(flat), axes=("y", "x"))
    center, radius = eclipses.disk(image, eclipses.binning)
    return eclipses.at_center(binned, center, radius)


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
        When to stop looking for level-1 images, now if :obj:`None`. It is
        kept in the metadata of the file, as ``UNTIL``, so that the file can
        be built again.
    """
    until = _until(until)
    cache = pathlib.Path(output) / "queries"
    periods = {
        "94_THIN": _periods_thin(cache, until),
        "94_THICK": _periods_thick(cache, until),
    }
    table = _table(periods, _reference(periods["94_THIN"]), {}, flats, until)
    path = pathlib.Path(output) / filename
    table.write(path, format="ascii.ecsv", overwrite=True)
    return path


def extend(
    history: astropy.table.QTable,
    flats: pathlib.Path,
    cache: pathlib.Path,
    until: None | astropy.time.Time = None,
) -> astropy.table.QTable:
    """
    A history of the flat fields carried on from an earlier one, as
    :func:`build` writes it, to a later time.

    The periods before the last of each filter are kept as they are. From
    the start of the last, level 1 is looked at again as :func:`build` looks
    at it, so the last period is carried on and any that follow it are
    found. Their values at disk center are taken with the disk of the
    earlier history, and a flat field it names keeps its value, so a table
    of the leak made with the longer history has the rows of that made with
    the earlier one wherever they overlap.

    Parameters
    ----------
    history
        The earlier history, as :func:`aia_94_leak_paper.flats.load` reads it.
    flats
        Where the flat fields are kept.
    cache
        Where the answers of JSOC are kept, so that an update can be resumed.
    until
        When to stop looking for level-1 images, now if :obj:`None`.
    """
    until = _until(until)
    reference = {name: history.meta[name] for name in ("CRPIX1", "CRPIX2", "R_SUN")}
    centers = {row["FLAT_REC"]: float(row["CENTER"]) for row in history}
    periods = {}
    for wave_str, find in (
        ("94_THIN", _periods_thin),
        ("94_THICK", _periods_thick),
    ):
        rows = history[history["WAVE_STR"] == wave_str]
        last = rows[-1]
        # the records of JSOC are a few seconds from the times the images
        # were taken, so the first image found may be the last of the period
        # before, whose end is found again
        found = find(cache, until, since=last["T_START"])
        found = [period for period in found if period["stop"] > last["T_START"]]
        if not found:
            found = [{"start": last["T_START"], "stop": last["T_STOP"]}]
            found[0]["record"] = last["FLAT_REC"]
        if found[0]["record"] != last["FLAT_REC"]:
            raise ValueError(
                f"level 1 names {found[0]['record']} at {last['T_START'].isot}, "
                f"where the history starts {last['FLAT_REC']}"
            )
        found[0]["start"] = last["T_START"]
        earlier = [
            {"start": r["T_START"], "stop": r["T_STOP"], "record": r["FLAT_REC"]}
            for r in rows[:-1]
        ]
        periods[wave_str] = earlier + found
    return _table(periods, reference, centers, flats, until)


def _until(until: None | astropy.time.Time) -> astropy.time.Time:
    """When to stop looking for level-1 images, now if :obj:`None`."""
    if until is None:
        until = astropy.time.Time.now()
    return astropy.time.Time(until, scale="utc", precision=3)


def _table(
    periods: dict[str, list[dict]],
    reference: dict[str, float],
    centers: dict[str, float],
    flats: pathlib.Path,
    until: astropy.time.Time,
) -> astropy.table.QTable:
    """
    The history as a table, from the periods of each filter.

    Parameters
    ----------
    periods
        The periods of each filter, as :func:`_periods` gives them.
    reference
        The disk the values at disk center are taken with.
    centers
        The values at disk center already known, by record; the others are
        taken and added.
    flats
        Where the flat fields are kept.
    until
        When the history stops looking for level-1 images.
    """
    columns = {
        name: [] for name in ("WAVE_STR", "FLAT_REC", "T_START", "T_STOP", "CENTER")
    }
    # one flat field is held at a time, each a few tens of megabytes, and
    # the records named again in other periods are not read again
    for wave_str, periods_filter in periods.items():
        for period in periods_filter:
            record = period["record"]
            if record not in centers:
                centers[record] = _center(_jsoc.flat(record, flats), reference)
            columns["WAVE_STR"].append(wave_str)
            columns["FLAT_REC"].append(record)
            columns["T_START"].append(period["start"])
            columns["T_STOP"].append(period["stop"])
            columns["CENTER"].append(centers[record])
            print(f"{wave_str} {record} from {period['start'].isot}", flush=True)
    table = astropy.table.QTable()
    for name, values in columns.items():
        if name in ("T_START", "T_STOP"):
            # to the millisecond, as the file keeps them, so that the table is
            # the one read back from it: a table of the leak looks up the
            # flat field of each of its rows by these times
            isot = astropy.time.Time(values, precision=3).isot
            table[name] = astropy.time.Time(isot, scale="utc", precision=3)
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
    table.meta["UNTIL"] = until.isot
    return table
