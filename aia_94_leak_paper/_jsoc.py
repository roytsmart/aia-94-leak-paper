"""
Fetch AIA level-1 images, flat fields and darks from JSOC, for the builders
of the archives this article reads.
"""

import hashlib
import json
import pathlib
import time
import urllib.request

import numpy as np
from astropy.io import fits

__all__ = [
    "dark",
    "fetch",
    "flat",
    "keywords",
    "records",
    "retry",
    "series",
    "url",
]

url: str = "http://jsoc.stanford.edu"
"""Where JSOC serves the files of a record, by their path in SUMS."""

series: str = "aia.lev1_euv_12s"
"""The series of AIA level-1 EUV images."""


def retry(function, what: str, attempts: int = 5):
    """Call a function, retrying when JSOC times out or refuses."""
    for attempt in range(attempts):
        try:
            return function()
        # JSOC fails in many ways: timeouts, refused connections, HTTP errors,
        # and the query errors of `drms`, all of which are worth a retry.
        except Exception as e:  # noqa: BLE001
            print(f"{what}: {e!r}, retrying", flush=True)
            time.sleep(5 * (attempt + 1))
    raise RuntimeError(f"{what} failed {attempts} times")


def client():
    """A client for the JSOC database, from the optional dependency `drms`."""
    import drms

    return drms.Client()


def keywords(query: str, keys: str, cache: pathlib.Path) -> list[dict]:
    """
    The keywords of the records a query names, one dictionary per record,
    kept in a cache so that a build can be resumed and repeated cheaply.

    An empty answer may be a lapse of JSOC rather than a gap in the data, so
    it is not kept, and is asked again next time. An answer is written
    beside its file and moved there, so an interrupted build leaves no
    partial answer behind.

    Parameters
    ----------
    query
        The query, a record set of a series.
    keys
        The keywords to read, separated by commas.
    cache
        Where the answers are kept, one file per query.
    """
    path = cache / f"{hashlib.sha256(query.encode()).hexdigest()[:20]}.json"
    if path.exists():
        return json.loads(path.read_text(encoding="utf-8"))["rows"]
    answer = retry(lambda: client().query(query, key=keys), what=query)
    rows = [
        {key: value.item() if hasattr(value, "item") else value for key, value in k}
        for k in (row.items() for _, row in answer.iterrows())
    ]
    if rows:
        path.parent.mkdir(parents=True, exist_ok=True)
        part = path.with_name(f"{path.name}.part")
        part.write_text(json.dumps({"query": query, "rows": rows}), encoding="utf-8")
        part.replace(path)
    return rows


def records(
    start: np.datetime64,
    seconds: int,
    channel: int,
    segments: tuple[str, ...] = ("image",),
) -> list[dict]:
    """
    The images of a channel observed in a window, sorted by time, with the
    path in SUMS of each of their segments.

    Parameters
    ----------
    start
        The start of the window.
    seconds
        The length of the window.
    channel
        The wavelength of the channel, in angstroms.
    segments
        The segments of each record to give the paths of.
    """
    query = f"{series}[{np.datetime_as_string(start, unit='s')}Z/{seconds}s][{channel}]"
    keys, paths = retry(
        lambda: client().query(
            query,
            key="T_OBS,WAVELNTH,WAVE_STR,EXPTIME,FLAT_REC,FSN,QUALITY",
            seg=",".join(segments),
        ),
        what=query,
    )
    result = []
    for (_, k), (_, s) in zip(keys.iterrows(), paths.iterrows()):
        if int(k.WAVELNTH) != channel:
            raise ValueError(f"{query} returned {k.WAVELNTH} A")
        if float(k.EXPTIME) < 0.1 or "SUM" not in str(s[segments[0]]):
            continue
        result.append(dict(k) | {segment: s[segment] for segment in segments})
    return sorted(result, key=lambda r: r["T_OBS"])


def fetch(source: str, path: pathlib.Path) -> pathlib.Path:
    """A file at a path in SUMS, downloaded unless it is already there."""
    if not path.exists():
        path.parent.mkdir(parents=True, exist_ok=True)
        data = retry(
            lambda: urllib.request.urlopen(url + source, timeout=120).read(),
            what=source,
        )
        path.with_suffix(".part").write_bytes(data)
        path.with_suffix(".part").replace(path)
    return path


def _calibration(record: str, segment: str, directory: pathlib.Path) -> np.ndarray:
    """
    A segment of the record of ``aia.flatfield`` named by the ``FLAT_REC``
    keyword of an image, the right way up for level 1, kept in a directory
    as ``flat_N.fits`` or ``dark_N.fits`` for the record ``N``.

    The files of ``aia.flatfield`` are upside down against level 1: the noise
    of level-1 dark frames follows one over the flat field only once its rows
    are reversed, and level 1 dips where the ``DARK`` of the same record had
    hot pixels only once its rows are reversed too.

    Some old records are no longer online; JSOC holds their segments again
    as the current records of the same prime keys, ``WAVE_STR`` and
    ``T_START``, which are used instead.
    """
    prefix = {"flatfield": "flat_", "DARK": "dark_"}[segment]
    name = record.replace("aia.flatfield[:#", prefix).replace("]", ".fits")
    path = directory / name
    if not path.exists():
        keys, paths = retry(
            lambda: client().query(record, key="WAVE_STR,T_START", seg=segment),
            what=record,
        )
        source = paths[segment].iloc[0]
        if "SUM" not in source:
            wave_str, start = keys.WAVE_STR.iloc[0], keys.T_START.iloc[0]
            current = f"aia.flatfield[{wave_str}][{start}]"
            _, paths = retry(
                lambda: client().query(current, key="WAVE_STR", seg=segment),
                what=current,
            )
            source = paths[segment].iloc[0]
        fetch(source, path)
    return fits.getdata(path)[::-1].astype(np.float32)


def flat(record: str, flats: pathlib.Path) -> np.ndarray:
    """
    The flat field named by the ``FLAT_REC`` keyword of an image, the right
    way up for level 1, which level 1 is divided by.

    Parameters
    ----------
    record
        The ``FLAT_REC`` of the image.
    flats
        Where the flat fields are kept.
    """
    return _calibration(record, "flatfield", flats)


def dark(record: str, darks: pathlib.Path) -> np.ndarray:
    """
    The dark of the pipeline in the record named by the ``FLAT_REC`` keyword
    of an image, the right way up for level 1: level 1 is level 0 less this
    dark, divided by the flat field of the same record (:func:`flat`).

    Parameters
    ----------
    record
        The ``FLAT_REC`` of the image.
    darks
        Where the darks are kept.
    """
    return _calibration(record, "DARK", darks)
