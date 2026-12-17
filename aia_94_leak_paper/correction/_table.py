"""
A table of the leak for correcting images, made from the fits to the eclipses.

The table follows the layout of the degradation table of AIA
(``aia_V10_20201119_190000_response_table.txt`` in SolarSoft), so that the
leak can be looked up as the degradation is: rows keyed by the channel and
its focal-plane filter (``WAVE_STR``) and the version of the table
(``VER_NUM``), each valid from ``T_START`` to ``T_STOP``. At a time
:math:`t` within a row, the leak in level 1 at a distance :math:`r` from
disk center, in solar radii, is

.. math::

    L(r) = A \\left[1 + p_1 (t - t_\\mathrm{start})\\right]
        \\left[(1 - \\eta) D(r) + \\eta\\, (D * G)(r)\\right],

where :math:`D(r) = 1 - u (1 - \\mu)` within the disk and zero beyond it,
and :math:`G` is a Gaussian of unit integral and standard deviation
:math:`\\sigma`: the limb-darkened disk of
:func:`aia_94_leak_paper.eclipses.seen` seen through the point spread
function of :func:`aia_94_leak_paper.eclipses.psf`, without the pattern of the
leak across the disk. The columns ``LEAK``,
``LEAK_P1``, ``LIMB``, ``PSF_ETA``, and ``PSF_SIG`` are :math:`A`,
:math:`p_1`, :math:`u`, :math:`\\eta`, and :math:`\\sigma`, ``LEAK_ERR`` is
the uncertainty of :math:`A`, and ``FLAT_REC`` is the flat field level 1 is
divided by within the row.

The table holds the round leak. On the disk the leak in level 1 is that times
the pattern of the leak (:func:`aia_94_leak_paper.thick_filter.shading`) over
the flat field relative to disk center, both one there, and beyond the limb
that over the flat field; the table holds neither map.

In level 1 the leak is divided by the flat field, which steps whenever level 1
takes up a new one (:func:`aia_94_leak_paper.flats.load`). So the leak in level 1 at each
eclipse is multiplied by the flat field of the thin filter at disk center
(:func:`aia_94_leak_paper.flats.load`, on the same pixels for every flat
field), which gives a leak that grows smoothly, as the leak does in the
units of the detector; it is interpolated between eclipses, and divided by
the flat field of the time and filter. The rows end both at the eclipses
and wherever level 1 changes its flat field.
"""

import copy
import datetime
import pathlib

import astropy.table
import astropy.time
import astropy.units as u
import numpy as np
import scipy.special

import aia_94_leak_paper

from .. import _releases

__all__ = [
    "extension",
    "filename",
    "leak",
    "published",
    "read",
    "sha256",
    "start",
    "table",
    "url",
    "version",
    "wave_strs",
    "write",
]

version: int = 2
"""
The version of the table, ``VER_NUM``, raised whenever its numbers change,
and published as a release of this repository named ``leak-table-v{version}``.
"""

filename: str = f"aia_V{version}_leak_table.ecsv"
"""The name of the file :func:`write` writes."""

url: str = (
    "https://github.com/roytsmart/aia-94-leak-paper/releases/download/"
    f"leak-table-v{version}/{filename}"
)
"""Where the table of this version is published."""

sha256: str = "36a70188f5b4a5dda6fa067e770571c64ee44b52f11ba503a96a5ad42cf486d0"
"""The SHA-256 digest of the published table, checked after every download."""

start: astropy.time.Time = astropy.time.Time(
    "2010-03-24T00:00:00.000", scale="utc", precision=3
)
"""Where the first row starts, as in the degradation table of AIA."""

extension: u.Quantity = 365.25 * u.day
"""
How long after the last eclipse the table lasts, a year, so that it still
covers new images if an eclipse season is missed.
"""

wave_strs: tuple[str, ...] = ("94_THIN", "94_THICK")
"""The channel and focal-plane filters the table has rows for."""

_digits = 6
"""
The significant digits the numbers of the table are rounded to, so that the
last digits of the fits, which can differ between machines, do not show.
"""

_nodes = 64
"""The number of nodes of the quadrature over the disk in :func:`_wing`."""

_step = 1e-3
"""The spacing of the distances the wing is computed at in :func:`_wing`, in solar radii."""

_reach = 10
"""
How many standard deviations of the Gaussian beyond the limb :func:`_wing`
computes the wing to; beyond, it is less than :math:`e^{-50}` of its value
at the limb, and taken as zero.
"""


def _state(dates: None | tuple[datetime.date, ...] = None) -> dict:
    """
    What the table is made from, as the article measures it: the leak of
    each eclipse, the exponential the eclipses since
    :data:`aia_94_leak_paper.eclipses.onset` follow, the point spread
    function, and what the thick filter passes, with the revision of the
    model (:data:`aia_94_leak_paper.eclipses.revision`).

    It is kept in the metadata of the table, as ``state``, in numbers and
    strings alone, so that :func:`aia_94_leak_paper.correction.update` can
    add later eclipses to a table without the eclipses it was made from.

    Parameters
    ----------
    dates
        The eclipses, :data:`aia_94_leak_paper.eclipses.dates` if
        :obj:`None`.
    """
    eclipses = aia_94_leak_paper.eclipses
    if dates is None:
        dates = eclipses.dates
    leaks = [eclipses.fit(date) for date in dates]
    growth = eclipses.growth(leaks)
    flats = aia_94_leak_paper.flats.load()
    psf = eclipses.psf()
    filters = aia_94_leak_paper.filters
    return {
        "revision": eclipses.revision,
        "psf": {"eta": float(psf.eta), "sigma": float(psf.sigma)},
        "growth": _growth_state(growth),
        "thick": {
            "fraction": max(filters.attenuation("noise").leak, 0.0),
            "spread": filters.uncertainty("noise"),
        },
        "eclipses": [
            _eclipse_state(leak, eclipses.load(leak.date, images=False), flats, growth)
            for leak in leaks
        ],
    }


def _growth_state(growth: "aia_94_leak_paper.eclipses.Growth") -> dict:
    """An exponential fit to the leak, in numbers alone, for :func:`_state`."""
    return {
        "since": int(growth.since),
        "start": float(growth.start.to_value(u.DN / u.s)),
        "doubling": float(growth.doubling.to_value(u.yr)),
        "scatter": float(growth.scatter),
    }


def _growth(state: dict) -> "aia_94_leak_paper.eclipses.Growth":
    """The exponential fit to the leak of a :func:`_state`."""
    g = state["growth"]
    return aia_94_leak_paper.eclipses.Growth(
        since=g["since"],
        start=g["start"] * u.DN / u.s,
        doubling=g["doubling"] * u.yr,
        scatter=g["scatter"],
    )


def _eclipse_state(
    leak: "aia_94_leak_paper.eclipses.Leak",
    eclipse: "aia_94_leak_paper.eclipses.Eclipse",
    flats: astropy.table.QTable,
    growth: "aia_94_leak_paper.eclipses.Growth",
) -> dict:
    """
    The leak of one eclipse, in numbers and strings alone, for
    :func:`_state`.

    ``leak`` is the leak at disk center before the point spread function, in
    level 1 times the flat field of the thin focal-plane filter at disk
    center (:func:`aia_94_leak_paper.flats.load`, on the same pixels for
    every flat field), which grows smoothly as the leak does in the units of
    the detector, and ``share`` its relative uncertainty.

    Since :data:`aia_94_leak_paper.eclipses.onset` the relative uncertainty
    is the scatter of the eclipses about the exponential. Before it, the leak
    is a faint diffuse glow which lies above the exponential, so the
    uncertainty also includes how far above it each eclipse lies.

    Parameters
    ----------
    leak
        The leak measured in the eclipse.
    eclipse
        The eclipse, for its flat field.
    flats
        The history of the flat fields, which must hold the eclipse.
    growth
        The exponential fit to the leak.
    """
    thin = flats[flats["WAVE_STR"] == "94_THIN"]
    rows = thin[(thin["T_START"] <= leak.time) & (leak.time < thin["T_STOP"])]
    if len(rows) != 1:
        raise ValueError(
            f"{len(rows)} periods of the history of the flat fields, which ends "
            f"{thin['T_STOP'][-1].isot}, hold the eclipse of {leak.date}, not "
            "one: carry the history on (aia_94_leak_paper.flats.extend)"
        )
    (flat,) = rows
    if flat["FLAT_REC"] != eclipse.flat_record:
        raise ValueError(f"{leak.date} has {eclipse.flat_record}, not {flat}")
    detector = (leak.amplitude / eclipse.flat_center * flat["CENTER"]).to(u.DN / u.s)
    share = growth.scatter
    if leak.date.year < growth.since:
        departure = 1 - (growth(leak.time.decimalyear) / leak.center).to_value(u.one)
        share = np.hypot(share, departure)
    return {
        "date": leak.date.isoformat(),
        "time": astropy.time.Time(leak.time, precision=3).isot,
        "flat": str(eclipse.flat_record),
        "leak": float(detector.value),
        "share": float(share),
        "limb": float(leak.limb_darkening),
        "center": float(leak.center.to_value(u.DN / u.s)),
        "sunset": float(leak.sunset.to_value(u.s)),
        "width": float(leak.sunset_width.to_value(u.s)),
        "euv": float(leak.euv),
        "rms": float(leak.rms.to_value(u.DN)),
    }


def _epochs(state: dict) -> astropy.table.QTable:
    """
    The leak at disk center in level 1 times the flat field of the thin
    focal-plane filter at disk center, which grows smoothly as the leak does
    in the units of the detector, in the epochs between the eclipses of a
    :func:`_state`: one from :data:`start` to the first eclipse, one from
    each eclipse to the next, and one from the last eclipse for
    :data:`extension`.

    Between eclipses the leak is interpolated linearly. After the last
    eclipse it grows along a line which reaches, after :data:`extension`,
    the leak of the last eclipse grown at the doubling time of the eclipses,
    and before the first it is held at that of the first.
    """
    leaks = state["eclipses"]
    detector = u.Quantity([leak["leak"] for leak in leaks], u.DN / u.s)
    share = np.array([leak["share"] for leak in leaks])
    limb = np.array([leak["limb"] for leak in leaks])
    times = astropy.time.Time(
        [leak["time"] for leak in leaks], scale="utc", precision=3
    )
    doubling = state["growth"]["doubling"] * u.yr

    span = (times[1:] - times[:-1]).to(u.day)
    slope = (detector[1:] - detector[:-1]) / span
    rate = (2 ** (extension / doubling).to_value(u.one) - 1) / extension
    stop_last = astropy.time.Time((times[-1] + extension).isot, scale="utc")

    result = astropy.table.QTable()
    result["T_START"] = astropy.time.Time([start, *times], precision=3)
    result["T_STOP"] = astropy.time.Time([*times, stop_last], precision=3)
    result["LEAK"] = u.Quantity([detector[0], *detector])
    result["SLOPE"] = u.Quantity(
        [0 * detector.unit / u.day, *slope, detector[-1] * rate]
    )
    result["SHARE"] = np.concatenate([share[:1], share])
    result["LIMB"] = np.concatenate([limb[:1], limb])
    return result


def table() -> astropy.table.QTable:
    """
    The table of the leak, through the thin focal-plane filter and through
    the thick one.

    The leak reaches the focal-plane filter before it is spread by the point
    spread function, so through the thick filter it is that through the thin
    one, in the units of the detector, times the fraction the thick filter
    passes, :attr:`aia_94_leak_paper.filters.Attenuation.leak` measured by
    the noise of the frames through each filter, the more precise of the two
    measures and the one the article gives. No less than zero is used. Its
    uncertainty, :func:`aia_94_leak_paper.filters.uncertainty`, is added to
    that of the leak.
    """
    return _rows(_state(), aia_94_leak_paper.flats.load(), version)


def _rows(
    state: dict, flats: astropy.table.QTable, ver_num: int
) -> astropy.table.QTable:
    """
    The table of the leak made from a :func:`_state`, with a history of the
    flat fields, as :func:`table` makes it.

    Parameters
    ----------
    state
        What the table is made from.
    flats
        The history of the flat fields, as
        :func:`aia_94_leak_paper.flats.load` reads it.
    ver_num
        The version of the table, ``VER_NUM``.
    """
    epochs = _epochs(state)
    psf = state["psf"]
    thick = state["thick"]
    fractions = {
        "94_THIN": (1.0, 0.0),
        "94_THICK": (thick["fraction"], thick["spread"]),
    }
    end = epochs["T_STOP"][-1]

    columns = {
        name: []
        for name in (
            "T_START",
            "WAVE_STR",
            "FLAT_REC",
            "LEAK",
            "LEAK_P1",
            "LEAK_ERR",
            "LIMB",
        )
    }
    stops = []
    for wave_str in wave_strs:
        fraction, spread = fractions[wave_str]
        rows = flats[flats["WAVE_STR"] == wave_str]
        changes = [t.isot for t in rows["T_START"][1:] if start < t < end]
        boundaries = sorted({*(t.isot for t in epochs["T_START"]), *changes})
        times = astropy.time.Time(boundaries, scale="utc", precision=3)
        for i, t0 in enumerate(times):
            # the epoch between eclipses, and the flat field of level 1
            k = np.flatnonzero(epochs["T_START"] <= t0)[-1]
            j = np.flatnonzero(rows["T_START"] <= t0)
            j = j[-1] if j.size else 0
            epoch = epochs[k]
            detector = epoch["LEAK"] + epoch["SLOPE"] * (t0 - epoch["T_START"]).to(
                u.day
            )
            level_1 = detector / rows["CENTER"][j]
            columns["T_START"].append(t0)
            stops.append(times[i + 1] if i + 1 < len(times) else end)
            columns["WAVE_STR"].append(wave_str)
            columns["FLAT_REC"].append(rows["FLAT_REC"][j])
            columns["LEAK"].append(fraction * level_1)
            columns["LEAK_P1"].append((epoch["SLOPE"] / detector).to(1 / u.day))
            columns["LEAK_ERR"].append(
                np.hypot(spread, fraction * epoch["SHARE"]) * level_1
            )
            columns["LIMB"].append(epoch["LIMB"])

    n = len(stops)
    result = astropy.table.QTable()
    result["T_START"] = astropy.time.Time(columns["T_START"], precision=3)
    result["T_STOP"] = astropy.time.Time(stops, precision=3)
    result["VER_NUM"] = np.full(n, ver_num)
    result["WAVE_STR"] = columns["WAVE_STR"]
    result["WAVELNTH"] = np.full(n, 94)
    result["FLAT_REC"] = columns["FLAT_REC"]
    for name in ("LEAK", "LEAK_P1", "LEAK_ERR"):
        result[name] = _significant(u.Quantity(columns[name]))
    result["LIMB"] = _significant(np.array(columns["LIMB"]))
    result["PSF_ETA"] = _significant(np.full(n, psf["eta"]))
    result["PSF_SIG"] = _significant(np.full(n, psf["sigma"]) * u.R_sun)

    descriptions = {
        "T_START": "the start of the row",
        "T_STOP": "the end of the row",
        "VER_NUM": "the version of the table",
        "WAVE_STR": "the channel and its focal-plane filter",
        "WAVELNTH": "the channel, in angstroms",
        "FLAT_REC": "the flat field level 1 is divided by within the row",
        "LEAK": "the leak at disk center at T_START, in level 1, before the PSF",
        "LEAK_P1": "the rate of change of LEAK in the row, relative to it",
        "LEAK_ERR": "the uncertainty of LEAK",
        "LIMB": "the limb darkening u of 1 - u (1 - mu)",
        "PSF_ETA": "the fraction of the light in the Gaussian wing of the PSF",
        "PSF_SIG": "the standard deviation of the Gaussian wing of the PSF",
    }
    for name, column in result.columns.items():
        column.info.description = descriptions[name]
    result.meta["reference"] = "https://github.com/roytsmart/aia-94-leak-paper"
    result.meta["state"] = copy.deepcopy(state)
    return result


def _significant(values: np.ndarray | u.Quantity) -> np.ndarray | u.Quantity:
    """
    Numbers rounded to :data:`_digits` significant digits.

    Parameters
    ----------
    values
        The numbers, with or without a unit.
    """
    unit = getattr(values, "unit", None)
    numbers = np.asarray(getattr(values, "value", values), dtype=float)
    rounded = np.array([float(f"{v:.{_digits}g}") for v in numbers.ravel()])
    rounded = rounded.reshape(numbers.shape)
    return rounded if unit is None else rounded * unit


def write(directory: pathlib.Path) -> pathlib.Path:
    """
    Write :func:`table` to a file named :data:`filename`, in the Enhanced
    Character Separated Values format of Astropy, which keeps the units.

    Parameters
    ----------
    directory
        Where to write the file.
    """
    path = pathlib.Path(directory) / filename
    table().write(path, format="ascii.ecsv", overwrite=True)
    return path


def read(path: pathlib.Path) -> astropy.table.QTable:
    """
    Read a table written by :func:`write`.

    Parameters
    ----------
    path
        The file.
    """
    return astropy.table.QTable.read(path, format="ascii.ecsv")


def published(directory: None | pathlib.Path = None) -> astropy.table.QTable:
    """
    The table of this version as published, downloaded and checked if needed.

    Parameters
    ----------
    directory
        Where the archives are kept,
        :data:`aia_94_leak_paper.eclipses.directory_default` if :obj:`None`.
    """
    if directory is None:
        directory = aia_94_leak_paper.eclipses.directory_default
    path = pathlib.Path(directory) / f"leak-table-v{version}" / filename
    return read(_releases.download(url, sha256, path))


def _wing(r: np.ndarray, limb_darkening: float, sigma: float) -> np.ndarray:
    """
    The limb-darkened disk :math:`D` of unit amplitude convolved with a
    Gaussian of unit integral and standard deviation :math:`\\sigma`, at
    distances :math:`r` from disk center, in solar radii, which may be NaN.

    The convolution of a disk with a Gaussian is a single integral over the
    radius :math:`\\rho` of the disk,

    .. math::

        (D * G)(r) = \\int_0^1 D(\\rho)\\, \\frac{\\rho}{\\sigma^2}
            e^{-(r - \\rho)^2 / 2\\sigma^2}\\,
            I_0^{(e)}\\!\\left(\\frac{r \\rho}{\\sigma^2}\\right) d\\rho,

    where :math:`I_0^{(e)}` is the exponentially scaled modified Bessel
    function of order zero. It is computed with :math:`\\rho = \\sin\\theta`,
    which makes the integrand smooth at the limb, by Gauss-Legendre
    quadrature, on distances :data:`_step` apart that the wing, which is
    broad, is interpolated between, out to :data:`_reach` standard
    deviations beyond the limb, where it is taken as zero.

    Parameters
    ----------
    r
        The distances from disk center.
    limb_darkening
        The coefficient :math:`u` of :math:`1 - u (1 - \\mu)`.
    sigma
        The standard deviation of the Gaussian.
    """
    finite = np.isfinite(r)
    top = min(np.max(r[finite]) if np.any(finite) else 0, 1 + _reach * sigma)
    x, weight = np.polynomial.legendre.leggauss(_nodes)
    theta = (x + 1) * np.pi / 4
    rho, mu = np.sin(theta), np.cos(theta)
    disk = 1 - limb_darkening * (1 - mu)
    grid = np.arange(0, top + 2 * _step, _step)[..., np.newaxis]
    kernel = (
        np.exp(-np.square(grid - rho) / (2 * sigma**2))
        * scipy.special.i0e(grid * rho / sigma**2)
        / sigma**2
    )
    wing = np.sum(weight * np.pi / 4 * disk * kernel * rho * mu, axis=-1)
    return np.interp(r, grid[..., 0], wing, right=0)


def leak(
    table: astropy.table.QTable,
    time: astropy.time.Time,
    r: float | np.ndarray | u.Quantity,
    wave_str: str = "94_THIN",
    version: None | int = None,
    flat_record: None | str = None,
) -> u.Quantity:
    """
    The leak in level 1 at some distances from disk center at one time, from
    a table of the leak.

    Parameters
    ----------
    table
        A table of the leak, as :func:`table` makes it or :func:`read`
        reads it.
    time
        The time, a single one.
    r
        The distances from disk center, in solar radii, as numbers or as a
        quantity; NaN gives NaN.
    wave_str
        The channel and its focal-plane filter, ``WAVE_STR``.
    version
        The version of the table, ``VER_NUM``, the highest in the table if
        :obj:`None`.
    flat_record
        The flat field the image was divided by, as its ``FLAT_REC`` names
        it. If given, a row of another flat field is refused, since its leak
        is divided by the wrong flat field: level 1 has taken up a flat field
        the table does not know yet.
    """
    if not time.isscalar:
        raise ValueError(f"time must be a single time, not {time.shape} of them")
    rows = table[table["WAVE_STR"] == wave_str]
    if len(rows) == 0:
        names = sorted(set(table["WAVE_STR"]))
        raise ValueError(f"the table has no rows for {wave_str!r}, only {names}")
    if version is None:
        version = int(np.max(rows["VER_NUM"]))
    rows = rows[rows["VER_NUM"] == version]
    within = (rows["T_START"] <= time) & (time < rows["T_STOP"])
    if np.count_nonzero(within) != 1:
        raise ValueError(
            f"{np.count_nonzero(within)} rows of version {version} of the table "
            f"hold {wave_str} at {time}, not one"
        )
    row = rows[within][0]
    if flat_record is not None and row["FLAT_REC"] != flat_record:
        raise ValueError(
            f"the image was divided by {flat_record}, but the row of version "
            f"{version} of the table at {time} by {row['FLAT_REC']}: the table "
            "needs a new version"
        )
    amplitude = row["LEAK"] * (
        1 + (row["LEAK_P1"] * (time - row["T_START"]).to(u.day)).to_value(u.one)
    )
    r = np.asarray(u.Quantity(r, u.R_sun).to_value(u.R_sun), dtype=float)
    limb, eta = float(row["LIMB"]), float(row["PSF_ETA"])
    sigma = row["PSF_SIG"].to_value(u.R_sun)
    mu = np.sqrt(np.clip(1 - np.square(r), 0, 1))
    disk = np.where(r < 1, 1 - limb * (1 - mu), 0)
    disk = np.where(np.isfinite(r), disk, np.nan)
    return amplitude * ((1 - eta) * disk + eta * _wing(r, limb, sigma))
