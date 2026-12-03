"""
A table of the leak for correcting images, made from the fits to the eclipses.

The table follows the layout of the degradation table of AIA
(``aia_V10_20201119_190000_response_table.txt`` in SolarSoft), so that the
leak can be looked up as the degradation is: one row per epoch between
eclipses, keyed by the channel and its focal-plane filter (``WAVE_STR``)
and the version of the table (``VER_NUM``), valid from ``T_START`` to
``T_STOP``. At a time :math:`t` within an epoch, the leak in level 1 at a
distance :math:`r` from disk center, in solar radii, is

.. math::

    L(r) = A \\left[1 + p_1 (t - t_\\mathrm{start})\\right]
        \\left[(1 - \\eta) D(r) + \\eta\\, (D * G)(r)\\right],

where :math:`D(r) = 1 - u (1 - \\mu)` within the disk and zero beyond it,
and :math:`G` is a Gaussian of standard deviation :math:`\\sigma`: the
limb-darkened disk of :func:`aia_94_leak_paper.eclipses.seen` seen through
the point spread function of :func:`aia_94_leak_paper.eclipses.psf`, in
level 1. The columns ``LEAK``, ``LEAK_P1``, ``LIMB``, ``PSF_ETA``, and
``PSF_SIG`` are :math:`A`, :math:`p_1`, :math:`u`, :math:`\\eta`, and
:math:`\\sigma`, and ``LEAK_ERR`` is the uncertainty of :math:`A`.
"""

import pathlib

import astropy.table
import astropy.time
import astropy.units as u
import numpy as np
import scipy.special

import aia_94_leak_paper

__all__ = [
    "extension",
    "filename",
    "leak",
    "read",
    "start",
    "table",
    "version",
    "write",
]

version: int = 1
"""
The version of the table, ``VER_NUM``, raised whenever its numbers change,
and published as a release of this repository named ``leak-table-v{version}``.
"""

filename: str = f"aia_V{version}_leak_table.ecsv"
"""The name of the file :func:`write` writes."""

start: astropy.time.Time = astropy.time.Time(
    "2010-03-24T00:00:00.000", scale="utc", precision=3
)
"""Where the first epoch starts, as in the degradation table of AIA."""

extension: u.Quantity = 365.25 * u.day
"""
How long after the last eclipse its epoch lasts, a year, so that the table
still covers new images if an eclipse season is missed.
"""

_digits = 6
"""
The significant digits the numbers of the table are rounded to, so that
differences between machines in the last digits of the fits do not change
the file.
"""

_nodes = 64
"""The number of nodes of the quadrature over the disk in :func:`_wing`."""

_step = 1e-3
"""The spacing of the distances the wing is computed at in :func:`_wing`, in solar radii."""


def _epochs_thin() -> astropy.table.QTable:
    """
    The rows of the leak through the thin focal-plane filter: one from
    :data:`start` to the first eclipse, one from each eclipse to the next,
    and one from the last eclipse for :data:`extension`.

    The amplitude of each eclipse is put in level 1 by dividing it by the
    flat field at disk center, and between eclipses it is interpolated
    linearly, which meets the next eclipse at the end of each epoch. After
    the last eclipse it grows along a line which meets the exponential of
    the eclipses after :data:`extension`, and before the first it is held at
    that of the first.

    Since :data:`aia_94_leak_paper.eclipses.onset` the uncertainty of the
    amplitude is the scatter of the eclipses about the exponential. Before
    it, the leak is a faint diffuse glow which lies above the exponential,
    so the uncertainty also includes how far above it each eclipse lies.
    """
    eclipses = aia_94_leak_paper.eclipses
    leaks = eclipses.history()
    growth = eclipses.growth(leaks)
    psf = eclipses.psf()

    level_1 = u.Quantity(
        [leak.amplitude / eclipses.load(leak.date).flat_center for leak in leaks]
    )
    share = np.array(
        [
            growth.scatter
            if leak.date.year >= growth.since
            else np.hypot(
                growth.scatter,
                1 - (growth(leak.time.decimalyear) / leak.center).to_value(u.one),
            )
            for leak in leaks
        ]
    )
    limb = np.array([leak.limb_darkening for leak in leaks])
    times = astropy.time.Time([leak.time for leak in leaks], precision=3)

    span = (times[1:] - times[:-1]).to(u.day)
    slope = (level_1[1:] / level_1[:-1] - 1) / span
    slope_last = (2 ** (extension / growth.doubling).to_value(u.one) - 1) / extension

    # to the millisecond, as the file keeps it
    stop_last = astropy.time.Time((times[-1] + extension).isot, scale="utc")

    n = len(leaks) + 1
    result = astropy.table.QTable()
    result["T_START"] = astropy.time.Time([start, *times], precision=3)
    result["T_STOP"] = astropy.time.Time([*times, stop_last], precision=3)
    result["VER_NUM"] = np.full(n, version)
    result["WAVE_STR"] = np.full(n, "94_THIN")
    result["WAVELNTH"] = np.full(n, 94)
    result["LEAK"] = u.Quantity([level_1[0], *level_1]).to(u.DN / u.s)
    result["LEAK_P1"] = u.Quantity([0 / u.day, *slope, slope_last]).to(1 / u.day)
    result["LEAK_ERR"] = result["LEAK"] * np.concatenate([share[:1], share])
    result["LIMB"] = np.concatenate([limb[:1], limb])
    result["PSF_ETA"] = np.full(n, psf.eta)
    result["PSF_SIG"] = np.full(n, psf.sigma) * u.R_sun
    return result


def table() -> astropy.table.QTable:
    """
    The table of the leak, through the thin focal-plane filter and through
    the thick one.

    The leak reaches the focal-plane filter before it is spread by the point
    spread function, so through the thick filter it is that through the thin
    one times the fraction the thick filter passes,
    :attr:`aia_94_leak_paper.filters.Attenuation.leak` measured with the
    eclipses that bracket the day, whose spread among the quadrants of the
    detector is added to the uncertainty.
    """
    thin = _epochs_thin()
    attenuation = aia_94_leak_paper.filters.attenuation("eclipses")
    fraction, spread = attenuation.leak, attenuation.leak_spread
    thick = thin.copy()
    thick["WAVE_STR"] = np.full(len(thick), "94_THICK")
    thick["LEAK"] = fraction * thin["LEAK"]
    thick["LEAK_ERR"] = np.hypot(spread * thin["LEAK"], fraction * thin["LEAK_ERR"])
    result = astropy.table.vstack([thin, thick])

    descriptions = {
        "T_START": "the start of the epoch",
        "T_STOP": "the end of the epoch",
        "VER_NUM": "the version of the table",
        "WAVE_STR": "the channel and its focal-plane filter",
        "WAVELNTH": "the channel, in angstroms",
        "LEAK": "the leak at disk center at T_START, in level 1, before the PSF",
        "LEAK_P1": "the rate of change of LEAK in the epoch, relative to it",
        "LEAK_ERR": "the uncertainty of LEAK",
        "LIMB": "the limb darkening u of 1 - u (1 - mu)",
        "PSF_ETA": "the fraction of the light in the Gaussian wing of the PSF",
        "PSF_SIG": "the standard deviation of the Gaussian wing of the PSF",
    }
    for name in ("LEAK", "LEAK_P1", "LEAK_ERR", "LIMB", "PSF_ETA", "PSF_SIG"):
        result[name] = _significant(result[name])
    for name, column in result.columns.items():
        column.info.description = descriptions[name]
    result.meta["reference"] = "https://github.com/roytsmart/aia-94-leak-paper"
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


def _wing(r: np.ndarray, limb_darkening: float, sigma: float) -> np.ndarray:
    """
    The limb-darkened disk :math:`D` of unit amplitude convolved with a
    Gaussian of unit integral and standard deviation :math:`\\sigma`, at
    distances :math:`r` from disk center, in solar radii.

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
    broad, is interpolated between.

    Parameters
    ----------
    r
        The distances from disk center.
    limb_darkening
        The coefficient :math:`u` of :math:`1 - u (1 - \\mu)`.
    sigma
        The standard deviation of the Gaussian.
    """
    x, weight = np.polynomial.legendre.leggauss(_nodes)
    theta = (x + 1) * np.pi / 4
    rho, mu = np.sin(theta), np.cos(theta)
    disk = 1 - limb_darkening * (1 - mu)
    grid = np.arange(0, np.max(r) + 2 * _step, _step)[..., np.newaxis]
    kernel = (
        np.exp(-np.square(grid - rho) / (2 * sigma**2))
        * scipy.special.i0e(grid * rho / sigma**2)
        / sigma**2
    )
    wing = np.sum(weight * np.pi / 4 * disk * kernel * rho * mu, axis=-1)
    return np.interp(r, grid[..., 0], wing)


def leak(
    table: astropy.table.QTable,
    time: astropy.time.Time,
    r: np.ndarray,
    wave_str: str = "94_THIN",
    version: None | int = None,
) -> u.Quantity:
    """
    The leak in level 1 at some distances from disk center at a time, from a
    table of the leak.

    Parameters
    ----------
    table
        A table of the leak, as :func:`table` makes it or :func:`read`
        reads it.
    time
        The time.
    r
        The distances from disk center, in solar radii.
    wave_str
        The channel and its focal-plane filter, ``WAVE_STR``.
    version
        The version of the table, ``VER_NUM``, the highest in the table if
        :obj:`None`.
    """
    rows = table[table["WAVE_STR"] == wave_str]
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
    amplitude = row["LEAK"] * (
        1 + (row["LEAK_P1"] * (time - row["T_START"]).to(u.day)).to_value(u.one)
    )
    r = np.asarray(r, dtype=float)
    limb, eta = float(row["LIMB"]), float(row["PSF_ETA"])
    sigma = row["PSF_SIG"].to_value(u.R_sun)
    mu = np.sqrt(np.clip(1 - np.square(r), 0, 1))
    disk = np.where(r < 1, 1 - limb * (1 - mu), 0)
    return amplitude * ((1 - eta) * disk + eta * _wing(r, limb, sigma))
