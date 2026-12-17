r"""
How much of the leak, and of the EUV, the thick focal-plane filter passes
relative to the thin one.

The frames through each filter at both ends of the run of
:mod:`aia_94_leak_paper.thick_filter` are compared over the disk, in regions
of :data:`region` pixels, in two ways, :data:`measures`.

The first is the noise of the frames themselves. As in
:mod:`aia_94_leak_paper.noise`, the light in a region adds to the read noise
a variance

.. math::

    V = b (S - p),

where :math:`S` is the signal of the region and :math:`p` the part of it that
carries no photon noise, the leak. The EUV has the same photons through
either filter, so the same :math:`b`, while the leak moves the line along the
signal. The line of each filter, :func:`line`, is fit to the regions of each
quadrant of the detector, and how much of the leak the thick filter passes is
the ratio of the two :math:`p`. The leak does carry a little noise, one
electron for each of its photons, which makes both :math:`p` smaller by the
same factor and drops out of the ratio. Nothing about the eclipses enters.
The leak through the thick filter is a tenth of a DN per frame, so the ratio
is only as good as the zero of the signal, and as the line is straight,
:func:`uncertainty`.

The second is the leak the eclipses expect through the thin filter that day,
:math:`L`, :func:`aia_94_leak_paper.thick_filter.expected`. Across the
regions, the signal through the thick filter is fit as a multiple
:math:`\tau` of the signal through the thin one plus a multiple of the leak
through the thin one,

.. math::

    S_\mathrm{thick} = \tau S_\mathrm{thin} + c L,

where :math:`c L` takes up whatever the thick filter does to the leak beyond
what it does to the EUV. The structure of the corona fixes :math:`\tau`, the
attenuation of the EUV, and the attenuation of the leak is
:math:`\tau + c`. It is only as good as the size of :math:`L`,
:func:`uncertainty`.

Light that crossed the metal of the filters would be attenuated by the
extra zirconium of the thick one, :func:`metal`, which the optical
constants of zirconium give at any wavelength: in the EUV as the
calibration expects, and in the visible almost entirely, though how nearly
depends on the measurement of the constants, :data:`tables`.
"""

import dataclasses
import functools

import astropy.units as u
import named_arrays as na
import numpy as np
import optika

import aia_94_leak_paper

__all__ = [
    "Attenuation",
    "Line",
    "attenuation",
    "beyond",
    "euv_table",
    "halves",
    "line",
    "measures",
    "metal",
    "metal_reaches",
    "metal_visible",
    "outside",
    "passed",
    "radius",
    "region",
    "signal",
    "tables",
    "uncertainty",
    "variance",
    "visible",
    "wavelength_euv",
    "zirconium",
]

region: int = aia_94_leak_paper.noise.region
"""The side of the square regions the filters are compared in, in pixels."""

radius: float = 0.9
"""Regions within this distance of disk center, in solar radii, are compared; nearer the limb they straddle it."""

outside: tuple[float, float] = (1.1, 1.4)
"""
The ring beyond the limb, in solar radii, where there is next to no leak
through the thick filter to find, :func:`beyond`.
"""

measures: tuple[str, ...] = ("noise", "eclipses")
"""
The measures of how much of the leak the thick filter passes,
:func:`attenuation`: the noise of the frames through each filter, and the
leak the eclipses expect through the thin one.
"""

halves: tuple[str, ...] = ("faint", "bright")
"""
The halves of the regions the noise can be fit in alone, by their signal
through the thick filter, most of which is EUV.
"""

zirconium: dict[str, u.Quantity] = {"thin": 2000 * u.AA, "thick": 3000 * u.AA}
"""
The zirconium of each focal-plane filter of the channel, as built
(Lemen et al. 2012, Table 3); the thick filter is a spare, in case the thin
one develops pinholes.
"""

euv_table: float = 0.193237 / 0.26922
"""
The attenuation of the EUV by the thick filter that the calibration of the
channel expects: the ratio of its effective areas through the thick and
thin focal-plane filters, ``94_THICK`` and ``94_THIN`` in version 10 of the
correction table at JSOC. Every version of the table has the same ratio,
set by the transmissions of the two filters measured before launch.
"""

wavelength_euv: u.Quantity = 94 * u.AA
"""The wavelength of the channel, which its effective areas are given at."""

visible: tuple[u.Quantity, u.Quantity] = (4000 * u.AA, 11000 * u.AA)
"""
The wavelengths of visible light the leak could be made of: from the
violet end of the visible to 1.1 µm, the wavelength of the band gap of
silicon, beyond which the detector is transparent.
"""

tables: tuple[str, ...] = ("querry", "lynch", "palm")
"""
The measurements of the optical constants of zirconium in the visible, as
the names of their tables in optika (:attr:`optika.chemicals.Chemical.table`):
Querry (1987), optika's default; Lynch, Olson & Weaver (1975); and the film
of Palm et al. (2018), the least absorbing of them.
"""


_axes = ("y", "x")


@dataclasses.dataclass(frozen=True)
class Line:
    """
    The line :math:`V = b (S - p)` of the variance the light adds to the read
    noise against the signal, through one filter, over the regions of the disk
    in each quadrant of the detector (lower left, lower right, upper left,
    upper right), with :math:`p` a limb-darkened disk.
    """

    slope: np.ndarray
    """How much the variance grows per DN of signal, :math:`b`, in DN."""

    center: u.Quantity
    """The signal without photon noise at disk center, per frame."""

    limb_darkening: np.ndarray
    r"""The coefficient :math:`u` of :math:`1 - u (1 - \mu)`."""


@dataclasses.dataclass(frozen=True)
class Attenuation:
    """
    How much the thick focal-plane filter passes relative to the thin one,
    over the disk.
    """

    leak: float
    """The attenuation of the leak."""

    leak_quadrants: np.ndarray
    """The same, measured in each quadrant of the detector alone."""

    euv: None | float = None
    r"""
    The attenuation of the EUV, :math:`\tau`, from the structure of the
    corona, where the measure fits it.
    """

    @property
    def leak_spread(self) -> float:
        """The standard deviation of :attr:`leak_quadrants`."""
        return float(np.std(self.leak_quadrants, ddof=1))


def _groups(side: str) -> list[str]:
    """The groups of frames through a filter, ``THIN`` or ``THICK``."""
    return [f"{end}_{side}" for end in aia_94_leak_paper.thick_filter.ends]


@functools.cache
def _run(group: str) -> "aia_94_leak_paper.noise.Run":
    """The noise of a group of frames, read once."""
    return aia_94_leak_paper.filters.run(group)


@functools.cache
def _grid() -> tuple[np.ndarray, np.ndarray]:
    """
    The distance of each region from disk center, in solar radii, and the
    quadrant of the detector it is in, as arrays aligned ``(y, x)``.
    """
    run = _run(_groups("THIN")[0])
    quadrant = np.zeros([run.count.shape[a] for a in _axes], dtype=int)
    for i, where in enumerate(aia_94_leak_paper.noise.quadrants(run)):
        quadrant[where.ndarray_aligned(_axes)] = i
    return run.r.ndarray_aligned(_axes), quadrant


def _binned(image: na.ScalarArray) -> np.ndarray:
    """An image in the bins of the archive of the run, averaged over the regions."""
    values = image.ndarray_aligned(_axes).to_value(u.DN)
    n = region // aia_94_leak_paper.thick_filter.load().binning
    ny, nx = (size // n for size in values.shape)
    return values.reshape(ny, n, nx, n).mean(axis=(1, 3))


def signal(side: str) -> na.ScalarArray:
    """
    The light in each region through one filter, per frame, the mean of both
    ends of the run (:func:`aia_94_leak_paper.thick_filter.signal`).

    Parameters
    ----------
    side
        The filter, ``THIN`` or ``THICK``.
    """
    image = aia_94_leak_paper.thick_filter.signal(side)
    return na.ScalarArray(_binned(image) * u.DN, axes=_axes)


@functools.cache
def _variance(side: str) -> tuple[np.ndarray, np.ndarray]:
    """
    The variance the light adds to the read noise in each region through one
    filter, the mean of both ends of the run, and how precise it is: the
    inverse of its standard error, to a constant factor.
    """
    noise = aia_94_leak_paper.noise
    _, quadrant = _grid()
    variances, weights = [], []
    for group in _groups(side):
        run = _run(group)
        axes = ("signal",) + _axes
        count = run.count.ndarray_aligned(axes)
        # one residual has no variance
        count = np.where(count > 1, count, 0)
        total = np.nan_to_num(run.variance.ndarray_aligned(axes).to_value(u.DN**2))
        total = (count * total).sum(axis=0) / count.sum(axis=0)
        read = noise.fit(run).read.to_value(u.DN**2)
        variances.append(total - read[quadrant])
        weights.append(np.sqrt(count.sum(axis=0)) / total)
    return np.mean(variances, axis=0), np.mean(weights, axis=0)


def variance(side: str) -> na.ScalarArray:
    """
    The variance the light in each region adds to the read noise in one frame
    through one filter, the mean of both ends of the run.

    The read noise is that of the corner of each quadrant of the detector,
    beyond the field of the telescope.

    Parameters
    ----------
    side
        The filter, ``THIN`` or ``THICK``.
    """
    return na.ScalarArray(_variance(side)[0] * u.DN**2, axes=_axes)


def _regress(design: list[np.ndarray], data: np.ndarray, weight: np.ndarray) -> list:
    """The coefficients of a linear fit to some data, weighted."""
    matrix = np.stack(design, axis=-1) * weight[:, None]
    result, *_ = np.linalg.lstsq(matrix, data * weight, rcond=None)
    return [float(c) for c in result]


def _mu(r: np.ndarray) -> np.ndarray:
    """The cosine of the angle from disk center, nothing beyond the limb."""
    return np.sqrt(np.clip(1 - np.square(r), 0, 1))


@functools.cache
def line(side: str, half: None | str = None) -> Line:
    """
    The line of the variance against the signal through one filter, fit to
    the regions of each quadrant within :data:`radius` of disk center, each
    weighted by the uncertainty of its variance.

    The limb darkening is fit through the thin filter, where the leak is a
    large part of the signal, and held through the thick one, where it is
    not.

    Parameters
    ----------
    side
        The filter, ``THIN`` or ``THICK``.
    half
        One of :data:`halves`, to fit only the half of the regions that are
        fainter or brighter through the thick filter, or :obj:`None` to fit
        them all.
    """
    if half is not None and half not in halves:
        raise ValueError(f"half must be one of {halves} or None, got {half!r}")
    r, quadrant = _grid()
    mu = _mu(r)
    s = signal(side).ndarray.to_value(u.DN)
    v, weight = _variance(side)
    use = r < radius
    if half is not None:
        thick = signal("THICK").ndarray.to_value(u.DN)
        use &= (thick < np.median(thick[use])) == (half == "faint")
    held = None if side == "THIN" else line("THIN", half).limb_darkening
    slopes, centers, darkenings = [], [], []
    for i in range(4):
        w = use & (quadrant == i)
        if held is None:
            b, a, d = _regress([s[w], -(1 - mu[w]), -mu[w]], v[w], weight[w])
            # a (1 - mu) + d mu = d [1 - u (1 - mu)] with u = 1 - a / d
            darkening, center = 1 - a / d, d / b
        else:
            darkening = held[i]
            shape = 1 - darkening * (1 - mu[w])
            b, d = _regress([s[w], -shape], v[w], weight[w])
            center = d / b
        slopes.append(b)
        centers.append(center)
        darkenings.append(darkening)
    return Line(
        slope=np.array(slopes),
        center=np.array(centers) * u.DN,
        limb_darkening=np.array(darkenings),
    )


def beyond(side: str) -> u.Quantity:
    """
    The signal without photon noise beyond the limb, in the ring
    :data:`outside`, through one filter, per frame, in each quadrant of the
    detector: the same line as :func:`line`, with the same signal without
    noise in every region.

    Parameters
    ----------
    side
        The filter, ``THIN`` or ``THICK``.
    """
    r, quadrant = _grid()
    s = signal(side).ndarray.to_value(u.DN)
    v, weight = _variance(side)
    ring = (r >= outside[0]) & (r < outside[1])
    result = []
    for i in range(4):
        w = ring & (quadrant == i)
        b, a = _regress([s[w], -np.ones(w.sum())], v[w], weight[w])
        result.append(a / b)
    return np.array(result) * u.DN


@functools.cache
def _leak_eclipses() -> np.ndarray:
    """
    The leak the eclipses expect through the thin filter on the day of the
    run in each region, in DN per frame
    (:func:`aia_94_leak_paper.thick_filter.expected`).
    """
    thick_filter = aia_94_leak_paper.thick_filter
    exposures = thick_filter.load().exposures
    exposure = u.Quantity([exposures[g].mean().ndarray for g in _groups("THIN")]).mean()
    return _binned(thick_filter.expected().image * exposure)


def _fit(where: np.ndarray) -> tuple[float, float]:
    r"""
    The attenuation of the EUV, :math:`\tau`, and the multiple :math:`c` of
    the leak the eclipses expect, fit to the signals of some regions.
    """
    thin, thick = (signal(s).ndarray.to_value(u.DN) for s in ("THIN", "THICK"))
    tau, c = _regress(
        [thin[where], _leak_eclipses()[where]],
        thick[where],
        np.ones(where.sum()),
    )
    return tau, c


@functools.cache
def attenuation(measure: str = "noise", half: None | str = None) -> Attenuation:
    """
    How much the thick focal-plane filter passes of the leak, and of the EUV
    where the measure fits it, relative to the thin one.

    Parameters
    ----------
    measure
        One of :data:`measures`: ``"noise"``, the ratio of the signals without
        photon noise through the two filters, :func:`line`, the mean of the
        quadrants; or ``"eclipses"``, from the signals through the two filters
        and the leak the eclipses expect through the thin one.
    half
        One of :data:`halves`, to fit the noise in only that half of the
        regions, or :obj:`None` to fit it in them all.
    """
    r, quadrant = _grid()
    if measure == "noise":
        thin, thick = (line(side, half) for side in ("THIN", "THICK"))
        quadrants = (thick.center / thin.center).to_value(u.one)
        return Attenuation(leak=float(quadrants.mean()), leak_quadrants=quadrants)
    if measure == "eclipses":
        tau, c = _fit(r < radius)
        quadrants = [sum(_fit((r < radius) & (quadrant == i))) for i in range(4)]
        return Attenuation(leak=tau + c, leak_quadrants=np.array(quadrants), euv=tau)
    raise ValueError(f"measure must be one of {measures}, got {measure!r}")


@functools.cache
def uncertainty(measure: str = "noise") -> float:
    """
    The uncertainty of how much of the leak the thick filter passes,
    :attr:`Attenuation.leak`: the spread among the quadrants of the detector
    in quadrature with what all of the quadrants share.

    For the noise that is the zero of the signal through the thick filter,
    by what the same line gives beyond the limb, :func:`beyond`, where there
    is next to no leak for it to pass, and how straight the line is, by half
    the difference between the two halves of the regions, :data:`halves`.
    For the eclipses it is the size of the leak they expect, by their
    scatter about their doubling
    (:attr:`aia_94_leak_paper.eclipses.Growth.scatter`).

    Parameters
    ----------
    measure
        One of :data:`measures`.
    """
    result = attenuation(measure)
    if measure == "noise":
        zero = beyond("THICK").mean() / line("THIN").center.mean()
        faint, bright = (attenuation(measure, half).leak for half in halves)
        shared = [zero.to_value(u.one), (bright - faint) / 2]
    else:
        eclipses = aia_94_leak_paper.eclipses
        scatter = eclipses.growth(eclipses.history()).scatter
        shared = [(result.leak - result.euv) * scatter]
    return float(np.linalg.norm([result.leak_spread, *shared]))


def passed(measure: str = "noise") -> na.ScalarArray:
    """
    How much of the leak the thick filter passes in each region within
    :data:`radius` of disk center, by the fit of :func:`attenuation`, and
    not a number beyond.

    Parameters
    ----------
    measure
        One of :data:`measures`: ``"noise"``, the signal without photon noise
        through the thick filter over the limb-darkened disk fit to that
        through the thin one; or ``"eclipses"``, what is left of the signal
        through the thick filter without the EUV, over the leak the eclipses
        expect through the thin one.
    """
    r, quadrant = _grid()
    thin, thick = (signal(s).ndarray.to_value(u.DN) for s in ("THIN", "THICK"))
    if measure == "noise":
        lines = {side: line(side) for side in ("THIN", "THICK")}
        noiseless = thick - _variance("THICK")[0] / lines["THICK"].slope[quadrant]
        shape = 1 - lines["THIN"].limb_darkening[quadrant] * (1 - _mu(r))
        result = noiseless / (lines["THIN"].center.to_value(u.DN)[quadrant] * shape)
    elif measure == "eclipses":
        tau = attenuation(measure).euv
        with np.errstate(divide="ignore", invalid="ignore"):
            result = tau + (thick - tau * thin) / _leak_eclipses()
    else:
        raise ValueError(f"measure must be one of {measures}, got {measure!r}")
    return na.ScalarArray(np.where(r < radius, result, np.nan), axes=_axes)


def metal(
    wavelength: u.Quantity | na.AbstractScalar,
    table: None | str = None,
) -> na.AbstractScalar:
    """
    How much the thick focal-plane filter would pass, relative to the thin
    one, of light that crossed the metal: what its extra zirconium transmits,

    .. math::

        e^{-4 \\pi k \\, \\Delta d / \\lambda},

    where :math:`k` is the extinction coefficient of zirconium at the
    wavelength :math:`\\lambda` and :math:`\\Delta d` is how much more
    zirconium the thick filter has. The reflections at the surfaces of the
    two filters, and the oxide on them, are the same, and so are left out
    of the ratio.

    Parameters
    ----------
    wavelength
        The wavelength of the light in vacuum.
    table
        The table of the optical constants of zirconium in optika, one of
        :data:`tables`, or :obj:`None` for optika's default.
    """
    chemical = optika.chemicals.Chemical("Zr", table=table)
    extra = zirconium["thick"] - zirconium["thin"]
    depth = chemical.absorption(na.as_named_array(wavelength)) * extra
    return np.exp(-depth.to(u.one).value)


def metal_visible(table: None | str = None) -> float:
    """
    The most that the thick focal-plane filter would pass, relative to the
    thin one, of light in :data:`visible` that crossed the metal,
    :func:`metal`.

    Parameters
    ----------
    table
        The table of the optical constants of zirconium in optika, one of
        :data:`tables`, or :obj:`None` for optika's default.
    """
    wavelength = na.geomspace(*visible, axis="wavelength", num=1001)
    return float(metal(wavelength, table).max().ndarray)


def metal_reaches(fraction: float, table: None | str = None) -> None | u.Quantity:
    """
    The shortest wavelength in :data:`visible` at which the thick filter
    would pass a fraction, relative to the thin one, of light that crossed
    the metal, :func:`metal`, or :obj:`None` if it passes less at all of them.

    Parameters
    ----------
    fraction
        The fraction.
    table
        The table of the optical constants of zirconium in optika, one of
        :data:`tables`, or :obj:`None` for optika's default.
    """
    wavelength = na.geomspace(*visible, axis="wavelength", num=1001)
    reaches = metal(wavelength, table).ndarray >= fraction
    if not reaches.any():
        return None
    return wavelength.ndarray[np.argmax(reaches)]
