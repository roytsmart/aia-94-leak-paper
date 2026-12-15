r"""
The leak with the whole Sun up, from the frames on each side of each end of
the run of 94 Å through its thick focal-plane filter.

With :math:`E` the EUV and :math:`L` the leak that reach the detector,
:math:`F` the flat field of each filter, and :math:`D` the dark of the
camera, the frames through the two filters are

.. math::

    S_\text{thin} = F_\text{thin} E + L + D, \qquad
    S_\text{thick} = F_\text{thick} \tau E + f L + D,

where the thick filter passes :math:`\tau` of the EUV and :math:`f` of the
leak. The EUV cancels once each is divided by its own flat field, which is
level 1:

.. math::

    \frac{S_\text{thin} - D}{F_\text{thin}}
    - \frac{S_\text{thick} - D}{\tau F_\text{thick}}
    = \left( 1 - \frac{f}{\tau} \frac{F_\text{thin}}{F_\text{thick}} \right)
    \frac{L}{F_\text{thin}},

the leak in level 1, and times :math:`F_\text{thin}` the leak on the
detector, if the thick filter stops it (:math:`f` about 0;
:func:`aia_94_leak_paper.filters.attenuation`). Whatever it passes scales
the leak here and leaves its shape, so this measures the shape of the leak,
and its size only as well as :math:`f` is known.

:math:`D` is the mean of the frames taken with the shutter closed on the
days around the run, which holds what the dark of the pipeline lacks, and an
offset of each quadrant of the detector, read from the corners of the frames
through the thick filter, beyond the edge of the field of the telescope,
where neither EUV nor leak arrives. :math:`\tau` comes from the fine
structure of the bright EUV, which the leak, smooth, does not have.
"""

import dataclasses
import functools
import itertools

import astropy.units as u
import named_arrays as na
import numpy as np
import scipy.ndimage
import scipy.optimize

import aia_94_leak_paper

from ._archive import Switches, load

__all__ = [
    "Disk",
    "Image",
    "annulus",
    "around",
    "disk",
    "edge",
    "ends",
    "expected",
    "extent",
    "leak",
    "limb",
    "pattern",
    "response",
    "ring",
    "smoothing",
    "step",
    "texture",
    "transmission",
    "wing",
]

ends: tuple[str, ...] = ("START", "END")
"""The ends of the run, each with a group of frames through each filter."""

extent: float = 1.3
"""
How far from the center of the disk the leak is fit with a disk through a
point spread function, in solar radii: closer to the edge of the field the
leak falls away from it.
"""

limb: float = 0.03
"""
How close to the limb, in solar radii, bins are left out of that fit and of
:func:`response`: the limb of the leak is sharper than a bin.
"""

smoothing: float = 4
"""The standard deviation of the Gaussian :func:`response` is smoothed with, in bins."""

wing: tuple[float, float] = (1.05, 1.15)
"""
The ring the wing of the leak is measured in, in solar radii: that of the
glow of the eclipses (:attr:`aia_94_leak_paper.eclipses.Leak.glow`).
"""

step: tuple[float, float, float] = (1.0, 1.05, 1.1)
"""
The edges of the two rings beyond the limb between which the flat field
steps up, in solar radii.
"""

pattern: tuple[float, float] = (0.3, 0.9)
"""The ring the pattern of the leak across the detector is measured in, in solar radii."""

_near = (20 * u.pix, 60 * u.pix)
"""How far from the edge of the field the annuli just inside and just outside it lie."""

_far = 350 * u.pix
"""How far beyond the edge of the field the corners of the detector count as far from it."""

_beyond = 180 * u.pix
"""
How far beyond the edge of the field a bin must be for the frames through
the thick filter to be dark there, where the offsets of the quadrants are
read.
"""

_inside = 40 * u.pix
"""How far within the edge of the field a bin must be to count as inside it."""

_fine = 4
"""
The standard deviation of the Gaussian that separates the fine structure of
an image from the rest, in bins.
"""

_bright = 97
"""The percentile of the signal within :data:`extent` above which the EUV is bright enough to give :math:`\\tau`."""

_quiet = 80
"""The percentile of the EUV on the disk below which the Sun is quiet enough to give :func:`texture`."""

_axes = ("y", "x")


@functools.cache
def _switches() -> Switches:
    """The archive, read once."""
    return load()


@functools.cache
def _grid() -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """
    The bins of the archive, as arrays aligned ``(y, x)``: their distance
    from the center of the disk in solar radii, their angle about it from
    the ``x`` axis of the detector in degrees, their distance from the
    center of the field in pixels, and their quadrant.
    """
    switches = _switches()
    position = switches.position
    shape = switches.closed.shape
    x = position.x.broadcast_to({a: shape[a] for a in _axes}).ndarray_aligned(_axes)
    y = position.y.broadcast_to({a: shape[a] for a in _axes}).ndarray_aligned(_axes)
    distance = switches.distance.ndarray_aligned(_axes).to_value(u.pix)
    quadrant = switches.quadrant.ndarray_aligned(_axes)
    return np.hypot(x, y), np.degrees(np.arctan2(y, x)), distance, quadrant


def _inside_field() -> np.ndarray:
    """The bins inside the field of the telescope."""
    *_, distance, _ = _grid()
    return distance < (_switches().edge - _inside).to_value(u.pix)


@functools.cache
def _dark() -> np.ndarray:
    """
    The dark of the camera in each bin, in DN: the mean of the frames taken
    with the shutter closed, with the brightest and faintest
    :data:`aia_94_leak_paper.eclipses.trim` of them trimmed as the darks of
    the eclipses are, against particle hits.
    """
    trim = aia_94_leak_paper.eclipses.trim
    dark = na.mean_trimmed(_switches().closed, q=trim, axis="time")
    return dark.ndarray_aligned(_axes).to_value(u.DN)


@functools.cache
def _frames(end: str) -> dict[str, np.ndarray]:
    """
    The frames through each filter at one end of the run, keyed ``THIN`` and
    ``THICK``, in level 1 in DN per second, aligned ``(time, y, x)``: level
    0 less the dark and the offset of each quadrant, over the flat field of
    the filter and the exposure time.

    The offset of a quadrant is the median, in its corner beyond the field,
    of the mean of the frames through the thick filter, which are dark there.
    """
    switches = _switches()
    *_, distance, quadrant = _grid()
    corner = distance > (switches.edge + _beyond).to_value(u.pix)
    axes = ("time",) + _axes
    raw = {
        side: switches.images[f"{end}_{side}"].ndarray_aligned(axes).to_value(u.DN)
        - _dark()
        for side in ("THIN", "THICK")
    }
    thick = raw["THICK"].mean(axis=0)
    offset = np.array([np.median(thick[corner & (quadrant == q)]) for q in range(4)])
    result = {}
    for side, frames in raw.items():
        flat = switches.flats[side].ndarray_aligned(_axes)
        exposure = switches.exposures[f"{end}_{side}"].ndarray.to_value(u.s)
        result[side] = (frames - offset[quadrant]) / flat / exposure[:, None, None]
    return result


def _smooth_leak() -> np.ndarray:
    """
    The bins where the leak has no fine structure of its own: farther than
    twice :data:`_fine` from the limb, where the leak ends, and from the
    seams between the quadrants, where the gain of the amplifier steps.
    """
    switches = _switches()
    r, *_ = _grid()
    clear = 2 * _fine
    shape = switches.closed.shape
    seam = [np.abs(np.arange(shape[a]) - (shape[a] - 1) / 2) < clear for a in _axes]
    near_limb = np.abs(r - 1) * switches.radius < clear
    return ~(near_limb | seam[0][:, None] | seam[1][None, :])


def _highpass(image: np.ndarray) -> np.ndarray:
    """The fine structure of an image: what a Gaussian of :data:`_fine` bins smooths away."""
    return image - scipy.ndimage.gaussian_filter(image, _fine)


@functools.cache
def transmission() -> float:
    r"""
    How much of the EUV the thick filter passes, relative to the thin one,
    :math:`\tau`.

    It is measured at the start of the run, where the last frame through the
    thin filter and the first through the thick one are a frame apart: the
    fine structure of each frame, where the EUV is brightest, is regressed
    on that of the mean frame through the thin filter, a line in time is fit
    to the slopes of the frames through each filter, and :math:`\tau` is the
    ratio of the two lines at the switch. The smooth leak has no fine
    structure away from its limb and from the seams between the quadrants
    of the detector, which are left out, so it does not enter. At the end
    of the run the routine check of the filters comes between the two
    groups of frames, three minutes in which the brightest regions change,
    so that end is not used.
    """
    switches = _switches()
    r, *_ = _grid()
    frames = _frames("START")
    reference = frames["THIN"].mean(axis=0)
    region = (r < extent) & _smooth_leak()
    where = region & (reference > np.percentile(reference[region], _bright))
    fine = _highpass(reference)[where]
    start = switches.times["START_THIN"].ndarray[0]
    seconds, slopes = {}, {}
    for side in frames:
        times = switches.times[f"START_{side}"].ndarray
        seconds[side] = (times - start).to_value(u.s)
        slopes[side] = np.array(
            [np.sum(_highpass(f)[where] * fine) / np.sum(fine**2) for f in frames[side]]
        )
    switch = (seconds["THIN"][-1] + seconds["THICK"][0]) / 2
    at_switch = {
        side: np.polyval(np.polyfit(seconds[side], slopes[side], deg=1), switch)
        for side in frames
    }
    return float(at_switch["THICK"] / at_switch["THIN"])


@dataclasses.dataclass(frozen=True)
class Image:
    """
    The leak with the whole Sun up, per second, in bins with the axes ``y``
    and ``x``, if the thick filter stops all of it.
    """

    detector: na.ScalarArray
    """The leak in the units of the detector, which is level 0."""

    level_1: na.ScalarArray
    """The leak in level 1: on the detector, over the flat field of the thin filter."""

    euv: na.ScalarArray
    """
    The EUV in level 1 through the thin filter: the frames through the thick
    one over what it passes.
    """

    position: na.Cartesian2dVectorArray
    """The center of each bin, in solar radii from the center of the disk."""

    distance: na.ScalarArray
    """How far the center of each bin is from the center of the field of the telescope."""

    edge: u.Quantity
    """How far from its center the field of the telescope ends."""

    @property
    def r(self) -> na.ScalarArray:
        """The distance of each bin from the center of the disk, in solar radii."""
        return np.sqrt(np.square(self.position.x) + np.square(self.position.y))


@functools.cache
def _leak(end: str) -> tuple[np.ndarray, np.ndarray]:
    """The leak in level 1 and the EUV in level 1 at one end of the run, in DN per second."""
    frames = _frames(end)
    euv = frames["THICK"].mean(axis=0) / transmission()
    return frames["THIN"].mean(axis=0) - euv, euv


@functools.cache
def leak(end: None | str = None) -> Image:
    """
    The leak with the whole Sun up: the frames through the thin filter less
    those through the thick one beside them over what it passes of the EUV.

    The frames of each group are averaged as they are, not trimmed: a faint
    bin holds few EUV photons, of about two DN each, and trimming its
    brightest frames would cut them.

    Parameters
    ----------
    end
        One of :data:`ends`, or :obj:`None` for the mean of both.
    """
    switches = _switches()
    level_1, euv = (
        np.mean(a, axis=0)
        for a in zip(*[_leak(e) for e in (ends if end is None else (end,))])
    )
    flat = switches.flats["THIN"].ndarray_aligned(_axes)
    rate = u.DN / u.s
    return Image(
        detector=na.ScalarArray(level_1 * flat * rate, axes=_axes),
        level_1=na.ScalarArray(level_1 * rate, axes=_axes),
        euv=na.ScalarArray(euv * rate, axes=_axes),
        position=switches.position,
        distance=switches.distance,
        edge=switches.edge,
    )


@functools.cache
def _steady() -> np.ndarray:
    """
    The bins where the two ends of the run agree: where the Sun changed
    between frames, the EUV does not cancel. A bin agrees if the leak at the
    two ends differs by less than five times the robust spread of the
    differences among the bins inside the field.
    """
    difference = _leak("START")[0] - _leak("END")[0]
    inside = _inside_field()
    center = np.median(difference[inside])
    spread = 1.4826 * np.median(np.abs(difference[inside] - center))
    return np.abs(difference - center) < 5 * spread


def ring(
    image: na.ScalarArray, inner: float, outer: float, sector: None | str = None
) -> float | u.Quantity:
    """
    The median of an image of :func:`leak` in a ring about the center of the
    disk, over the bins inside the field of the telescope.

    Parameters
    ----------
    image
        The image, with the axes ``y`` and ``x``.
    inner
        The inner radius of the ring, in solar radii.
    outer
        Its outer radius.
    sector
        The quarter of the ring to keep, ``east``, ``west``, ``north``, or
        ``south`` on the detector, all of it if :obj:`None`.
    """
    r, angle, *_ = _grid()
    where = (r >= inner) & (r < outer) & _inside_field()
    if sector is not None:
        toward = {"west": 0, "north": 90, "east": 180, "south": -90}[sector]
        where &= np.abs((angle - toward + 180) % 360 - 180) < 45
    return np.median(image.ndarray_aligned(_axes)[where])


def around(
    image: na.ScalarArray, inner: float, outer: float, count: int = 12
) -> tuple[np.ndarray, np.ndarray | u.Quantity]:
    """
    The median of an image of :func:`leak` in equal sectors of a ring about
    the center of the disk, over the bins inside the field of the telescope:
    the angle of the middle of each sector, in degrees from the ``x`` axis
    of the detector, and the medians.

    Parameters
    ----------
    image
        The image, with the axes ``y`` and ``x``.
    inner
        The inner radius of the ring, in solar radii.
    outer
        Its outer radius.
    count
        How many sectors the ring is cut into.
    """
    r, angle, *_ = _grid()
    values = image.ndarray_aligned(_axes)
    ring = (r >= inner) & (r < outer) & _inside_field()
    edges = np.linspace(-180, 180, count + 1)
    medians = [
        np.median(values[ring & (angle >= lo) & (angle < hi)])
        for lo, hi in itertools.pairwise(edges)
    ]
    return (edges[:-1] + edges[1:]) / 2, u.Quantity(medians)


def annulus(
    image: na.ScalarArray, inner: u.Quantity, outer: u.Quantity
) -> float | u.Quantity:
    """
    The median of an image of :func:`leak` in an annulus about the center of
    the field of the telescope, which crosses its edge in the corners of the
    detector.

    Parameters
    ----------
    image
        The image, with the axes ``y`` and ``x``.
    inner
        The inner radius of the annulus, in pixels.
    outer
        Its outer radius.
    """
    *_, distance, _ = _grid()
    where = (distance >= inner.to_value(u.pix)) & (distance < outer.to_value(u.pix))
    return np.median(image.ndarray_aligned(_axes)[where])


def edge(image: na.ScalarArray) -> tuple[u.Quantity, u.Quantity, u.Quantity]:
    """
    The median of an image of :func:`leak` just inside the edge of the field
    of the telescope, just outside it, and far beyond it in the corners of
    the detector.

    Parameters
    ----------
    image
        The image, with the axes ``y`` and ``x``.
    """
    radius = _switches().edge
    reach = _switches().distance.max().ndarray
    lo, hi = _near
    return (
        u.Quantity(annulus(image, radius - hi, radius - lo)),
        u.Quantity(annulus(image, radius + lo, radius + hi)),
        u.Quantity(annulus(image, radius + _far, reach + 1 * u.pix)),
    )


@dataclasses.dataclass(frozen=True)
class Disk:
    """
    A limb-darkened disk through a point spread function, fit to the leak
    on the detector with the whole Sun up.
    """

    amplitude: u.Quantity
    """The disk at its center before the point spread function, per second."""

    limb_darkening: float
    """The coefficient :math:`u` of :math:`1 - u (1 - \\mu)`."""

    psf: "aia_94_leak_paper.eclipses.PSF"
    """The point spread function: a sharp core and a Gaussian wing."""

    image: na.ScalarArray
    """
    The disk through the point spread function, in the bins of :func:`leak`,
    per second.
    """


def _disk(q: np.ndarray) -> np.ndarray:
    """The image of a disk with the parameters amplitude, limb darkening, wing fraction and width."""
    amplitude, limb_darkening, eta, sigma = q
    r, *_ = _grid()
    mu = np.sqrt(np.clip(1 - np.square(r), 0, 1))
    disk = np.where(r < 1, 1 - limb_darkening * (1 - mu), 0.0)
    psf = aia_94_leak_paper.eclipses.PSF(eta=eta, sigma=sigma)
    return amplitude * psf(disk[None], _switches().radius)[0]


@functools.cache
def disk() -> Disk:
    r"""
    The model of the eclipses fit to the leak with the whole Sun up: a
    limb-darkened disk, :math:`1 - u (1 - \mu)`, through a point spread
    function with a sharp core and a Gaussian wing
    (:class:`aia_94_leak_paper.eclipses.PSF`), in the units of the detector,
    with no flat field.

    It is fit within :data:`extent` of the center of the disk, inside the
    field, away from the limb (:data:`limb`), where the two ends of the run
    agree, with the loss of the eclipse fits, which bounds the pull of what
    is left of the EUV of the active regions.
    """
    data = leak().detector.ndarray_aligned(_axes).to_value(u.DN / u.s)
    r, *_ = _grid()
    where = (r < extent) & (np.abs(r - 1) > limb) & _inside_field() & _steady()
    scale = np.median(data[r < 0.1])
    solution = scipy.optimize.least_squares(
        lambda q: (_disk(q) - data)[where] / scale,
        x0=[scale / 0.7, 0.5, 0.4, 1.0],
        bounds=([0, -0.5, 0, 0.05], [np.inf, 1.5, 0.95, 5]),
        loss="soft_l1",
        f_scale=0.03,
    )
    amplitude, limb_darkening, eta, sigma = solution.x
    return Disk(
        amplitude=amplitude * u.DN / u.s,
        limb_darkening=float(limb_darkening),
        psf=aia_94_leak_paper.eclipses.PSF(eta=float(eta), sigma=float(sigma)),
        image=na.ScalarArray(_disk(solution.x) * u.DN / u.s, axes=_axes),
    )


@functools.cache
def expected() -> Disk:
    """
    The leak the eclipses expect on the day of the run, on the detector: the
    disk of the last eclipse (:func:`aia_94_leak_paper.eclipses.history`),
    grown to the day at the doubling time of the leak
    (:func:`aia_94_leak_paper.eclipses.growth`), through the point spread
    function of the eclipses, times the flat field of the thin filter
    relative to its value at disk center, as the model of the eclipses has
    it.
    """
    eclipses = aia_94_leak_paper.eclipses
    switches = _switches()
    leaks = eclipses.history()
    last = leaks[-1]
    times = switches.times["START_THICK"].ndarray
    years = (times[0] - last.time).to(u.yr)
    grown = 2 ** (years / eclipses.growth(leaks).doubling).to_value(u.one)
    amplitude = (last.amplitude * grown).to(u.DN / u.s)
    psf = eclipses.psf()
    q = [amplitude.value, last.limb_darkening, psf.eta, psf.sigma]
    flat = switches.flats["THIN"]
    flat = flat / eclipses.at_center(flat, switches.center, switches.radius)
    return Disk(
        amplitude=amplitude,
        limb_darkening=last.limb_darkening,
        psf=psf,
        image=na.ScalarArray(_disk(np.array(q)) * u.DN / u.s, axes=_axes) * flat,
    )


@functools.cache
def response() -> na.ScalarArray:
    """
    How the detector answers the leak across the field: the leak over the
    round disk fit to it (:func:`disk`), smoothed.

    The photosphere is the same all the way round, so what is left once the
    round disk is divided out is the instrument: the gain of the amplifier
    of each quadrant, and the pattern of the leak across the field. The
    ratio is smoothed with a Gaussian of :data:`smoothing` bins, within each
    quadrant so that the steps between the amplifiers stay sharp, over the
    bins where the two ends of the run agree and that are away from the limb
    (:data:`limb`). Beyond the edge of the field it is not defined.
    """
    data = leak().detector.ndarray_aligned(_axes).to_value(u.DN / u.s)
    model = disk().image.ndarray_aligned(_axes).to_value(u.DN / u.s)
    r, _, distance, quadrant = _grid()
    field = distance < _switches().edge.to_value(u.pix)
    good = field & _steady() & (np.abs(r - 1) > limb)
    ratio = np.where(good, data / model, 0.0)
    result = np.full(data.shape, np.nan)
    for q in range(4):
        part = quadrant == q
        total = scipy.ndimage.gaussian_filter(np.where(part, ratio, 0.0), smoothing)
        weight = scipy.ndimage.gaussian_filter((good & part).astype(float), smoothing)
        with np.errstate(invalid="ignore", divide="ignore"):
            result[part & field] = (total / weight)[part & field]
    return na.ScalarArray(result, axes=_axes)


def texture() -> tuple[float, float]:
    """
    How much of the fine structure of the flat field the leak carries, and
    the standard error of it: one if the leak is seen through the flat field
    as the EUV is, none if it is not.

    In level 1 the leak is divided by the flat field, so what it does not
    carry of the flat field shows there inverted. The fine structure of the
    leak in level 1 (what a Gaussian of :data:`_fine` bins smooths away,
    relative to the rest) is regressed on that of the flat field of the thin
    filter, over the quiet disk: within 0.9 radii, away from the seams
    between the quadrants, where the EUV is below its :data:`_quiet` th
    percentile and the two ends of the run agree. The share carried is one
    plus the slope.
    """
    image = leak()
    r, *_ = _grid()
    euv = image.euv.ndarray_aligned(_axes).to_value(u.DN / u.s)
    disk = (r < 0.9) & _smooth_leak()
    where = disk & (euv < np.percentile(euv[disk], _quiet)) & _steady()

    def fine(a: np.ndarray) -> np.ndarray:
        return (a / scipy.ndimage.gaussian_filter(a, _fine) - 1)[where]

    flat = fine(_switches().flats["THIN"].ndarray_aligned(_axes))
    level_1 = fine(image.level_1.ndarray_aligned(_axes).to_value(u.DN / u.s))
    slope = np.sum(flat * level_1) / np.sum(flat**2)
    residual = level_1 - slope * flat
    error = np.sqrt(np.sum(residual**2) / (flat.size - 1) / np.sum(flat**2))
    return float(1 + slope), float(error)
