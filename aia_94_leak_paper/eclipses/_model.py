"""
The leak read from the ingress of an eclipse.

During ingress the atmosphere absorbs the EUV well before the visible disk
sets, so for some tens of seconds each part of the disk is seen in visible
light alone. Each bin is put on a clock started by its own EUV edge (when
171 Å falls through half of its value before the eclipse). The disk near
its center tells when the visible disk is half set there,
:math:`s_\\mathrm{set}`, and in a window of that clock which opens once the
EUV is gone (:data:`gone`) and ends well before the setting (:data:`window`),
the 94 Å frames near the center of the disk are fit with one number,

.. math::

    I_{94} = A \\, R \\, \\mathrm{PSF} * \\left( \\left[1 - u (1 - \\mu)\\right]
        \\tfrac{1}{2} \\mathrm{erfc}\\frac{s - s_\\mathrm{set}}{w} \\right),

the amplitude :math:`A` of the disk of the leak. No EUV is fit with it: a
share of the image before the edge, fit beside the leak, does not fall as the
window opens later and is less than none in a quarter of the eclipses, so it
is not EUV left over, and the leak scatters more about its exponential with
it than without. Everything about the shape of the leak
is measured with the whole Sun up
(:func:`aia_94_leak_paper.thick_filter.disk`,
:func:`aia_94_leak_paper.thick_filter.shading`): its limb darkening
:math:`u`, its point spread function, a sharp core and a broad Gaussian wing
which carries a fraction :math:`\\eta` of the light, and its pattern
:math:`R` across the disk relative to disk center. The shape matters little
here: in the window the disk is still up near its center, and the factor
after :math:`A R` is the little of the wing lost from the part of the disk
that has already set.

The frames are level 0, what the camera read (the archive puts level 1 back
into it), less the dark: the mean of the frames of the umbra, in DN, before
any frame is divided by its exposure time. The leak is not seen through the
flat field :math:`F` as the EUV is, so in level 1 the shape of the disk is
times :math:`R / F`. The amplitude :math:`A` is in level 0, which is level 1
times the flat field at disk center, :math:`F_c`.
"""

import dataclasses
import datetime
import hashlib
import pathlib

import astropy.time
import astropy.units as u
import joblib
import named_arrays as na
import numpy as np
import scipy.ndimage
import scipy.special

import aia_94_leak_paper

from ._archive import directory_default

__all__ = [
    "PSF",
    "Growth",
    "Leak",
    "extent",
    "fit",
    "gone",
    "growth",
    "history",
    "measure",
    "onset",
    "psf",
    "revision",
    "seen",
    "shortest",
    "trim",
    "width",
    "window",
]

revision: int = 7
"""
The revision of the model, raised whenever a change to it changes the leak it
measures. A table of the leak records the revision it was made with, and
:func:`aia_94_leak_paper.correction.update` refuses to add eclipses measured
with another to it.
"""

window: tuple[u.Quantity, u.Quantity] = (32 * u.s, 16 * u.s)
"""
How long before the visible disk is half set near the center of the disk the
window the leak is read in starts and ends, before much of the disk has set.
It starts no sooner than :data:`gone`, so it is shorter when the disk sets
early, as it does near the minimum of the solar cycle, and an eclipse whose
window is shorter than :data:`shortest` is refused.
"""

shortest: u.Quantity = 4 * u.s
"""
The shortest window the leak is read in. The shortest of the archive is that
of 2019-08-18, 4.8 s.
"""

gone: u.Quantity = 48 * u.s
"""
How long after the EUV edge of a bin near the center of the disk its EUV is
gone, and the soonest the window opens. The edge is that of 171 Å, and 94 Å
is absorbed lower: it is at half 12 to 27 s later, latest near the maximum
of the solar cycle, when the visible disk sets later too and the window
opens later with it.
"""

width: u.Quantity = 6 * u.s
"""
The width :math:`w` of the setting of the visible disk, which enters only
the little of the wing lost from the part of the disk already set.
"""

_before = (-40, -15)
"""The frames before the edge of a bin which give its image before the edge, in seconds."""

_near = 0.3
"""How far from the center of the disk the setting is timed, in solar radii."""

extent: float = 0.6
"""How far from the center of the disk bins are fit, in solar radii."""

_clock = (40, 112, 2)
"""The first and last second after the EUV edge, and the step, of the curve the setting is timed on."""

_plateau = (48, 60)
"""The seconds after the EUV edge the top of that curve is first taken from, before the setting is known."""

_passes = 4
"""How many times the fit is made again, with the samples left out."""

_clip = 4
"""How many robust standard deviations from the fit a sample may lie, against the particle hits the despiker missed."""

_downsample = 4
"""The factor the images are averaged down by before the wing is computed."""

trim: float = 0.25
"""
The fraction of the frames of the umbra trimmed from each end, brightest and
faintest, before the rest are averaged into the dark.
"""

_memory = joblib.Memory(
    directory_default / "joblib",
    verbose=0,
)

_code = hashlib.sha256(pathlib.Path(__file__).read_bytes()).hexdigest()
"""
A digest of this module, passed to every cached function (:func:`_key`),
since `joblib` keys only on the source of the function it caches and not on
the functions that one calls.
"""


def _key() -> str:
    """The digests of this module and of those the pattern of the leak comes from."""
    return _code + aia_94_leak_paper.thick_filter._model._code


@dataclasses.dataclass(frozen=True)
class PSF:
    """The point spread function of the leak: a sharp core and a Gaussian wing."""

    eta: float
    """The fraction of the light in the wing."""

    sigma: float
    """The standard deviation of the wing, in solar radii."""

    def __call__(self, images: np.ndarray, radius: float) -> np.ndarray:
        """
        Images seen through this point spread function.

        The wing is broad, so it is computed on images averaged down by
        :data:`_downsample` and repeated back up.

        Parameters
        ----------
        images
            A stack of images, with the last two axes ``y`` and ``x``.
        radius
            The radius of the disk, in bins.
        """
        n = _downsample
        *rest, ny, nx = images.shape
        small = images.reshape(*rest, ny // n, n, nx // n, n).mean(axis=(-3, -1))
        sigma = self.sigma * radius / n
        wing = scipy.ndimage.gaussian_filter(
            small,
            sigma=(0,) * len(rest) + (sigma, sigma),
            mode="constant",
            truncate=4,
        )
        wing = np.repeat(np.repeat(wing, n, axis=-2), n, axis=-1)
        return (1 - self.eta) * images + self.eta * wing


@dataclasses.dataclass
class _Ingress:
    """The arrays of one ingress the model is fit to, aligned as ``(time, y, x)``."""

    date: datetime.date
    s: np.ndarray
    """The time of each frame after the EUV edge of each bin, in seconds."""
    data: np.ndarray
    """94 Å in level 0, less the dark, scaled to the median exposure, in DN."""
    before: np.ndarray
    """94 Å before the EUV edge of each bin, in level 0 less the dark, in DN."""
    r: np.ndarray
    """The distance of each bin from the center of the disk, in solar radii."""
    flat: np.ndarray
    """The flat field of each bin relative to that at disk center, which the EUV is seen through."""
    shading: np.ndarray
    """The pattern of the leak in each bin relative to that at disk center, one beyond the limb."""
    core: np.ndarray
    """The bins of the bright cores of active regions, which are left out."""
    use: np.ndarray
    """The samples the model is fit to."""
    setting: float
    """How long after the EUV edge of a bin the visible disk is half set there, in seconds."""
    opens: float
    """How long after the EUV edge of a bin the window the leak is read in opens, in seconds."""
    radius: float
    """The radius of the disk, in bins."""
    exposure: u.Quantity
    """The median exposure time of the 94 Å frames."""
    time: astropy.time.Time
    """When the 171 Å disk mean began to fall."""


def _seconds(times: na.ScalarArray, start: astropy.time.Time) -> na.ScalarArray:
    """Times after a start, in seconds, as a named array of floats."""
    return na.ScalarArray((times.ndarray - start).to_value(u.s), axes=times.axes)


def _shading(eclipse: "aia_94_leak_paper.eclipses.Eclipse") -> na.ScalarArray:
    """The pattern of the leak across the disk, in the bins of an eclipse."""
    return aia_94_leak_paper.thick_filter.shading(
        eclipse.position, eclipse.center, eclipse.radius
    )


def _span(setting: float) -> tuple[float, float]:
    """
    When the window the leak is read in opens and closes, in seconds after
    the EUV edge of a bin, for the time the visible disk is half set there.
    """
    lead, lag = (t.to_value(u.s) for t in window)
    return max(setting - lead, gone.to_value(u.s)), setting - lag


def _short(setting: float) -> bool:
    """Whether the window of a setting is shorter than :data:`shortest`."""
    opens, closes = _span(setting)
    return closes - opens < shortest.to_value(u.s)


def _setting(s: np.ndarray, data: np.ndarray, near: np.ndarray) -> float:
    """
    How long after the EUV edge of a bin the visible disk is half set there,
    in seconds, from the frames alone: when the median of the bins near the
    center of the disk, in steps of the clock, falls through half of its
    value in :data:`window`.

    Parameters
    ----------
    s
        The time of each frame after the EUV edge of each bin, in seconds.
    data
        The frames, less the dark, over the pattern of the leak.
    near
        The bins near the center of the disk.
    """
    first, last, step = _clock
    starts = np.arange(first, last, step)
    curve = np.full(starts.size, np.nan)
    for i, start in enumerate(starts):
        where = near & (s >= start) & (s < start + step) & np.isfinite(data)
        if where.sum() > 30:
            curve[i] = np.median(data[where])
    plateau = _plateau
    # twice, since the window follows the setting it gives
    for _ in range(2):
        top = np.nanmedian(curve[(starts >= plateau[0]) & (starts < plateau[1])])
        below = (curve < top / 2) & (starts > plateau[1] - step)
        k = int(np.argmax(below))
        if not below.any() or k == 0 or not np.isfinite(curve[k - 1]):
            raise ValueError("the visible disk is not seen to set near disk center")
        fraction = (curve[k - 1] - top / 2) / (curve[k - 1] - curve[k])
        setting = float(starts[k - 1] + step / 2 + step * fraction)
        if _short(setting):
            # there is no window to take the top from again: the eclipse is
            # refused for it in `_ingress`, which names the cause
            break
        plateau = _span(setting)
    return setting


def _ingress(eclipse: "aia_94_leak_paper.eclipses.Eclipse") -> _Ingress:
    """Put the 94 Å frames of an ingress on the clock of the EUV edge of each bin."""
    images, exposures = eclipse.images, eclipse.exposures

    # the images are level 0, so the dark of each channel is the umbra in DN,
    # less which each frame is divided by its exposure time: the mean of the
    # umbra with its brightest and faintest frames trimmed, so that a particle
    # hit in one frame of it is not printed into every frame of its bin, and
    # with less noise than the median
    darks = {
        channel: na.mean_trimmed(images[f"UMBRA{channel}"], q=trim, axis="time")
        for channel in (94, 171)
    }

    def rate(key: str, channel: int) -> na.ScalarArray:
        return (images[key] - darks[channel]) / exposures[key]

    # when 171 falls through half its value before the eclipse, in each bin;
    # the corners beyond the field stop see nothing, and divide by zero
    t171 = _seconds(eclipse.times["INGRESS171"], eclipse.start)
    with np.errstate(divide="ignore", invalid="ignore"):
        transmission = rate("INGRESS171", 171) / rate("PRE171", 171).mean("time")
        below = transmission < 0.5
        after = np.argmax(below, axis="time")
        before = after | {"time": np.maximum(after["time"] - 1, 0)}
        va, vb = transmission[before], transmission[after]
        ta, tb = t171[{"time": before["time"]}], t171[{"time": after["time"]}]
        edge = ta + (va - 0.5) / (va - vb) * (tb - ta)
    crossed = np.any(below, axis="time") & (after["time"] > 0)

    # the edge is straight across the disk, so fit it with a plane
    position = eclipse.position
    r = np.sqrt(np.square(position.x) + np.square(position.y))
    axes = ("y", "x")
    x, y = position.x.broadcast_to(r.shape), position.y.broadcast_to(r.shape)
    on_disk = (crossed & (r < 0.95) & np.isfinite(edge)).ndarray_aligned(axes)
    design = np.stack(
        [
            np.ones(on_disk.sum()),
            x.ndarray_aligned(axes)[on_disk],
            y.ndarray_aligned(axes)[on_disk],
        ],
        axis=-1,
    )
    (t0, gx, gy), *_ = np.linalg.lstsq(
        design, edge.ndarray_aligned(axes)[on_disk], rcond=None
    )
    plane = t0 + gx * x + gy * y

    axes3 = ("time", "y", "x")

    # 94 on that clock, in level 0 less the dark, scaled to the median exposure
    exposure = np.median(exposures["INGRESS94"].ndarray)
    t94 = _seconds(eclipse.times["INGRESS94"], eclipse.start)
    s = t94 - plane

    def scaled(key: str) -> na.ScalarArray:
        return rate(key, 94) * exposure

    data = scaled("INGRESS94")

    # each bin before its edge, from its own frames where there are any
    early = (s >= _before[0]) & (s < _before[1])
    count = np.sum(early, axis="time")
    pre = scaled("PRE94").mean("time")
    before94 = np.where(
        count > 0,
        np.sum(np.where(early, data, 0 * u.DN), axis="time") / np.maximum(count, 1),
        pre,
    )

    # the bright cores of active regions are left out, where the EUV is gone last
    disk = r < 1
    core = disk & (
        before94
        > 4 * np.median(before94.ndarray_aligned(axes)[(r < 0.9).ndarray_aligned(axes)])
    )
    shading = _shading(eclipse)
    try:
        setting = _setting(
            s.ndarray_aligned(axes3),
            (data / shading).to(u.DN).ndarray_aligned(axes3).value,
            ((r < _near) & ~core).ndarray_aligned(axes),
        )
    except ValueError as error:
        raise ValueError(f"{eclipse.date}: {error}") from error
    opens, closes = _span(setting)
    if _short(setting):
        raise ValueError(
            f"{eclipse.date}: the visible disk is half set {setting:.1f} s after "
            f"the EUV edge, so the window the leak is read in would be "
            f"{max(closes - opens, 0):.1f} s long, from {opens:.1f} s, when the "
            f"EUV is gone, to {closes:.1f} s; the shortest allowed is {shortest:.0f}"
        )
    use = (s >= opens) & (s < closes) & (r < extent) & ~core

    return _Ingress(
        date=eclipse.date,
        s=s.ndarray_aligned(axes3),
        data=data.to(u.DN).ndarray_aligned(axes3).value,
        before=before94.to(u.DN).ndarray_aligned(axes).value,
        r=r.ndarray_aligned(axes),
        flat=(eclipse.flat / eclipse.flat_center).ndarray_aligned(axes),
        shading=shading.ndarray_aligned(axes),
        core=core.broadcast_to(r.shape).ndarray_aligned(axes),
        use=use.broadcast_to(s.shape).ndarray_aligned(axes3),
        setting=setting,
        opens=opens,
        radius=eclipse.radius,
        exposure=exposure,
        time=eclipse.start,
    )


def _disk(ingress: _Ingress, limb_darkening: float) -> np.ndarray:
    """A limb-darkened disk, one at its center, on the bins of an ingress."""
    mu = np.sqrt(np.clip(1 - np.square(ingress.r), 0, 1))
    return np.where(ingress.r < 1, 1 - limb_darkening * (1 - mu), 0)


def _model(q: np.ndarray, ingress: _Ingress, psf: PSF) -> np.ndarray:
    """The model of every frame of an ingress, for parameters ``q = (A, u, s_set, w)``."""
    amplitude, u_limb, s_set, w = q
    disk = amplitude * _disk(ingress, u_limb)
    images = disk * 0.5 * scipy.special.erfc((ingress.s - s_set) / w)
    return ingress.shading * psf(images, ingress.radius)


def psf() -> PSF:
    """
    The point spread function of the leak, measured with the whole Sun up
    (:func:`aia_94_leak_paper.thick_filter.disk`).
    """
    return aia_94_leak_paper.thick_filter.disk().psf


@dataclasses.dataclass(frozen=True)
class Leak:
    """
    The leak measured in one eclipse, in the units of the detector, which are
    level 1 times the flat field, without its pattern across the disk
    (:func:`aia_94_leak_paper.thick_filter.shading`), which is one at disk
    center.
    """

    date: datetime.date
    """The day of the eclipse."""

    time: astropy.time.Time
    """When the 171 Å disk mean began to fall."""

    amplitude: u.Quantity
    """The leak at disk center before the point spread function, per second."""

    limb_darkening: float
    """The coefficient :math:`u` of :math:`1 - u (1 - \\mu)`, that of the whole Sun up."""

    sunset: u.Quantity
    """How long after the EUV edge of a bin the visible disk is half set there, near disk center."""

    sunset_width: u.Quantity
    """The width of the setting, :math:`w`, :data:`width`."""

    lost: float
    """
    The share of the leak near disk center missing in the window, the wing of
    the part of the disk that has already set: the median over the samples
    fit.
    """

    center: u.Quantity
    """The leak at disk center with the whole disk up, wing included, per second."""

    quiet: u.Quantity
    """The median 94 Å signal within a third of a radius of disk center before the eclipse, per second."""

    rms: u.Quantity
    """The root-mean-square residual of the fit, per bin and frame, of the samples kept."""


@_memory.cache
def _fit(
    date: datetime.date,
    eta: float,
    sigma: float,
    limb_darkening: float,
    version: str,
    code: str,
) -> dict:
    eclipse = aia_94_leak_paper.eclipses.load(date)
    return _measure(_ingress(eclipse), PSF(eta=eta, sigma=sigma), limb_darkening)


def _measure(ingress: _Ingress, psf: PSF, limb_darkening: float) -> dict:
    """
    Fit the leak at disk center to the samples of an ingress in its window,
    by linear least squares, leaving out the samples farther than
    :data:`_clip` robust standard deviations from the fit, and those that
    are not a number, as a bin of blank pixels is.
    """
    use = ingress.use & np.isfinite(ingress.data)
    if not use.any():
        raise ValueError(f"{ingress.date}: no frame of the window is a number")
    w = width.to_value(u.s)
    leak = _model(np.array([1, limb_darkening, ingress.setting, w]), ingress, psf)
    whole = psf(_disk(ingress, limb_darkening), ingress.radius)
    model, data = leak[use], ingress.data[use]
    keep = np.ones(data.size, dtype=bool)
    for _ in range(_passes):
        amplitude = (model[keep] @ data[keep]) / (model[keep] @ model[keep])
        residual = data - amplitude * model
        spread = 1.4826 * np.median(np.abs(residual[keep]))
        keep = np.abs(residual) < _clip * spread
    r = ingress.r
    seen = amplitude * whole
    up = np.broadcast_to(ingress.shading * whole, leak.shape)
    per_second = 1 / ingress.exposure.to_value(u.s)
    return {
        "time": ingress.time.isot,
        "amplitude": float(amplitude) * per_second,
        "limb_darkening": float(limb_darkening),
        "sunset": ingress.setting,
        "sunset_width": w,
        "lost": float(1 - np.median(leak[use] / up[use])),
        "center": float(np.median(seen[r < 0.1])) * per_second,
        "quiet": float(np.median((ingress.before / ingress.flat)[r < 1 / 3]))
        * per_second,
        "rms": float(np.sqrt(np.mean(np.square(residual[keep])))),
    }


onset: int = 2016
"""
The year from which the leak is fit with an exponential.

Before it the leak is a faint diffuse glow, which lies above the
exponential the later eclipses follow. It is also the first year with an
eclipse in each season.
"""


def fit(date: datetime.date) -> Leak:
    """
    The leak in the ingress of one eclipse, with the shape of the leak with
    the whole Sun up (:func:`aia_94_leak_paper.thick_filter.disk`).

    Parameters
    ----------
    date
        A day of :data:`aia_94_leak_paper.eclipses.dates`.
    """
    disk = aia_94_leak_paper.thick_filter.disk()
    result = _fit(
        date,
        disk.psf.eta,
        disk.psf.sigma,
        disk.limb_darkening,
        aia_94_leak_paper.eclipses.version,
        _key(),
    )
    return _leak(date, result)


def measure(
    eclipse: "aia_94_leak_paper.eclipses.Eclipse",
    psf: PSF,
    limb_darkening: float,
) -> Leak:
    """
    The leak in the ingress of an eclipse that need not be in the archive,
    such as one of a season after the last of
    :data:`aia_94_leak_paper.eclipses.dates`, with a given shape of the leak,
    as :func:`fit` measures one in the archive.

    Parameters
    ----------
    eclipse
        The eclipse, as :func:`aia_94_leak_paper.eclipses.read` reads it.
    psf
        The point spread function of the leak.
    limb_darkening
        The limb darkening of the leak.
    """
    return _leak(eclipse.date, _measure(_ingress(eclipse), psf, limb_darkening))


def _leak(date: datetime.date, result: dict) -> Leak:
    """A :class:`Leak` from what :func:`_measure` gives."""
    rate = u.DN / u.s
    return Leak(
        date=date,
        time=astropy.time.Time(result["time"], scale="utc"),
        amplitude=result["amplitude"] * rate,
        limb_darkening=result["limb_darkening"],
        sunset=result["sunset"] * u.s,
        sunset_width=result["sunset_width"] * u.s,
        lost=result["lost"],
        center=result["center"] * rate,
        quiet=result["quiet"] * rate,
        rms=result["rms"] * u.DN,
    )


def history() -> list[Leak]:
    """The leak in every eclipse of :data:`aia_94_leak_paper.eclipses.dates`."""
    return [fit(date) for date in aia_94_leak_paper.eclipses.dates]


def seen(date: datetime.date) -> na.ScalarArray:
    """
    The leak of one eclipse with the whole disk up, through the point spread
    function and with its pattern across the disk, per second, on the bins of
    the archive, as the detector records it; divided by
    :attr:`aia_94_leak_paper.eclipses.Eclipse.flat`, it is in level 1.

    Parameters
    ----------
    date
        A day of :data:`aia_94_leak_paper.eclipses.dates`.
    """
    eclipse = aia_94_leak_paper.eclipses.load(date)
    leak = fit(date)
    position = eclipse.position
    r = np.sqrt(np.square(position.x) + np.square(position.y))
    mu = np.sqrt(np.clip(1 - np.square(r), 0, 1))
    disk = np.where(r < 1, 1 - leak.limb_darkening * (1 - mu), 0)
    axes = ("y", "x")
    image = psf()(disk.ndarray_aligned(axes), eclipse.radius)
    return na.ScalarArray(image, axes=axes) * _shading(eclipse) * leak.amplitude


@dataclasses.dataclass(frozen=True)
class Growth:
    """An exponential fit to the leak at disk center against time."""

    since: int
    """The first year of the eclipses fit."""

    start: u.Quantity
    """The leak at disk center at the start of :attr:`since`."""

    doubling: u.Quantity
    """The time the leak takes to double."""

    scatter: float
    """The root-mean-square scatter of the natural logarithm of the leak about the fit."""

    def __call__(self, year: np.ndarray) -> u.Quantity:
        """The fit at some decimal years."""
        return self.start * 2 ** ((year - self.since) / self.doubling.to_value(u.yr))


def growth(leaks: list[Leak], since: int = onset) -> Growth:
    """
    Fit the leak at disk center with an exponential in time.

    Parameters
    ----------
    leaks
        The leak in each eclipse, as :func:`history` gives it.
    since
        The first year to fit.
    """
    year = np.array([leak.time.decimalyear for leak in leaks])
    center = u.Quantity([leak.center for leak in leaks])
    where = year >= since
    slope, intercept = np.polyfit(year[where] - since, np.log(center[where].value), 1)
    residual = np.log(center[where].value) - (intercept + slope * (year[where] - since))
    return Growth(
        since=since,
        start=np.exp(intercept) * center.unit,
        doubling=np.log(2) / slope * u.yr,
        scatter=float(np.sqrt(np.mean(np.square(residual)))),
    )
