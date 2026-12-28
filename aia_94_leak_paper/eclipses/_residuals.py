"""
The fit of :mod:`._model` against the frames it is made to.

It is kept apart from the model, whose cached fits are keyed on a digest of
its module.
"""

import dataclasses
import datetime
import functools

import astropy.units as u
import named_arrays as na
import numpy as np

import aia_94_leak_paper

from ._model import _disk, _ingress, _model, _shading, fit, onset, psf, window

__all__ = [
    "PatternLeft",
    "Residuals",
    "before_setting",
    "pattern_left",
    "residuals",
]

before_setting: u.Quantity = 10 * u.s
"""How long before the visible disk sets in a bin the plateau of that bin ends."""

_gradient = 0.9
"""How far from the center of the disk the plateau is fit with a plane, in solar radii."""


def _plane(
    values: na.ScalarArray, position: na.Cartesian2dVectorArray
) -> tuple[float, float]:
    """
    The gradient along ``x`` and ``y``, per solar radius, of a plane fit to the
    finite values of an image within :data:`_gradient` of the center of the disk.
    """
    axes = ("y", "x")
    z = values.ndarray_aligned(axes)
    shape = values.shape
    x, y = (
        c.broadcast_to(shape).ndarray_aligned(axes) for c in (position.x, position.y)
    )
    where = np.isfinite(z) & (np.hypot(x, y) < _gradient)
    design = np.stack([np.ones(where.sum()), x[where], y[where]], axis=-1)
    (_, gx, gy), *_ = np.linalg.lstsq(design, z[where], rcond=None)
    return float(gx), float(gy)


@dataclasses.dataclass(frozen=True)
class Residuals:
    """
    The 94 Å frames of one ingress against the fit to them, on the clock of
    the EUV edge of each bin, per second, in the units of
    :class:`aia_94_leak_paper.eclipses.Leak`.
    """

    date: datetime.date
    """The day of the eclipse."""

    s: na.ScalarArray
    """The time of each frame after the EUV edge of each bin."""

    data: na.ScalarArray
    """The frames, less the dark."""

    model: na.ScalarArray
    """The fit to the frames."""

    use: na.ScalarArray
    """The samples the fit is made to."""

    clear: na.ScalarArray
    """
    The samples from when the window of the fit opens, without the bright
    cores of active regions.
    """

    position: na.Cartesian2dVectorArray
    """The center of each bin, in solar radii from the center of the disk."""

    setting: u.Quantity
    """How long after the EUV edge of a bin the visible disk is half set there."""

    span: tuple[u.Quantity, u.Quantity]
    """When the window the fit is made in opens and closes, after the EUV edge of a bin."""

    @property
    def r(self) -> na.ScalarArray:
        """The distance of each bin from the center of the disk, in solar radii."""
        return np.sqrt(np.square(self.position.x) + np.square(self.position.y))

    @property
    def residual(self) -> na.ScalarArray:
        """The frames less the fit."""
        return self.data - self.model

    @property
    def plateau(self) -> na.ScalarArray:
        """
        The mean residual of each bin on the disk over its plateau, from when
        its EUV is gone until :data:`before_setting` before the visible disk
        sets there, and NaN in the bins with no frame there. Beyond the bins
        the fit is made to, it is what the shape of the leak with the whole
        Sun up leaves of the frames.
        """
        where = self.clear & (self.r < 1) & (self.s < self.setting - before_setting)
        count = np.sum(where, axis="time")
        total = np.sum(np.where(where, self.residual, 0), axis="time")
        return np.where(count > 0, total / np.maximum(count, 1), np.nan)

    @property
    def gradient(self) -> na.Cartesian2dVectorArray:
        """
        The gradient of a plane fit to :attr:`plateau` within
        :data:`_gradient` of the center of the disk, per solar radius.
        """
        plateau = self.plateau
        unit = plateau.unit
        gx, gy = _plane(plateau.to_value(unit), self.position)
        return na.Cartesian2dVectorArray(x=gx * unit, y=gy * unit)


def residuals(date: datetime.date) -> Residuals:
    """
    The frames of the ingress of one eclipse against the fit of
    :func:`aia_94_leak_paper.eclipses.fit`.

    Parameters
    ----------
    date
        A day of :data:`aia_94_leak_paper.eclipses.dates`.
    """
    eclipse = aia_94_leak_paper.eclipses.load(date)
    ingress = _ingress(eclipse)
    leak = fit(date)
    exposure = ingress.exposure.to(u.s)
    q = np.array(
        [
            (leak.amplitude * exposure).to_value(u.DN),
            leak.limb_darkening,
            leak.sunset.to_value(u.s),
            leak.sunset_width.to_value(u.s),
            leak.euv,
        ]
    )
    # the EUV left is a share of the image before the edge less the leak in it
    whole = psf()(_disk(ingress, leak.limb_darkening), ingress.radius)
    model = _model(q, ingress, psf()) - leak.euv * q[0] * ingress.shading * whole
    axes = ("time", "y", "x")
    return Residuals(
        date=date,
        s=na.ScalarArray(ingress.s * u.s, axes=axes),
        data=na.ScalarArray(ingress.data * u.DN / exposure, axes=axes),
        model=na.ScalarArray(model * u.DN / exposure, axes=axes),
        use=na.ScalarArray(ingress.use, axes=axes),
        clear=na.ScalarArray(
            (ingress.s >= ingress.opens) & ~ingress.core,
            axes=axes,
        ),
        position=eclipse.position,
        setting=leak.sunset,
        span=(ingress.opens * u.s, leak.sunset - window[1]),
    )


@dataclasses.dataclass(frozen=True)
class PatternLeft:
    """
    How much of the pattern of the leak across the disk, measured with the
    whole Sun up (:func:`aia_94_leak_paper.thick_filter.shading`), the fits to
    the eclipses leave on their plateaus: gradients along the ``x`` axis of the
    detector, which the pattern mostly lies along, per solar radius, relative to
    the leak at disk center.
    """

    pattern: float
    """The gradient of the pattern itself."""

    left: np.ndarray
    """The gradient left in each eclipse since :data:`aia_94_leak_paper.eclipses.onset`."""

    @property
    def mean(self) -> float:
        """The mean of :attr:`left`, zero if the pattern held in every eclipse."""
        return float(np.mean(self.left))

    @property
    def scatter(self) -> float:
        """The standard deviation of :attr:`left` among the eclipses."""
        return float(np.std(self.left, ddof=1))


@functools.cache
def pattern_left() -> PatternLeft:
    """What the fits to the eclipses leave of the pattern of the leak."""
    eclipses = aia_94_leak_paper.eclipses
    last = eclipses.load(eclipses.dates[-1], images=False)
    pattern, _ = _plane(_shading(last), last.position)
    left = [
        float((residuals(date).gradient.x / fit(date).center).to_value(u.one))
        for date in eclipses.dates
        if date.year >= onset
    ]
    return PatternLeft(pattern=pattern, left=np.array(left))
