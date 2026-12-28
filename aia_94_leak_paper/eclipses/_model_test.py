import dataclasses

import astropy.units as u
import numpy as np
import pytest

import aia_94_leak_paper

eclipses = aia_94_leak_paper.eclipses


def test_psf_keeps_the_light():
    """Light near the middle of the frame is spread out, not lost or made."""
    images = np.zeros((2, 256, 256))
    images[:, 120:136, 120:136] = 1
    psf = eclipses.PSF(eta=0.5, sigma=0.2)
    result = psf(images, radius=100)
    assert result.shape == images.shape
    assert np.allclose(result.sum(axis=(-2, -1)), images.sum(axis=(-2, -1)), rtol=1e-3)


@pytest.mark.parametrize("date", eclipses.dates, ids=str)
def test_fit(date):
    result = eclipses.fit(date)
    assert result.date == date
    assert 0 * u.DN / u.s < result.center < result.quiet
    assert 40 * u.s < result.sunset < 130 * u.s
    assert abs(result.euv) < 0.05
    assert 0 < result.lost < 0.15


def test_setting_follows_the_frames():
    """The setting is timed in each eclipse, and differs among them by many seconds."""
    sunsets = u.Quantity([leak.sunset for leak in eclipses.history()])
    assert np.ptp(sunsets) > 10 * u.s


def test_growth():
    result = eclipses.growth(eclipses.history())
    assert 2 * u.yr < result.doubling < 5 * u.yr
    assert result.scatter < 0.1


def test_measure():
    """An eclipse read from its file is measured as the archive's is fit."""
    date = eclipses.dates[-1]
    path = eclipses.archive() / f"aia94_eclipse_{date:%Y%m%d}.fits"
    expected = eclipses.fit(date)
    result = eclipses.measure(
        eclipses.read(path), eclipses.psf(), expected.limb_darkening
    )
    assert (result.date, result.time) == (expected.date, expected.time)
    # the fit may be restored from a cache made on another machine, so the
    # last digits can differ; the tolerance is that of `test_published`
    for field in dataclasses.fields(result):
        if field.name not in ("date", "time"):
            a, b = getattr(result, field.name), getattr(expected, field.name)
            assert u.allclose(a, b, rtol=1e-4), field.name
