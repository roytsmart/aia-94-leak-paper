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
    assert 0 * u.DN / u.s < result.glow < result.center < result.quiet
    assert 40 * u.s < result.sunset < 130 * u.s


def test_growth():
    result = eclipses.growth(eclipses.history())
    assert 2 * u.yr < result.doubling < 5 * u.yr
    assert result.scatter < 0.1


def test_measure():
    """An eclipse read from its file is measured as the archive's is fit."""
    date = eclipses.dates[-1]
    path = eclipses.archive() / f"aia94_eclipse_{date:%Y%m%d}.fits"
    result = eclipses.measure(eclipses.read(path), eclipses.psf())
    assert result == eclipses.fit(date)


def test_measure_before_onset():
    """Before the onset the setting cannot be fit, so no eclipse is measured."""
    with pytest.raises(ValueError, match="setting"):
        eclipses.measure(eclipses.load(eclipses.dates[0]), eclipses.psf())
