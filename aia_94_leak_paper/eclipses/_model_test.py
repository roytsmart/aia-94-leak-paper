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


def test_refuses_short_window(monkeypatch):
    """An eclipse whose disk sets too soon after the EUV is gone is refused by name."""
    from aia_94_leak_paper.eclipses import _model

    date = min(eclipses.dates, key=lambda d: eclipses.fit(d).sunset)
    monkeypatch.setattr(_model, "gone", eclipses.fit(date).sunset - 18 * u.s)
    with pytest.raises(ValueError, match=f"{date}: the visible disk is half set"):
        _model._ingress(eclipses.load(date))


def test_leaves_out_blank_samples():
    """A sample of the window that is not a number is left out of the fit."""
    from aia_94_leak_paper.eclipses import _model

    date = eclipses.dates[-1]
    ingress = _model._ingress(eclipses.load(date))
    data = ingress.data.copy()
    data[tuple(np.argwhere(ingress.use)[0])] = np.nan
    blank = dataclasses.replace(ingress, data=data)
    psf, expected = eclipses.psf(), eclipses.fit(date)
    result = _model._measure(blank, psf, expected.limb_darkening)
    assert np.isclose(result["center"], expected.center.value, rtol=1e-3)
    assert np.isfinite(result["rms"])
