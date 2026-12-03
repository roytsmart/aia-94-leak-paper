import datetime
import pathlib

import astropy.table
import astropy.units as u
import numpy as np
import pytest

import aia_94_leak_paper
from aia_94_leak_paper.correction._table import _wing

correction = aia_94_leak_paper.correction
eclipses = aia_94_leak_paper.eclipses


@pytest.fixture(scope="module")
def table() -> astropy.table.QTable:
    return correction.table()


def test_wing_keeps_the_light() -> None:
    """The wing spreads the light of the disk out without losing or making any."""
    limb_darkening = 0.5
    r = np.linspace(0, 10, 10001)
    wing = _wing(r, limb_darkening, sigma=1)
    disk = (1 - limb_darkening) / 2 + limb_darkening / 3
    assert np.isclose(np.trapezoid(wing * r, r), disk, rtol=1e-4)


@pytest.mark.parametrize("date", eclipses.dates, ids=str)
def test_seen(table: astropy.table.QTable, date: datetime.date) -> None:
    """
    At each eclipse, the table gives the leak the eclipse model sees, in
    level 1, to within half a percent of its value at disk center, though
    the model computes the wing on images averaged down.
    """
    eclipse = eclipses.load(date)
    axes = ("y", "x")
    position = eclipse.position
    r = np.sqrt(np.square(position.x) + np.square(position.y)).ndarray_aligned(axes)
    expected = (eclipses.seen(date) / eclipse.flat_center).ndarray_aligned(axes)
    result = correction.leak(table, eclipses.fit(date).time, r)
    center = np.median(expected[r < 0.1])
    assert np.max(np.abs(result - expected)) < 0.005 * center


@pytest.mark.parametrize("wave_str", ["94_THIN", "94_THICK"])
def test_continuous(table: astropy.table.QTable, wave_str: str) -> None:
    """Each epoch starts where the last one stopped, with the leak it reached."""
    rows = table[table["WAVE_STR"] == wave_str]
    before, after = rows[:-1], rows[1:]
    assert np.all(before["T_STOP"] == after["T_START"])
    span = (before["T_STOP"] - before["T_START"]).to(u.day)
    reached = before["LEAK"] * (1 + (before["LEAK_P1"] * span).to_value(u.one))
    assert np.allclose(reached, after["LEAK"], rtol=1e-5)


def test_thick(table: astropy.table.QTable) -> None:
    """Through the thick filter the leak is that through the thin one, times what it passes."""
    thin = table[table["WAVE_STR"] == "94_THIN"]
    thick = table[table["WAVE_STR"] == "94_THICK"]
    fraction = aia_94_leak_paper.filters.attenuation("eclipses").leak
    assert np.allclose(thick["LEAK"], fraction * thin["LEAK"], rtol=1e-5)
    assert np.all(thick["LEAK_ERR"] > 0 * u.DN / u.s)


def test_write(table: astropy.table.QTable, tmp_path: pathlib.Path) -> None:
    """The file keeps every number and unit of the table."""
    result = correction.read(correction.write(tmp_path))
    assert result.colnames == table.colnames
    for name in table.colnames:
        assert np.all(result[name] == table[name])


def test_outside(table: astropy.table.QTable) -> None:
    """No row holds a time before the first epoch."""
    with pytest.raises(ValueError, match="not one"):
        correction.leak(table, correction.start - 1 * u.day, np.zeros(1))
