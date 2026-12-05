import datetime

import astropy.table
import astropy.time
import numpy as np
import pytest

import aia_94_leak_paper

flats = aia_94_leak_paper.flats
eclipses = aia_94_leak_paper.eclipses


@pytest.fixture(scope="module")
def history() -> astropy.table.QTable:
    return flats.load()


@pytest.mark.parametrize("wave_str", ["94_THIN", "94_THICK"])
def test_contiguous(history: astropy.table.QTable, wave_str: str) -> None:
    """Each period starts where the last one stopped, with another flat field."""
    rows = history[history["WAVE_STR"] == wave_str]
    assert len(rows) > 1
    assert np.all(rows["T_START"][:-1] < rows["T_STOP"][:-1])
    assert np.all(rows["T_STOP"][:-1] == rows["T_START"][1:])
    assert np.all(rows["FLAT_REC"][:-1] != rows["FLAT_REC"][1:])
    assert np.all((0.8 < rows["CENTER"]) & (rows["CENTER"] < 1.2))


def test_between_hourly_images(history: astropy.table.QTable) -> None:
    """
    A change is found among the images that lie between two hourly ones: on
    the evening of 2022-02-03 the only image an hour is at 18:00, though
    images until 23:59:48 still name the old flat field.
    """
    rows = history[history["WAVE_STR"] == "94_THIN"]
    (row,) = rows[rows["FLAT_REC"] == "aia.flatfield[:#668]"]
    assert row["T_START"] == astropy.time.Time("2022-02-03T23:59:54.570")


@pytest.mark.parametrize("date", eclipses.dates, ids=str)
def test_eclipses(history: astropy.table.QTable, date: datetime.date) -> None:
    """
    At each eclipse, the flat field of the thin filter is that of its images,
    with the same value at disk center to within a percent: the history takes
    it with one disk for the whole mission, and the pointing has moved the
    disk by some tens of pixels since.
    """
    eclipse = eclipses.load(date, images=False)
    time = eclipses.fit(date).time
    rows = history[history["WAVE_STR"] == "94_THIN"]
    (row,) = rows[(rows["T_START"] <= time) & (time < rows["T_STOP"])]
    assert row["FLAT_REC"] == eclipse.flat_record
    assert np.isclose(row["CENTER"], eclipse.flat_center, rtol=1e-2)
