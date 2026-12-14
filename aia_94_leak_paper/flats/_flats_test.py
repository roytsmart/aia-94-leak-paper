import datetime
import pathlib

import astropy.table
import astropy.time
import astropy.units as u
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
    with the same value at disk center to within one and a half percent: the
    history takes it with one disk for the whole mission, and the pointing has
    moved the disk by some tens of pixels since, across the step of a few
    percent between the upper and lower quadrants at disk center.
    """
    eclipse = eclipses.load(date, images=False)
    time = eclipses.fit(date).time
    rows = history[history["WAVE_STR"] == "94_THIN"]
    (row,) = rows[(rows["T_START"] <= time) & (time < rows["T_STOP"])]
    assert row["FLAT_REC"] == eclipse.flat_record
    assert np.isclose(row["CENTER"], eclipse.flat_center, rtol=1.5e-2)


_grid = astropy.time.Time("2026-01-01T00:00:03.570", scale="utc")
"""The times of the images through the thin filter: one every 12 s from here."""

_weekly = astropy.time.Time("2026-01-02T03:00:00.000", scale="utc")
"""The times of those through the thick filter: one every week from here."""

_change_thin = astropy.time.Time("2026-04-10T17:23:30", scale="utc")
_change_thick = astropy.time.Time("2026-04-15T00:00:00", scale="utc")


def _fake_images(
    cache: pathlib.Path,
    start: astropy.time.Time,
    seconds: float,
    step: None | str = None,
    condition: str = "",
    wave_str: str = "94_THIN",
) -> list[dict]:
    """
    Level 1 as :func:`flats._build._images` gives it, with the flat field
    ``B`` before :data:`_change_thin` and ``C`` after, and ``B'`` and ``C'``
    through the thick filter about :data:`_change_thick`.
    """
    stop = start + seconds * u.s
    if "AIFWEN" in condition:
        k = np.arange(
            np.ceil((start - _weekly).to_value(u.day) / 7),
            np.floor((stop - _weekly).to_value(u.day) / 7) + 1,
        )
        times = _weekly + 7 * k * u.day
        records = np.where(times < _change_thick, "B'", "C'")
    else:
        if step is None:
            samples = np.arange(
                np.ceil((start - _grid).to_value(u.s) / 12),
                np.floor((stop - _grid).to_value(u.s) / 12) + 1,
            )
        else:
            cadence = {"1d": 86400, "1h": 3600}[step]
            offsets = np.arange(0, seconds + 1, cadence)
            samples = np.ceil(((start - _grid).to_value(u.s) + offsets) / 12)
        times = _grid + 12 * samples * u.s
        records = np.where(times < _change_thin, "B", "C")
    return [
        {"T_OBS": t, "WAVE_STR": wave_str, "FLAT_REC": r, "CRPIX1": 2048.0}
        for t, r in zip(times, records)
    ]


def _fake_history() -> astropy.table.QTable:
    """A history whose last periods are ``B`` and ``B'``."""
    result = astropy.table.QTable()
    result["WAVE_STR"] = ["94_THIN", "94_THIN", "94_THICK", "94_THICK"]
    result["FLAT_REC"] = ["A", "B", "A'", "B'"]
    result["T_START"] = astropy.time.Time(
        [
            "2026-01-01T00:00:00.000",
            "2026-02-01T12:00:09.570",
            "2026-01-02T00:00:00.000",
            "2026-02-03T15:00:00.000",
        ],
        precision=3,
    )
    result["T_STOP"] = astropy.time.Time(
        [
            "2026-02-01T12:00:09.570",
            "2026-03-01T00:00:03.570",
            "2026-02-03T15:00:00.000",
            "2026-02-27T03:00:00.000",
        ],
        precision=3,
    )
    result["CENTER"] = [1.0, 1.01, 0.99, 1.02]
    result.meta.update({"CRPIX1": 2061.0, "CRPIX2": 2036.4, "R_SUN": 1600.1})
    result.meta["UNTIL"] = "2026-03-01T00:00:03.570"
    return result


@pytest.fixture
def fake_jsoc(monkeypatch: pytest.MonkeyPatch) -> None:
    """Level 1 from :func:`_fake_images`, and the value of each flat field at disk center from its name."""
    monkeypatch.setattr(flats._build, "_images", _fake_images)
    monkeypatch.setattr(aia_94_leak_paper._jsoc, "flat", lambda record, path: record)
    centers = {"C": 1.03, "C'": 1.04}
    monkeypatch.setattr(flats._build, "_center", lambda flat, image: centers[flat])


@pytest.mark.usefixtures("fake_jsoc")
def test_extend(tmp_path: pathlib.Path) -> None:
    """
    The last period of each filter is carried on to the next flat field,
    which starts halfway between the images on either side of the change,
    and the earlier periods, their values at disk center, and the disk they
    are taken with stay as they were.
    """
    history = _fake_history()
    until = astropy.time.Time("2026-05-01T00:00:00", scale="utc")
    result = flats.extend(history, tmp_path / "flats", tmp_path / "queries", until)
    assert list(result["FLAT_REC"]) == ["A", "B", "C", "A'", "B'", "C'"]
    for name in ("T_START", "CENTER"):
        assert np.all(result[name][[0, 1, 3, 4]] == history[name])
    assert np.all(result["T_STOP"][[0, 3]] == history["T_STOP"][[0, 2]])
    thin, thick = (
        result[result["WAVE_STR"] == "94_THIN"],
        result[result["WAVE_STR"] == "94_THICK"],
    )
    assert thin["T_START"][2] == astropy.time.Time("2026-04-10T17:23:33.570")
    assert thick["T_START"][2] == astropy.time.Time("2026-04-13T15:00:00.000")
    for rows in (thin, thick):
        assert np.all(rows["T_STOP"][:-1] == rows["T_START"][1:])
        assert rows["T_STOP"][-1] <= until
    assert list(result["CENTER"][[2, 5]]) == [1.03, 1.04]
    for name in ("CRPIX1", "CRPIX2", "R_SUN"):
        assert result.meta[name] == history.meta[name]
    assert result.meta["UNTIL"] == until.isot


@pytest.mark.usefixtures("fake_jsoc")
def test_extend_nothing_new(tmp_path: pathlib.Path) -> None:
    """Before a new flat field, the history only looks further."""
    history = _fake_history()
    until = astropy.time.Time("2026-03-20T00:00:00", scale="utc")
    result = flats.extend(history, tmp_path / "flats", tmp_path / "queries", until)
    assert list(result["FLAT_REC"]) == list(history["FLAT_REC"])
    for name in ("T_START", "CENTER"):
        assert np.all(result[name] == history[name])
