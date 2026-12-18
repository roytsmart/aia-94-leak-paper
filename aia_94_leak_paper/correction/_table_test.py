import datetime
import pathlib

import astropy.table
import astropy.time
import astropy.units as u
import numpy as np
import pytest

import aia_94_leak_paper

correction = aia_94_leak_paper.correction
eclipses = aia_94_leak_paper.eclipses


@pytest.fixture(scope="module")
def table() -> astropy.table.QTable:
    return correction.table()


def _uniform(limb_darkening: float, eta: float) -> astropy.table.QTable:
    """A table of one row of unit leak, from :data:`correction.start` for a day."""
    result = astropy.table.QTable()
    result["T_START"] = astropy.time.Time([correction.start])
    result["T_STOP"] = astropy.time.Time([correction.start + 1 * u.day])
    result["VER_NUM"] = [1]
    result["WAVE_STR"] = ["94_THIN"]
    result["LEAK"] = [1] * u.DN / u.s
    result["LEAK_P1"] = [0] / u.day
    result["LIMB"] = [limb_darkening]
    result["PSF_ETA"] = [eta]
    result["PSF_SIG"] = [1] * u.R_sun
    return result


def test_wing_keeps_the_light() -> None:
    """The wing spreads the light of the disk out without losing or making any."""
    limb_darkening = 0.5
    r = np.linspace(0, 10, 10001)
    wing = correction.leak(_uniform(limb_darkening, eta=1), correction.start, r)
    disk = (1 - limb_darkening) / 2 + limb_darkening / 3
    assert np.isclose(np.trapezoid(wing.to_value(u.DN / u.s) * r, r), disk, rtol=1e-4)


@pytest.mark.parametrize("date", eclipses.dates, ids=str)
def test_seen(table: astropy.table.QTable, date: datetime.date) -> None:
    """
    At each eclipse, the table names the flat field of its images and gives
    the leak the eclipse model sees, without its pattern across the disk and
    in level 1 at disk center, to within half a percent of its value there,
    though the model computes the wing on images averaged down.
    """
    eclipse = eclipses.load(date, images=False)
    time = eclipses.fit(date).time
    rows = table[table["WAVE_STR"] == "94_THIN"]
    (row,) = rows[(rows["T_START"] <= time) & (time < rows["T_STOP"])]
    assert row["FLAT_REC"] == eclipse.flat_record
    axes = ("y", "x")
    position = eclipse.position
    r = np.sqrt(np.square(position.x) + np.square(position.y)).ndarray_aligned(axes)
    shading = aia_94_leak_paper.thick_filter.shading(
        position, eclipse.center, eclipse.radius
    )
    expected = eclipses.seen(date) / shading / eclipse.flat_center
    expected = expected.ndarray_aligned(axes)
    result = correction.leak(table, time, r)
    center = np.median(expected[r < 0.1])
    assert np.max(np.abs(result - expected)) < 0.005 * center


@pytest.mark.parametrize("wave_str", correction.wave_strs)
def test_continuous(table: astropy.table.QTable, wave_str: str) -> None:
    """
    Each row starts where the last one stopped, with the leak it reached in
    the units of the detector, which in level 1 steps by the ratio of the
    flat fields at disk center where they change.
    """
    rows = table[table["WAVE_STR"] == wave_str]
    flats = aia_94_leak_paper.flats.load()
    flats = flats[flats["WAVE_STR"] == wave_str]

    def center(time: astropy.time.Time) -> float:
        j = np.flatnonzero(flats["T_START"] <= time)
        return float(flats["CENTER"][j[-1] if j.size else 0])

    before, after = rows[:-1], rows[1:]
    assert np.all(before["T_STOP"] == after["T_START"])
    span = (before["T_STOP"] - before["T_START"]).to(u.day)
    reached = before["LEAK"] * (1 + (before["LEAK_P1"] * span).to_value(u.one))
    ratio = [center(a) / center(b) for a, b in zip(before["T_START"], after["T_START"])]
    # the leak of both rows and the rate of the first are each rounded
    rounding = 10.0 ** (1 - aia_94_leak_paper.correction._table._digits) / 2
    assert np.allclose(
        reached * ratio, after["LEAK"], rtol=3 * rounding, atol=1e-9 * u.DN / u.s
    )
    changed = before["FLAT_REC"] != after["FLAT_REC"]
    assert np.any(changed)
    assert np.all(np.array(ratio)[~changed] == 1)


def test_thick(table: astropy.table.QTable) -> None:
    """
    Through the thick filter the leak is that through the thin one, times
    the flat field of the thin filter and divided by that of the thick, times
    what the thick filter passes, which is not negative.
    """
    flats = aia_94_leak_paper.flats.load()
    centers = {(f["WAVE_STR"], f["FLAT_REC"]): f["CENTER"] for f in flats}

    def smooth(time: astropy.time.Time, wave_str: str) -> u.Quantity:
        rows = table[table["WAVE_STR"] == wave_str]
        (row,) = rows[(rows["T_START"] <= time) & (time < rows["T_STOP"])]
        days = (time - row["T_START"]).to(u.day)
        level_1 = row["LEAK"] * (1 + (row["LEAK_P1"] * days).to_value(u.one))
        return level_1 * centers[wave_str, row["FLAT_REC"]]

    fraction = max(aia_94_leak_paper.filters.attenuation("noise").leak, 0)
    for time in table[table["WAVE_STR"] == "94_THICK"]["T_START"]:
        thick, thin = smooth(time, "94_THICK"), smooth(time, "94_THIN")
        assert np.isclose(thick, fraction * thin, rtol=1e-4)
    thick = table[table["WAVE_STR"] == "94_THICK"]
    assert np.all(thick["LEAK"] >= 0 * u.DN / u.s)
    # its uncertainty is mostly that of what the thick filter passes
    least = aia_94_leak_paper.filters.uncertainty("noise") / fraction
    assert np.all(thick["LEAK_ERR"] >= 0.999 * least * thick["LEAK"])


def test_write(table: astropy.table.QTable, tmp_path: pathlib.Path) -> None:
    """The file keeps every number and unit of the table."""
    result = correction.read(correction.write(tmp_path))
    assert result.colnames == table.colnames
    for name in table.colnames:
        assert np.all(result[name] == table[name])


def test_units() -> None:
    """Distances may be given as quantities, but only in units of length."""
    uniform = _uniform(limb_darkening=0.5, eta=0.5)
    r = np.array([0.0, 0.5, 1.5])
    expected = correction.leak(uniform, correction.start, r)
    result = correction.leak(uniform, correction.start, r * u.R_sun)
    assert np.all(result == expected)
    with pytest.raises(u.UnitConversionError):
        correction.leak(uniform, correction.start, 480 * u.arcsec)


def test_nan() -> None:
    """A distance of NaN gives NaN, and leaves the others alone."""
    uniform = _uniform(limb_darkening=0.5, eta=0.5)
    result = correction.leak(uniform, correction.start, np.array([0.5, np.nan]))
    expected = correction.leak(uniform, correction.start, np.array([0.5]))
    assert result[0] == expected[0]
    assert np.isnan(result[1])
    assert np.all(np.isnan(correction.leak(uniform, correction.start, [np.nan])))


def test_far() -> None:
    """
    Far beyond the limb the leak is zero, and the wing is not computed out
    to there.
    """
    uniform = _uniform(limb_darkening=0.5, eta=0.5)
    result = correction.leak(uniform, correction.start, np.array([0.5, 1e9]))
    expected = correction.leak(uniform, correction.start, np.array([0.5]))
    assert result[0] == expected[0]
    assert result[1] == 0


def test_flat_record(table: astropy.table.QTable) -> None:
    """An image divided by another flat field than the row's is refused."""
    row = table[table["WAVE_STR"] == "94_THIN"][-1]
    time, r = row["T_START"], np.array([0.0, 0.5])
    expected = correction.leak(table, time, r)
    result = correction.leak(table, time, r, flat_record=row["FLAT_REC"])
    assert np.all(result == expected)
    with pytest.raises(ValueError, match="needs a new version"):
        correction.leak(table, time, r, flat_record="aia.flatfield[:#1]")


def test_errors(table: astropy.table.QTable) -> None:
    """Times outside the table, several times, and unknown filters are refused."""
    r = np.zeros(1)
    with pytest.raises(ValueError, match="not one"):
        correction.leak(table, correction.start - 1 * u.day, r)
    with pytest.raises(ValueError, match="single time"):
        correction.leak(table, table["T_START"][:2], r)
    with pytest.raises(ValueError, match="94_THIN"):
        correction.leak(table, correction.start, r, wave_str="94_thin")


@pytest.mark.xfail(
    reason="leak-table-v2 was made with an earlier model of the eclipses; "
    "leak-table-v3 will carry the changes since",
    raises=AssertionError,
    strict=True,
)
def test_published(table: astropy.table.QTable) -> None:
    """
    The table is the one published as its version, so a change to its
    numbers needs a new version and a new release.
    """
    result = correction.published()
    assert result.colnames == table.colnames
    for name in table.colnames:
        if isinstance(table[name], astropy.time.Time):
            assert np.all(result[name] == table[name])
        elif table[name].dtype.kind == "f":
            assert np.allclose(result[name], table[name], rtol=1e-4, atol=0)
        else:
            assert np.all(result[name] == table[name])
