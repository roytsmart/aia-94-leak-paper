import copy
import pathlib

import astropy.table
import astropy.time
import astropy.units as u
import numpy as np
import pytest

import aia_94_leak_paper

correction = aia_94_leak_paper.correction
eclipses = aia_94_leak_paper.eclipses

_table = correction._table


@pytest.fixture(scope="module")
def flats() -> astropy.table.QTable:
    return aia_94_leak_paper.flats.load()


@pytest.fixture(scope="module")
def table() -> astropy.table.QTable:
    return correction.table()


@pytest.fixture(scope="module")
def early(
    flats: astropy.table.QTable, tmp_path_factory: pytest.TempPathFactory
) -> astropy.table.QTable:
    """A table of all but the last two eclipses, as read from its file."""
    result = _table._rows(_table._state(eclipses.dates[:-2]), flats, 3)
    path = tmp_path_factory.mktemp("early") / "early.ecsv"
    result.write(path, format="ascii.ecsv")
    return correction.read(path)


@pytest.fixture(scope="module")
def later(
    early: astropy.table.QTable, flats: astropy.table.QTable
) -> astropy.table.QTable:
    """That table carried on to the last two eclipses."""
    return correction.update(
        early, flats, [eclipses.load(d) for d in eclipses.dates[-2:]]
    )


def test_state(table: astropy.table.QTable, flats: astropy.table.QTable) -> None:
    """The table is made again from what it keeps, number for number."""
    again = _table._rows(table.meta["state"], flats, correction.version)
    assert not np.any(correction._update._changed(table, again))


def test_write_keeps_state(table: astropy.table.QTable, tmp_path: pathlib.Path) -> None:
    """The file keeps what the table was made from, number for number."""
    result = correction.read(correction.write(tmp_path))
    assert result.meta["state"] == table.meta["state"]


def test_update(
    early: astropy.table.QTable,
    later: astropy.table.QTable,
    table: astropy.table.QTable,
) -> None:
    """
    The new eclipses are measured as the article measures them, the rows
    before the last eclipse of the earlier table are as they were, and up to
    the last new eclipse the leak is that of the table of every eclipse; its
    uncertainty, and the extrapolation after the last, rest on the
    exponential of the earlier table.
    """
    assert np.all(later["VER_NUM"] == 4)
    full = {e["date"]: e for e in table.meta["state"]["eclipses"]}
    added = later.meta["state"]["eclipses"][len(early.meta["state"]["eclipses"]) :]
    assert [e["date"] for e in added] == [d.isoformat() for d in eclipses.dates[-2:]]
    for e in added:
        expected = full[e["date"]]
        assert (e["time"], e["flat"]) == (expected["time"], expected["flat"])
        # the fits of the full table may be restored from a cache made on
        # another machine, so the last digits can differ; the tolerance is
        # that of `test_published`
        for name in ("leak", "limb", "center", "sunset", "rms"):
            assert e[name] == pytest.approx(expected[name], rel=1e-4)

    cut = astropy.time.Time(early.meta["state"]["eclipses"][-1]["time"])
    changed = correction._update._changed(early, later)
    assert not np.any(changed[early["T_STOP"] <= cut])
    assert np.any(changed)

    last = astropy.time.Time(table.meta["state"]["eclipses"][-1]["time"])
    assert later["T_STOP"][-1] == table["T_STOP"][-1]
    before = later["T_START"] < last
    assert np.all(later["T_START"][before] == table["T_START"][before])
    assert np.allclose(later["LEAK"][before], table["LEAK"][before], rtol=1e-4)


def test_report(
    early: astropy.table.QTable,
    later: astropy.table.QTable,
    flats: astropy.table.QTable,
) -> None:
    """The report names the new eclipses and the version it follows."""
    text = correction.report(early, later, flats, flats)
    assert "# Leak table version 4, from version 3" in text
    for date in eclipses.dates[-2:]:
        assert f"| {date}" in text
    assert "rows of version 3 are unchanged" in text


def test_report_warns(
    early: astropy.table.QTable,
    later: astropy.table.QTable,
    flats: astropy.table.QTable,
) -> None:
    """An eclipse far from the exponential, or fit badly, is pointed out."""
    odd = copy.deepcopy(later)
    e = odd.meta["state"]["eclipses"][-1]
    e["center"] *= 2
    e["rms"] *= 3
    text = correction.report(early, odd, flats, flats)
    assert "from the exponential" in text
    assert f"{e['date']}: RMS" in text


def test_report_warns_of_short_window_and_nan(
    early: astropy.table.QTable,
    later: astropy.table.QTable,
    flats: astropy.table.QTable,
) -> None:
    """A short window, and a number that is not finite, are pointed out."""
    odd = copy.deepcopy(later)
    first, last = odd.meta["state"]["eclipses"][-2:]
    first["sunset"] = eclipses.gone.to_value(u.s) + 21
    last["center"] = float("nan")
    text = correction.report(early, odd, flats, flats)
    assert f"{first['date']}: window 5.0 s long" in text
    assert f"{last['date']}: a number is not finite" in text


def test_refuses_without_state(flats: astropy.table.QTable) -> None:
    """A table that does not keep what it was made from cannot be carried on."""
    with pytest.raises(ValueError, match="cannot be carried on"):
        correction.update(correction.published(), flats, [])


def test_refuses_other_revision(
    early: astropy.table.QTable, flats: astropy.table.QTable
) -> None:
    """Eclipses are not added with another revision of the model."""
    other = copy.deepcopy(early)
    other.meta["state"]["revision"] += 1
    with pytest.raises(ValueError, match="revision"):
        correction.update(other, flats, [])


def test_refuses_earlier_eclipse(
    early: astropy.table.QTable, flats: astropy.table.QTable
) -> None:
    """An eclipse not after the last of the table is refused."""
    with pytest.raises(ValueError, match="not after"):
        correction.update(early, flats, [eclipses.load(eclipses.dates[-3])])


def test_refuses_other_flats(
    early: astropy.table.QTable, flats: astropy.table.QTable
) -> None:
    """A history of the flat fields the table was not made with is refused."""
    other = flats.copy()
    other["CENTER"] = other["CENTER"] * 1.01
    with pytest.raises(ValueError, match="rows before"):
        correction.update(early, other, [])


def test_nothing_new(early: astropy.table.QTable, flats: astropy.table.QTable) -> None:
    """With nothing new, only the version changes."""
    result = correction.update(early, flats, [])
    assert not np.any(correction._update._changed(early, result))
    assert result["LEAK"].unit == u.DN / u.s
