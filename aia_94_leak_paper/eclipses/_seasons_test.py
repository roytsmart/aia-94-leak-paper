import collections.abc
import datetime
import pathlib

import numpy as np
import pytest

import aia_94_leak_paper

eclipses = aia_94_leak_paper.eclipses

# minutes eclipsed each day, by eclipses.eclipsed from JSOC, from the first day
# given; every other day of 2026 has no eclipse
_measured = {
    datetime.date(2026, 1, 1): (
        "0 0 0 0 0 21 34 42 49 54 58 62 65 67 70 70 72 73 73 73 72 71 69 68 66 "
        "63 59 55 50 44 35 24 0 0 0"
    ),
    datetime.date(2026, 6, 28): (
        "0 0 0 0 0 0 0 16 31 39 47 51 57 59 63 65 67 69 71 72 72 72 72 72 72 70 "
        "69 67 65 61 59 55 50 45 37 28 11 0 0 0"
    ),
}


def _minutes(
    gaps: tuple[datetime.date, ...] = (),
) -> dict[datetime.date, None | float]:
    """The minutes measured each day, with :obj:`None` on the days of ``gaps``."""
    result = {}
    for first, minutes in _measured.items():
        for k, m in enumerate(minutes.split()):
            result[first + datetime.timedelta(days=k)] = float(m)
    return result | dict.fromkeys(gaps)


def _eclipsed(
    minutes: dict[datetime.date, None | float],
) -> collections.abc.Callable[[datetime.date], None | float]:
    """:func:`eclipses.eclipsed` on the days measured, and no eclipse on the others."""

    def eclipsed(date: datetime.date) -> None | float:
        if date.year != 2026:
            raise ValueError(f"{date} was not measured")
        return minutes.get(date, 0.0)

    return eclipsed


_january = datetime.date(2026, 1, 19)
_july = datetime.date(2026, 7, 19)


@pytest.mark.parametrize(
    "until, expected",
    [
        # both seasons over
        (datetime.date(2026, 9, 1), [_january, _july]),
        # the second just over: the day after its last has been looked at
        (datetime.date(2026, 8, 5), [_january, _july]),
        # the second not yet over: the day after its last has not
        (datetime.date(2026, 8, 4), [_january]),
        # the first not yet over
        (datetime.date(2026, 1, 25), []),
    ],
)
def test_seasons(until: datetime.date, expected: list[datetime.date]) -> None:
    """
    From July 2025, the season of January 2026 is found, its middle halfway
    between its first day (January 6) and its last (February 1), which is
    the day the article measures. Then that of July 2026 is found, its middle
    halfway between July 5 and August 3, July 19, four days after the day
    the article measures, 2026-07-15. The search stops at a season not over
    before ``until``.
    """
    minutes = _minutes()

    def eclipsed(date: datetime.date) -> None | float:
        if date.year == 2025:
            return 0.0
        return _eclipsed(minutes)(date)

    assert eclipses.seasons(datetime.date(2025, 7, 23), until, eclipsed) == expected


def test_seasons_gaps() -> None:
    """A day without enough images to tell is passed over, even at an edge."""
    gaps = (datetime.date(2026, 7, 4), datetime.date(2026, 7, 12))
    result = eclipses.seasons(
        _january, datetime.date(2026, 9, 1), _eclipsed(_minutes(gaps))
    )
    assert result == [_july]


def test_seasons_gap_in_the_middle() -> None:
    """
    A middle day without enough images to measure gives way to the nearest
    day with them, the earlier of two as near.
    """
    result = eclipses.seasons(
        _january, datetime.date(2026, 9, 1), _eclipsed(_minutes((_july,)))
    )
    assert result == [_july - datetime.timedelta(days=1)]


def test_seasons_none() -> None:
    """No season is found where there is none."""
    result = eclipses.seasons(_january, datetime.date(2026, 9, 1), _eclipsed({}))
    assert result == []


def _rows(
    minutes: range, eclipse: range, nan: range = range(0)
) -> list[dict[str, str | float]]:
    """
    Keywords a minute apart from 05 UT, at the minutes of ``minutes``, with
    the disk mean dark at those of ``eclipse`` and missing at those of
    ``nan``.
    """
    return [
        {
            "T_OBS": f"2026-07-19T{5 + m // 60:02d}:{m % 60:02d}:10.35Z",
            "DATAMEAN": np.nan if m in nan else 1.0 if m in eclipse else 300.0,
            "EXPTIME": 2.0,
        }
        for m in minutes
    ]


@pytest.mark.parametrize(
    "rows, expected",
    [
        # every image, eclipsed from 06:30 to 07:40
        (_rows(range(240), range(90, 160)), 70.0),
        # a disk mean missing before the eclipse is left out
        (_rows(range(240), range(90, 160), nan=range(3, 4)), 70.0),
        # the first half hour missing: too few images to tell
        (_rows(range(40, 240), range(90, 160)), None),
        # most of the day missing
        (_rows(range(100), range(90, 100)), None),
    ],
)
def test_eclipsed(
    rows: list[dict[str, str | float]],
    expected: None | float,
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: pathlib.Path,
) -> None:
    """The minutes eclipsed are counted against the first half hour."""

    def keywords(query: str, keys: str, cache: pathlib.Path) -> list[dict]:
        assert query == "aia.lev1_euv_12s[2026-07-19T05:00:00Z/240m@1m][171]"
        return rows

    monkeypatch.setattr(eclipses._seasons._jsoc, "keywords", keywords)
    assert eclipses.eclipsed(_july, tmp_path) == expected
