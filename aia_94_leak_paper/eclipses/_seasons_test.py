import collections.abc
import datetime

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


def test_seasons_none() -> None:
    """No season is found where there is none."""
    result = eclipses.seasons(_january, datetime.date(2026, 9, 1), _eclipsed({}))
    assert result == []
