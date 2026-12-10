"""
Find the eclipse seasons after a day, and the day in the middle of each.

SDO is eclipsed by the Earth once a day, around 07 UT, for three to four
weeks twice a year, and the eclipses are longest in the middle of each
season. A day is looked at in the 171 Å disk mean, a frame a minute, and
the middle of a season is halfway between its first and last days, or the
day nearest it that JSOC has enough images of.
"""

import collections.abc
import datetime
import pathlib

import numpy as np

from .. import _jsoc

__all__ = [
    "eclipsed",
    "seasons",
    "settled",
]

settled: datetime.timedelta = datetime.timedelta(days=7)
"""
How long after a day its level 1 is looked at, by when JSOC holds all of it,
so that a part of a day is not taken for the whole.
"""

_spacing = datetime.timedelta(days=180)
"""How far the middle of a season is from that of the one before, about."""

_search = 20
"""How many days either side of where it is expected a season is looked for."""

_longest = 45
"""How many days from its first day found a season is followed, at most."""

_before = datetime.timedelta(minutes=30)
"""How long after 05 UT the 171 Å disk mean is taken as that before an eclipse."""


def eclipsed(date: datetime.date, cache: pathlib.Path) -> None | float:
    """
    For how many minutes of a day the 171 Å disk mean is under half its
    median over the first half hour, between 05 and 09 UT, or :obj:`None`
    if JSOC has too few images of the day, or of that half hour, to tell.

    The disk mean is divided by the exposure time, as in
    :func:`aia_94_leak_paper.eclipses.ingress`, and an image without one is
    left out.

    Parameters
    ----------
    date
        The day.
    cache
        Where the answers of JSOC are kept.
    """
    start = datetime.datetime.combine(date, datetime.time(5))
    query = f"{_jsoc.series}[{start:%Y-%m-%dT%H:%M:%S}Z/240m@1m][171]"
    rows = _jsoc.keywords(query, "T_OBS,DATAMEAN,EXPTIME", cache)
    rows = [
        row
        for row in rows
        if float(row["EXPTIME"]) > 0.1 and np.isfinite(float(row["DATAMEAN"]))
    ]
    if len(rows) < 120:
        return None
    rate = np.array([float(r["DATAMEAN"]) / float(r["EXPTIME"]) for r in rows])
    early = np.array([r["T_OBS"] < f"{start + _before:%Y-%m-%dT%H:%M}" for r in rows])
    if early.sum() < 10:
        return None
    before = np.median(rate[early])
    return float(np.sum(rate < before / 2))


def seasons(
    after: datetime.date,
    until: datetime.date,
    eclipsed: collections.abc.Callable[[datetime.date], None | float],
) -> list[datetime.date]:
    """
    The middle days of the eclipse seasons after a day that are over before
    another.

    Each season is looked for about :data:`_spacing` after the middle of the
    one before, starting from ``after``, and followed from a day of it to the
    days either side with no eclipse. A day with too few images to tell is
    passed over. A season that has not ended before ``until``, or that is
    not found, ends the search.

    Parameters
    ----------
    after
        The middle of a season, as one of
        :data:`aia_94_leak_paper.eclipses.dates`.
    until
        The first day not yet looked at.
    eclipsed
        For how many minutes of a day SDO is eclipsed, or :obj:`None` if
        that cannot be told, as :func:`eclipsed` gives it.
    """
    result = []
    while (middle := _season(after + _spacing, until, eclipsed)) is not None:
        result.append(middle)
        after = middle
    return result


def _season(
    guess: datetime.date,
    until: datetime.date,
    eclipsed: collections.abc.Callable[[datetime.date], None | float],
) -> None | datetime.date:
    """The middle of the season near a day, if it is over before ``until``."""
    one = datetime.timedelta(days=1)
    for offset in sorted(range(-_search, _search + 1), key=abs):
        day = guess + offset * one
        if day < until and eclipsed(day):
            break
    else:
        return None

    def edge(step: datetime.timedelta) -> None | datetime.date:
        """The last day of the season the other side of which is ``step``."""
        last = day
        for k in range(1, _longest + 1):
            other = day + k * step
            if other >= until:
                return None
            minutes = eclipsed(other)
            if minutes == 0:
                return last
            if minutes is not None:
                last = other
        return None

    first, last = edge(-one), edge(one)
    if first is None or last is None:
        return None

    # the middle, or the day nearest it with enough images to measure; the
    # first and last days have them, so one is always found
    middle = first + (last - first) // 2
    days = [first + k * one for k in range((last - first).days + 1)]
    return next(d for d in sorted(days, key=lambda d: abs(d - middle)) if eclipsed(d))
