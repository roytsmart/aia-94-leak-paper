"""
Carry a table of the leak on to later eclipses and flat fields.

A table keeps what it was made from in its metadata (``state``): the leak of
each eclipse, the exponential, the point spread function, and what the
thick filter passes. :func:`update` adds the eclipses of later seasons,
measured with the same point spread function, and the flat fields level 1
has taken up since, and gives the next version of the table. Nothing else is
fit again, so every row before the last eclipse of the earlier table stays
as it was; only the rows after it, which were extrapolated, change.
:func:`report` describes what changed, for a person to check before the
table is published.
"""

import copy
import importlib.metadata

import astropy.table
import astropy.time
import astropy.units as u
import numpy as np

import aia_94_leak_paper

from . import _table

__all__ = [
    "report",
    "update",
]


def update(
    previous: astropy.table.QTable,
    flats: astropy.table.QTable,
    eclipses: list["aia_94_leak_paper.eclipses.Eclipse"],
) -> astropy.table.QTable:
    """
    The next version of a table of the leak, with later eclipses and a
    longer history of the flat fields.

    Each eclipse is measured with :func:`aia_94_leak_paper.eclipses.measure`
    and the point spread function of the earlier table, and its uncertainty
    is the scatter about the exponential of the earlier table.

    Parameters
    ----------
    previous
        The earlier table, which must keep what it was made from in its
        metadata, as tables since version 3 do.
    flats
        The history of the flat fields, that the earlier table was made
        with, carried on to hold the new eclipses
        (:func:`aia_94_leak_paper.flats.extend`).
    eclipses
        The eclipses to add, each after the last of the earlier table, as
        :func:`aia_94_leak_paper.eclipses.read` reads them.
    """
    if "state" not in previous.meta:
        raise ValueError(
            "the table does not keep what it was made from, as tables before "
            "version 3 do not, so it cannot be carried on"
        )
    state = copy.deepcopy(previous.meta["state"])
    revision = aia_94_leak_paper.eclipses.revision
    if state["revision"] != revision:
        raise ValueError(
            f"the table was made with revision {state['revision']} of the model, "
            f"and this is revision {revision}: make a new table"
        )
    psf = aia_94_leak_paper.eclipses.PSF(**state["psf"])
    limb_darkening = state["eclipses"][-1]["limb"]
    growth = _table._growth(state)
    last = astropy.time.Time(state["eclipses"][-1]["time"], scale="utc")
    for eclipse in sorted(eclipses, key=lambda e: e.date):
        leak = aia_94_leak_paper.eclipses.measure(eclipse, psf, limb_darkening)
        if leak.time <= last:
            raise ValueError(
                f"the eclipse of {eclipse.date} is not after the last of the "
                f"table, at {last.isot}"
            )
        state["eclipses"].append(_table._eclipse_state(leak, eclipse, flats, growth))
        last = leak.time
    result = _table._rows(state, flats, int(np.max(previous["VER_NUM"])) + 1)
    changed = _changed(previous, result)
    cut = astropy.time.Time(previous.meta["state"]["eclipses"][-1]["time"])
    if np.any(changed & (previous["T_STOP"] <= cut)):
        raise ValueError(
            "rows before the last eclipse of the earlier table changed: was it "
            "made with this history of the flat fields?"
        )
    return result


def _changed(previous: astropy.table.QTable, table: astropy.table.QTable) -> np.ndarray:
    """
    Which rows of an earlier table a later one does not have, unchanged but
    for its version.
    """
    names = [name for name in previous.colnames if name != "VER_NUM"]

    def key(row: astropy.table.Row) -> tuple:
        return tuple(
            row[name].isot
            if isinstance(row[name], astropy.time.Time)
            else str(row[name])
            for name in names
        )

    later = {key(row) for row in table}
    return np.array([key(row) not in later for row in previous])


def _predicted(state: dict, time: astropy.time.Time) -> u.Quantity:
    """The leak in the units of the detector that a :func:`_table._state` gives at a time."""
    epochs = _table._epochs(state)
    within = (epochs["T_START"] <= time) & (time < epochs["T_STOP"])
    if not np.any(within):
        return np.nan * u.DN / u.s
    epoch = epochs[within][0]
    return epoch["LEAK"] + epoch["SLOPE"] * (time - epoch["T_START"]).to(u.day)


def report(
    previous: astropy.table.QTable,
    table: astropy.table.QTable,
    flats_previous: astropy.table.QTable,
    flats: astropy.table.QTable,
) -> str:
    """
    What a new version of the table adds to an earlier one, in Markdown, for
    a person to check before it is published.

    For each new eclipse: the leak at disk center against what the earlier
    table extrapolated to it and against the exponential, the residual of
    the fit, and the time of the setting, each against the earlier eclipses,
    and how long the window the leak was read in is, with a warning where
    one is out of the ordinary, where the window is shorter than half its
    full length, or where a number is not finite. Then the flat fields
    level 1 has taken up since, and the rows that changed.

    Parameters
    ----------
    previous
        The earlier table.
    table
        The new table, as :func:`update` gives it.
    flats_previous
        The history of the flat fields the earlier table was made with.
    flats
        That the new table was made with.
    """
    before = previous.meta["state"]
    after = table.meta["state"]
    growth = _table._growth(before)
    scatter = growth.scatter
    old = before["eclipses"]
    new = after["eclipses"][len(old) :]
    recent = [e for e in old if e["date"] >= f"{growth.since}"]
    rms = np.median([e["rms"] for e in recent[-6:]])
    sunset = np.array([e["sunset"] for e in recent])
    middle = np.median(sunset)
    spread = 1.4826 * np.median(np.abs(sunset - middle))

    v0, v1 = int(np.max(previous["VER_NUM"])), int(np.max(table["VER_NUM"]))
    version = importlib.metadata.version("aia-94-leak-paper")
    lines = [
        f"# Leak table version {v1}, from version {v0}",
        "",
        (
            f"Made by aia-94-leak-paper {version}, revision {after['revision']} "
            f"of the model. The rows end {table['T_STOP'][-1].isot[:10]}."
        ),
        "",
    ]
    warnings = []
    if new:
        lines += [
            "## New eclipses",
            "",
            (
                "The leak at disk center is in DN/s, in level 1 times the thin "
                "filter's flat field at disk center, before the PSF. "
                f"The scatter about the exponential is {scatter:.1%}."
            ),
            "",
            (
                "| Eclipse | Leak | Against version "
                f"{v0} | Against the exponential | RMS (DN) | Setting (s) | "
                "Window (s) | Flat field |"
            ),
            "|---|---|---|---|---|---|---|---|",
        ]
        for e in new:
            time = astropy.time.Time(e["time"], scale="utc")
            predicted = _predicted(before, time).to_value(u.DN / u.s)
            against = e["leak"] / predicted - 1
            exponential = (
                e["center"] / growth(time.decimalyear).to_value(u.DN / u.s) - 1
            )
            lead, lag = (t.to_value(u.s) for t in aia_94_leak_paper.eclipses.window)
            soonest = aia_94_leak_paper.eclipses.gone.to_value(u.s)
            length = e["sunset"] - lag - max(e["sunset"] - lead, soonest)
            flags = []
            values = [e["leak"], e["center"], e["rms"], e["sunset"]]
            if not np.all(np.isfinite(values)):
                flags.append(f"{e['date']}: a number is not finite")
            if length < (lead - lag) / 2:
                flags.append(
                    f"{e['date']}: window {length:.1f} s long, of {lead - lag:.0f} s"
                )
            if abs(against) > 3 * scatter:
                flags.append(f"{e['date']}: {against:+.1%} from version {v0}")
            if abs(exponential) > 3 * scatter:
                flags.append(f"{e['date']}: {exponential:+.1%} from the exponential")
            if e["rms"] > 1.5 * rms:
                flags.append(f"{e['date']}: RMS {e['rms']:.3f} DN, recent {rms:.3f}")
            if abs(e["sunset"] - middle) > 3 * spread:
                flags.append(
                    f"{e['date']}: setting {e['sunset']:.1f} s, earlier "
                    f"{middle:.1f} +- {spread:.1f} s"
                )
            warnings += flags
            mark = " ⚠" if flags else ""
            lines.append(
                f"| {e['date']}{mark} | {e['leak']:.4f} | {against:+.1%} | "
                f"{exponential:+.1%} | {e['rms']:.3f} (recent {rms:.3f}) | "
                f"{e['sunset']:.1f} (earlier {middle:.1f}) | {length:.1f} | {e['flat']} |"
            )
        lines.append("")

    added = _new_periods(flats_previous, flats)
    if added:
        lines += [
            "## New flat fields",
            "",
            "| Filter | Flat field | From | At disk center | Step |",
            "|---|---|---|---|---|",
        ]
        for wave_str, record, start, center, step in added:
            lines.append(
                f"| {wave_str} | {record} | {start} | {center:.5f} | {step:+.2%} |"
            )
        lines.append("")

    changed = _changed(previous, table)
    lines += [
        "## Rows",
        "",
        (
            f"{np.count_nonzero(~changed)} of the {len(previous)} rows of version "
            f"{v0} are unchanged, all before {old[-1]['date']}. "
            f"Version {v1} has {len(table)} rows."
        ),
        "",
    ]
    if warnings:
        lines += ["## Check", ""] + [f"- ⚠ {w}" for w in warnings] + [""]
    else:
        lines += ["Nothing is out of the ordinary.", ""]
    return "\n".join(lines)


def _new_periods(
    flats_previous: astropy.table.QTable, flats: astropy.table.QTable
) -> list[tuple[str, str, str, float, float]]:
    """
    The periods of the flat fields in a history that start after the last
    of an earlier one, each with its filter, record, start, value at disk
    center, and step from the one before.
    """
    result = []
    for wave_str in sorted(set(flats["WAVE_STR"])):
        rows = flats[flats["WAVE_STR"] == wave_str]
        earlier = flats_previous[flats_previous["WAVE_STR"] == wave_str]
        last = earlier["T_START"][-1]
        for i in np.flatnonzero(rows["T_START"] > last):
            step = rows["CENTER"][i] / rows["CENTER"][i - 1] - 1
            result.append(
                (
                    wave_str,
                    str(rows["FLAT_REC"][i]),
                    rows["T_START"][i].isot,
                    float(rows["CENTER"][i]),
                    float(step),
                )
            )
    return result
