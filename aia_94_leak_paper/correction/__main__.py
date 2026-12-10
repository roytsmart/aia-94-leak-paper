"""
Write the table of the leak, or carry a published one on.

``python -m aia_94_leak_paper.correction write --output DIR`` writes
:func:`aia_94_leak_paper.correction.table` to
``DIR/`` :data:`aia_94_leak_paper.correction.filename`, the file published
as an asset of the release ``leak-table-v{version}``, and prints its
SHA-256 digest.

``python -m aia_94_leak_paper.correction update --table FILE --flats FILE
--output DIR --cache DIR`` carries a table, the latest published, and the
history of the flat fields it was made with on to the eclipse seasons that
have ended since its last eclipse and to the flat fields level 1 has taken
up since, from JSOC (:func:`aia_94_leak_paper.correction.update`). Both are
given, since after the first update they are no longer the ones this
version of the package publishes. If there is anything new it
writes to ``DIR/`` the next version of the table
(``aia_V{n}_leak_table.ecsv``), the history of the flat fields it was made
with (:data:`aia_94_leak_paper.flats.filename`), the archive file of each new
eclipse (in ``eclipses/``), and ``report.md``, which says what changed for a
person to check before the table is published, and prints the SHA-256 digest
of the table; otherwise it writes nothing. It needs ``drms``
(``pip install aia-94-leak-paper[data]``).
"""

import argparse
import datetime
import functools
import hashlib
import pathlib

import astropy.table
import astropy.time
import astropy.units as u

import aia_94_leak_paper


def _update(args: argparse.Namespace) -> None:
    correction = aia_94_leak_paper.correction
    eclipses = aia_94_leak_paper.eclipses
    flats = aia_94_leak_paper.flats
    cache = args.cache
    previous = correction.read(args.table)
    history = _read(args.flats)
    if "state" not in previous.meta:
        raise SystemExit(
            "the table does not keep what it was made from, as tables before "
            "version 3 do not, so it cannot be carried on"
        )
    until = astropy.time.Time.now() if args.until is None else args.until
    longer = flats.extend(history, cache / "flats", cache / "queries", until=until)

    last = datetime.date.fromisoformat(previous.meta["state"]["eclipses"][-1]["date"])
    settled = eclipses.settled.total_seconds() * u.s
    looked = (until - settled).to_datetime().date()
    days = eclipses.seasons(
        last,
        looked,
        functools.partial(eclipses.eclipsed, cache=cache / "queries"),
    )
    new = []
    for day in days:
        print(f"the eclipse season of {day} is over", flush=True)
        path = eclipses.build(
            day,
            cache=cache / "level1",
            flats=cache / "flats",
            output=args.output / "eclipses",
        )
        new.append(eclipses.read(path))

    table = correction.update(previous, longer, new)
    if not new and not correction._update._changed(previous, table).any():
        print("nothing new: the table is up to date", flush=True)
        return

    args.output.mkdir(parents=True, exist_ok=True)
    ver_num = int(table["VER_NUM"].max())
    path = args.output / f"aia_V{ver_num}_leak_table.ecsv"
    table.write(path, format="ascii.ecsv", overwrite=True)
    longer.write(args.output / flats.filename, format="ascii.ecsv", overwrite=True)
    text = correction.report(previous, table, history, longer)
    (args.output / "report.md").write_text(text, encoding="utf-8")
    digest = hashlib.sha256(path.read_bytes()).hexdigest()
    print(text, flush=True)
    print(f"{path}: {len(table)} rows, SHA-256 {digest}")


def _read(path: pathlib.Path) -> astropy.table.QTable:
    return astropy.table.QTable.read(path, format="ascii.ecsv")


def main() -> None:
    correction = aia_94_leak_paper.correction
    parser = argparse.ArgumentParser(prog="python -m aia_94_leak_paper.correction")
    commands = parser.add_subparsers(dest="command", required=True)

    write = commands.add_parser("write", help="write the table of the leak")
    write.add_argument(
        "--output", type=pathlib.Path, required=True, help="where to write the table"
    )

    update = commands.add_parser(
        "update", help="carry a table on to later eclipses and flat fields"
    )
    update.add_argument(
        "--output",
        type=pathlib.Path,
        required=True,
        help="where to write the new table and what goes with it",
    )
    update.add_argument(
        "--cache",
        type=pathlib.Path,
        required=True,
        help="where to keep the answers of JSOC, level-1 images, and flat fields",
    )
    update.add_argument(
        "--table",
        type=pathlib.Path,
        required=True,
        help="the table to carry on, the latest published",
    )
    update.add_argument(
        "--flats",
        type=pathlib.Path,
        required=True,
        help="the history of the flat fields it was made with, published with it",
    )
    update.add_argument(
        "--until",
        type=astropy.time.Time,
        help="when to stop looking at level 1, now if not given",
    )

    args = parser.parse_args()
    if args.command == "write":
        args.output.mkdir(parents=True, exist_ok=True)
        path = correction.write(args.output)
        digest = hashlib.sha256(path.read_bytes()).hexdigest()
        print(f"{path}: {len(correction.read(path))} rows, SHA-256 {digest}")
    elif args.command == "update":
        _update(args)


if __name__ == "__main__":
    main()
