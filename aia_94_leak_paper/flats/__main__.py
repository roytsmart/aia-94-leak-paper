"""
Rebuild the history of the flat fields of the 94 Å channel from JSOC.

``python -m aia_94_leak_paper.flats build`` writes
:data:`aia_94_leak_paper.flats.filename`, the file published as a release
asset, and prints its SHA-256 digest for
:data:`aia_94_leak_paper.flats.sha256`. Building needs ``drms``
(``pip install -e .[data]``).
"""

import argparse
import hashlib
import pathlib

import astropy.time

import aia_94_leak_paper


def main() -> None:
    flats = aia_94_leak_paper.flats
    parser = argparse.ArgumentParser(prog="python -m aia_94_leak_paper.flats")
    commands = parser.add_subparsers(dest="command", required=True)

    build = commands.add_parser("build", help="write the history from JSOC")
    build.add_argument(
        "--flats",
        type=pathlib.Path,
        required=True,
        help="where the flat fields are kept",
    )
    build.add_argument(
        "--output", type=pathlib.Path, required=True, help="where to write the file"
    )
    build.add_argument(
        "--until",
        type=astropy.time.Time,
        help="when to stop looking for level-1 images, now if not given",
    )

    args = parser.parse_args()
    if args.command == "build":
        args.output.mkdir(parents=True, exist_ok=True)
        path = flats.build(flats=args.flats, output=args.output, until=args.until)
        digest = hashlib.sha256(path.read_bytes()).hexdigest()
        print(f"{path}: {path.stat().st_size} bytes, SHA-256 {digest}")


if __name__ == "__main__":
    main()
