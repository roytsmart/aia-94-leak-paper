"""
Rebuild the archive of the run of 94 Å through its thick focal-plane filter
from JSOC.

``python -m aia_94_leak_paper.thick_filter build`` writes
:data:`aia_94_leak_paper.thick_filter.filename`, the file published as a release
asset, and prints its SHA-256 digest for
:data:`aia_94_leak_paper.thick_filter.sha256`. Building needs ``drms``
(``pip install -e .[data]``).
"""

import argparse
import hashlib
import pathlib

import aia_94_leak_paper


def main() -> None:
    thick_filter = aia_94_leak_paper.thick_filter
    parser = argparse.ArgumentParser(prog="python -m aia_94_leak_paper.thick_filter")
    commands = parser.add_subparsers(dest="command", required=True)

    build = commands.add_parser("build", help="write the archive file from JSOC")
    build.add_argument(
        "--cache",
        type=pathlib.Path,
        required=True,
        help="where the level-1 images are kept",
    )
    build.add_argument(
        "--flats",
        type=pathlib.Path,
        required=True,
        help="where the flat fields are kept",
    )
    build.add_argument(
        "--darks",
        type=pathlib.Path,
        help="where the darks of the pipeline are kept, with the flat fields if not given",
    )
    build.add_argument(
        "--output", type=pathlib.Path, required=True, help="where to write the file"
    )

    args = parser.parse_args()
    if args.command == "build":
        path = thick_filter.build(
            cache=args.cache, flats=args.flats, output=args.output, darks=args.darks
        )
        digest = hashlib.sha256(path.read_bytes()).hexdigest()
        size = path.stat().st_size / 2**20
        print(f"{path}: {size:.1f} MiB, SHA-256 {digest}")


if __name__ == "__main__":
    main()
