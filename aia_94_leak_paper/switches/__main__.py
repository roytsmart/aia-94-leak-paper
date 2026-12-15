"""
Rebuild the archive of the frames of 94 Å around its switches between its
focal-plane filters from JSOC.

``python -m aia_94_leak_paper.switches build`` writes
:data:`aia_94_leak_paper.switches.filename`, the file published as a release
asset, and prints its SHA-256 digest for
:data:`aia_94_leak_paper.switches.sha256`. Building needs ``drms``
(``pip install -e .[data]``).
"""

import argparse
import hashlib
import pathlib

import aia_94_leak_paper


def main() -> None:
    switches = aia_94_leak_paper.switches
    parser = argparse.ArgumentParser(prog="python -m aia_94_leak_paper.switches")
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
        path = switches.build(
            cache=args.cache, flats=args.flats, output=args.output, darks=args.darks
        )
        digest = hashlib.sha256(path.read_bytes()).hexdigest()
        size = path.stat().st_size / 2**20
        print(f"{path}: {size:.1f} MiB, SHA-256 {digest}")


if __name__ == "__main__":
    main()
