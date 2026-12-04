"""
Write the table of the leak.

``python -m aia_94_leak_paper.correction write --output DIR`` writes
:func:`aia_94_leak_paper.correction.table` to
``DIR/`` :data:`aia_94_leak_paper.correction.filename`, the file published
as an asset of the release ``leak-table-v{version}``, and prints its
SHA-256 digest.
"""

import argparse
import hashlib
import pathlib

import aia_94_leak_paper


def main() -> None:
    correction = aia_94_leak_paper.correction
    parser = argparse.ArgumentParser(prog="python -m aia_94_leak_paper.correction")
    commands = parser.add_subparsers(dest="command", required=True)

    write = commands.add_parser("write", help="write the table of the leak")
    write.add_argument(
        "--output", type=pathlib.Path, required=True, help="where to write the table"
    )

    args = parser.parse_args()
    if args.command == "write":
        args.output.mkdir(parents=True, exist_ok=True)
        path = correction.write(args.output)
        digest = hashlib.sha256(path.read_bytes()).hexdigest()
        print(f"{path}: {len(correction.read(path))} rows, SHA-256 {digest}")


if __name__ == "__main__":
    main()
