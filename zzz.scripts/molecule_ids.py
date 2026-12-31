#!/usr/bin/env python3

import csv
import sys
from pathlib import Path

MARKER = "@<TRIPOS>MOLECULE"


def create(source, destination, mapping):
    if destination.exists() or mapping.exists():
        raise RuntimeError("Rescoring input already exists.")

    count = 0

    with (
        source.open() as src,
        destination.open("x") as out,
        mapping.open("x", newline="") as table
    ):
        writer = csv.writer(table, delimiter="\t")

        writer.writerow([
            "Molecule_ID",
            "Original_Index",
            "Original_Name",
        ])

        for line in src:
            if line.strip() == MARKER:
                original_name = next(src).strip()

                count += 1
                identifier = f"M{count:09d}"

                out.write(MARKER + "\n")
                out.write(identifier + "\n")

                writer.writerow([
                    identifier,
                    count,
                    original_name,
                ])

            elif count and not line.lstrip().startswith("###"):
                out.write(line)

    print(f"Prepared {count} unique molecule identifiers.")


def verify(path, expected):
    identifiers = set()

    with path.open() as handle:
        for line in handle:
            if line.strip() != MARKER:
                continue

            identifier = next(handle).strip()

            if identifier in identifiers:
                raise RuntimeError(
                    f"Duplicate molecule identifier: {identifier}"
                )

            identifiers.add(identifier)

    required = {
        f"M{i:09d}"
        for i in range(1, expected + 1)
    }

    if identifiers != required:
        raise RuntimeError(
            f"Rescored molecule identifiers differ: {path}"
        )

    print(f"PASS: {len(identifiers)} molecule identifiers")


if __name__ == "__main__":
    action = sys.argv[1]

    if action == "create":
        create(
            Path(sys.argv[2]),
            Path(sys.argv[3]),
            Path(sys.argv[4])
        )

    elif action == "verify":
        verify(
            Path(sys.argv[2]),
            int(sys.argv[3])
        )

    else:
        raise RuntimeError(f"Unknown action: {action}")
