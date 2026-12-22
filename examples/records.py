"""Read and write the recorded benchmark tables in docs/theory."""

import csv
from pathlib import Path

DATA = Path(__file__).parents[1] / "docs" / "theory"


def table(name):
    with (DATA / name).open() as source:
        return list(csv.DictReader(source))


def write(path, rows):
    with path.open("w", newline="") as sink:
        writer = csv.DictWriter(sink, list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
