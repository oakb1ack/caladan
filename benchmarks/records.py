"""Read and write benchmark tables."""

import csv


def table(path):
    with path.open() as source:
        return list(csv.DictReader(source))


def write(path, rows):
    with path.open("w", newline="") as sink:
        writer = csv.DictWriter(sink, list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
