"""Re-solve the interior of a 3 by 3 GDSII export. Needs gdstk."""

import csv
import math
import sys
import tempfile
from dataclasses import replace
from pathlib import Path

import numpy as np
from scipy.constants import c

import caladan as cal
from examples.double_lattice import PERIOD, device

FILM = 2


def design(shape):
    stack = device(0.24)
    if shape == "double":
        return stack
    points = [(-54.3, -37.6), (83.7, -22.4), (12.6, 81.3), (-38.2, 62.1)]
    hole = cal.Polygon(
        [(x * 1e-9, y * 1e-9) for x, y in points], cal.Material("air", 1)
    )
    return patterned(stack, [hole])


def patterned(stack, holes):
    layers = stack.layers
    layers[FILM] = replace(layers[FILM], pattern=holes)
    return cal.Structure(stack.lattice, layers, lower=stack.lower, upper=stack.upper)


def readback(stack, path):
    """Read the unrotated, origin-centered, single-material array written here."""
    import gdstk

    library = gdstk.read_gds(path)
    (top,) = library.top_level()
    holes = stack.layers[FILM].holes
    if len({h.material for h in holes}) != 1:
        raise ValueError("expected one hole material")
    cells = {}
    for polygon in top.get_polygons():
        points = polygon.points * library.unit / PERIOD
        cell = np.rint(points.mean(axis=0))
        local = points - cell
        if (polygon.layer, polygon.datatype) != (1, 0) or np.max(abs(local)) >= 0.5:
            raise ValueError("expected layer 1/0 and holes strictly inside cells")
        cells.setdefault(tuple(cell), []).append(local)
    expected = {(i, j) for i in range(-1, 2) for j in range(-1, 2)}
    if set(cells) != expected or any(len(ps) != len(holes) for ps in cells.values()):
        raise ValueError("expected a complete 3 by 3 array")
    center = cells[0, 0]
    for polygons in cells.values():
        for p, q in zip(polygons, center, strict=True):
            if p.shape != q.shape or not np.allclose(p, q, rtol=0, atol=1e-10):
                raise ValueError("mask is not periodic at the design pitch")
    return patterned(
        stack,
        [
            cal.Polygon([tuple(v) for v in p * PERIOD], holes[0].material)
            for p in center
        ],
    )


def modes(stack, cutoff):
    return cal.solve_periodic(
        cal.solve_coupling(stack, cutoff=cutoff), cal.solve_bragg(stack)
    )


def geometry(stack):
    film = stack.layers[FILM]
    host = film.material.epsilon
    fill = (stack.epsilon_fourier(FILM, 0, 0) - host) / (
        film.holes[0].material.epsilon - host
    )
    harmonic = stack.epsilon_fourier(FILM, 1, 0)
    return fill.real, harmonic.real, harmonic.imag


def main():
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(
        "shape,unit_nm,segments,cutoff,fill,re10,im10,band,wavelength_nm,power_loss_per_cm".split(
            ","
        )
    )
    with tempfile.TemporaryDirectory() as folder:
        path = Path(folder) / "mask.gds"
        for shape in ("double", "polygon"):
            stack = design(shape)
            variants = [(0, 0, stack)]
            for unit, segments in [(1, 64), (0.5, 64), (0.1, 64)] + (
                [(0.1, 16), (0.1, 32)] if shape == "double" else []
            ):
                cal.write_gds(
                    path, stack, 3 * PERIOD, unit=unit * 1e-9, segments=segments
                )
                variants.append((unit, segments, readback(stack, path)))
            for cutoff in (5, 10):
                original = modes(stack, cutoff)
                for unit, segments, candidate in variants:
                    found = (
                        original
                        if candidate is stack
                        else cal.track_modes([original, modes(candidate, cutoff)])[1]
                    )
                    for base, mode in zip(original, found, strict=True):
                        writer.writerow(
                            [
                                shape,
                                unit,
                                segments,
                                cutoff,
                                *(f"{v:.8g}" for v in geometry(candidate)),
                                base.label,
                                f"{math.tau * c * 1e9 / mode.omega:.7f}",
                                f"{mode.power_loss / 100:.7g}",
                            ]
                        )


if __name__ == "__main__":
    main()
