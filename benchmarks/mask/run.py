"""Re-solve the interior of a 3 by 3 GDSII export. Needs gdstk.

Unit 0 in the tables is the intended design. Modes are matched to it by field overlap and
keep its labels. The reader accepts only a centered 3 by 3 array of square cells with one
hole material on layer 1/0, and rejects anything else.
"""

import math
import tempfile
from dataclasses import replace
from pathlib import Path

import numpy as np
from scipy.constants import c

import caladan as cal
from benchmarks.records import write
from examples.double_lattice import PERIOD, device

HERE = Path(__file__).parent
FILM = 2
HARMONICS = (1, 0), (0, 1), (1, 1), (2, 0)
# Why: The finest grid makes rounding negligible, so only the segments matter there.
EXPORTS = {
    "double": [(1, 64), (0.5, 64), (0.1, 64), (0.001, 16), (0.001, 32), (0.001, 64)],
    "polygon": [(1, 64), (0.5, 64), (0.1, 64)],
}
CUTOFFS = 5, 10, 20, None


def design(shape):
    stack = device(0.24)
    if shape == "double":
        return stack
    points = [(-54.3, -37.6), (83.7, -22.4), (12.6, 81.3), (-38.2, 62.1)]
    hole = cal.Polygon(
        [(x * 1e-9, y * 1e-9) for x, y in points], cal.Material("air", 1)
    )
    return patterned(stack, [hole])


def patterned(stack, holes, film=FILM):
    layers = stack.layers
    layers[film] = replace(layers[film], pattern=holes)
    return cal.Structure(stack.lattice, layers, lower=stack.lower, upper=stack.upper)


def readback(stack, path, film=FILM):
    """Read the unrotated, origin-centered, single-material array written here."""
    import gdstk

    library = gdstk.read_gds(path)
    (top,) = library.top_level()
    holes = stack.layers[film].holes
    period = stack.lattice.a1[0]
    if len({h.material for h in holes}) != 1:
        raise ValueError("expected one hole material")
    cells = {}
    for polygon in top.get_polygons():
        points = polygon.points * library.unit / period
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
            cal.Polygon([tuple(v) for v in p * period], holes[0].material)
            for p in center
        ],
        film,
    )


def modes(stack, cutoff):
    settings = {} if cutoff is None else {"cutoff": cutoff}
    return cal.solve_periodic(
        cal.solve_coupling(stack, **settings), cal.solve_bragg(stack)
    )


def geometry(stack):
    """Return the fill fraction and the complex permittivity harmonics of the film."""
    film = stack.layers[FILM]
    host = film.material.epsilon
    fill = (stack.epsilon_fourier(FILM, 0, 0) - host) / (
        film.holes[0].material.epsilon - host
    )
    return fill.real, [stack.epsilon_fourier(FILM, *order) for order in HARMONICS]


def variants(shape, path):
    """Yield the database unit in nm, the segments and the stack, intended one first."""
    stack = design(shape)
    yield 0, 0, stack
    for unit, segments in EXPORTS[shape]:
        cal.write_gds(path, stack, 3 * PERIOD, unit=unit * 1e-9, segments=segments)
        yield unit, segments, readback(stack, path)


def fixed(value, digits):
    # Why: Adding zero drops the sign that rounding noise leaves on a zero.
    return f"{round(value, digits) + 0.0:.{digits}f}"


def main():
    shapes, bands = [], []
    with tempfile.TemporaryDirectory() as folder:
        for shape in EXPORTS:
            stacks = list(variants(shape, Path(folder) / "mask.gds"))
            for unit, segments, stack in stacks:
                fill, harmonics = geometry(stack)
                row = {"shape": shape, "unit_nm": unit, "segments": segments}
                row["fill"] = fixed(fill, 8)
                for (m, n), value in zip(HARMONICS, harmonics, strict=True):
                    row[f"re{m}{n}"] = fixed(value.real, 7)
                    row[f"im{m}{n}"] = fixed(value.imag, 7)
                shapes.append(row)
            for cutoff in CUTOFFS:
                intended = modes(stacks[0][2], cutoff)
                for unit, segments, stack in stacks:
                    _, found = cal.track_modes([intended, modes(stack, cutoff)])
                    bands += [
                        {
                            "shape": shape,
                            "unit_nm": unit,
                            "segments": segments,
                            "cutoff": cutoff or "default",
                            "band": base.label,
                            "wavelength_nm": fixed(math.tau * c * 1e9 / mode.omega, 5),
                            "power_loss_per_cm": fixed(mode.power_loss / 100, 5),
                        }
                        for base, mode in zip(intended, found, strict=True)
                    ]
    write(HERE / "geometry.csv", shapes)
    write(HERE / "modes.csv", bands)


if __name__ == "__main__":
    main()
