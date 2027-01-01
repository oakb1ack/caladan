"""Effect of surface recombination at the sides on the single-mode range.

The air device of hole_burning.py with a side of 800 µm. escaped is the share of the
current that the sides take at the end of the single-mode range. The solver places one
carrier density in each section, which is much wider than the diffusion length of 1 µm.
escaped_unlit repeats this share without light, and escaped_fine does so on cells of
0.25 µm, to show the error of the sections.
"""

import math
import warnings
from concurrent.futures import ProcessPoolExecutor
from itertools import product

import numpy as np

import caladan as cal
from benchmarks.records import write
from benchmarks.wenzel_2025 import run
from benchmarks.wenzel_2025.hole_burning import DIFFUSION, LARGEST
from examples.carriers import WENZEL_2025

LENGTH = 800e-6
THICKNESS = 5e-9
VELOCITIES = (0.0, 1e3, math.inf)
SECTIONS = (28, 42)


def share(density, cells, velocity):
    """Return the share of a uniform current that escapes without light."""
    # Why: The sides are far apart, so a strip with two sides gives half of the loss.
    strip = cal.solve_carriers(
        WENZEL_2025,
        np.full((1, cells), density),
        (LENGTH, 1.0),
        THICKNESS,
        DIFFUSION,
        edge_velocity=(velocity, velocity, 0, 0),
    )
    return 2 * strip.escaped / strip.injected


def row(job):
    velocity, sections = job
    warnings.simplefilter("ignore")
    device = run.device("air", absorbing=True)
    result = cal.solve_mode_limit(
        device,
        cal.solve_bragg(device),
        run.solve(device),
        LENGTH,
        WENZEL_2025,
        np.full((1, 1), LARGEST),
        DIFFUSION,
        edge_velocity=velocity,
        sections=sections,
    )
    last = result.points[-1]
    density = last.current / LENGTH**2
    return {
        "velocity_m_s": velocity,
        "sections": sections,
        "threshold_a": f"{result.threshold_current:.4f}",
        "second_mode": result.found,
        "last_current_a": f"{last.current:.4f}",
        "last_power_w": f"{last.output:.4f}",
        "escaped": f"{last.carriers.escaped / last.carriers.injected:.3g}",
        "escaped_unlit": f"{share(density, sections, velocity):.3g}",
        "escaped_fine": f"{share(density, 3200, velocity):.3g}",
    }


def record(sections=SECTIONS):
    with ProcessPoolExecutor(2) as pool:
        return list(pool.map(row, product(VELOCITIES, sections)))


if __name__ == "__main__":
    rows = record()
    write(run.HERE / "surface_recombination.csv", rows)
    for r in rows:
        print(*r.values())
