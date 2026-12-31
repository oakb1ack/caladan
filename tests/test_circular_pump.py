import math
import unittest

import numpy as np
from scipy.integrate import quad

from benchmarks.__main__ import HERE
from benchmarks.circular_pump import run
from benchmarks.records import table


class CircularPumpTests(unittest.TestCase):
    def test_radial_solution(self):
        radius, spread, step = 20e-6, 8e-6, 1e-9

        def density(r):
            return float(run.radial(r, radius, spread))

        for r in (5e-6, 15e-6, 30e-6):
            low, middle, high = (density(r + s) for s in (-step, 0, step))
            curved = (high - 2 * middle + low) / step**2 + (high - low) / (2 * step * r)
            pumped = float(r < radius)
            self.assertAlmostEqual(spread**2 * curved - middle + pumped, 0, delta=1e-5)
        # Why: All injected carriers recombine somewhere in the plane.
        total = sum(
            quad(lambda r: 2 * r * density(r) / radius**2, *ends)[0]
            for ends in ((0, radius), (radius, 40 * spread))
        )
        self.assertAlmostEqual(total, 1, delta=1e-8)

    def test_covered_area(self):
        for cells in (3, 10, 41):
            edges = np.linspace(-1.3, 1.3, cells + 1)
            covered = run.coverage(edges, 1.0)
            area = covered.sum() * (2.6 / cells) ** 2
            self.assertAlmostEqual(area, math.pi, delta=1e-12)
            np.testing.assert_allclose(covered, covered.T, atol=1e-12)
        fine = np.linspace(0, 1, 2001)[:-1] + 1 / 4000
        sampled = np.mean(np.hypot(fine, fine[:, None]) < 1)
        corner = run.coverage(np.array([0.0, 1.0]), 1.0)
        self.assertAlmostEqual(corner[0, 0], sampled, delta=1e-3)

    def test_grid_and_box_converge(self):
        rows = table(HERE / "circular_pump/results.csv")
        for spread in ("5", "20"):
            grid = [
                r
                for r in rows
                if (r["study"], r["pump"], r["diffusion_length_um"])
                == ("grid", "area", spread)
            ]
            for name, factor in (("inside_error", 3), ("profile_error", 1.8)):
                errors = np.abs([float(r[name]) for r in grid])
                self.assertTrue(np.all(errors[:-1] > factor * errors[1:]))
            self.assertLess(abs(float(grid[-1]["center_error"])), 1e-4)
        new = run.case("grid", 5e-6, "area", 240e-6, 121)
        old = next(r for r in rows if r["pump"] == "area" and r["cells"] == "121")
        for name, value in zip(run.FIELDS[5:], new[5:], strict=True):
            self.assertAlmostEqual(float(value), float(old[name]), delta=1e-7)


if __name__ == "__main__":
    unittest.main()
