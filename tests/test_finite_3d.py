"""Check the models and the recorded conclusions of benchmarks/finite_3d."""

import math
import unittest

import numpy as np
from scipy.constants import c

import caladan as cal
from benchmarks.finite_3d.compare import (
    HERE,
    PERIOD,
    device,
    grid_coupling,
    lowest,
    spectrum,
)
from benchmarks.records import table


class FiniteCrystalTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.structure = device()
        cls.reference = cal.solve_bragg(cls.structure)
        cls.coupling = cal.solve_coupling(cls.structure)

    def test_band_edges_give_back_the_matrix(self):
        modes = cal.solve_periodic(self.coupling, self.reference)
        a, b, pair, _ = (mode.omega * PERIOD / (math.tau * c) for mode in modes)
        guide = self.reference.omega * PERIOD / (math.tau * c)
        group = self.reference.group_index
        quality = math.tau * pair / PERIOD * group / modes[2].power_loss
        found = grid_coupling(guide, a, b, pair, quality, group).total
        total = self.coupling.total
        self.assertLess(np.linalg.norm(found - total), 0.01 * np.linalg.norm(total))

    def test_without_spreading_it_is_the_solver(self):
        values, _ = spectrum(self.coupling, 20, spreading=False, sections=14)
        (mode,) = cal.solve_finite(
            self.coupling, 20 * PERIOD, target=-3.9 - 0.6j, sections=14
        )
        self.assertLess(min(abs(values - mode.value)), 1e-6)

    def test_spreading_shifts_by_the_transverse_wavenumber(self):
        # Why: Without coupling between x and y, a half wave between the sides adds
        # Why: q²/2β with q = π/L to every mode.
        matrix = np.zeros((4, 4), complex)
        matrix[0, 1] = matrix[1, 0] = 0.1 / PERIOD
        coupling = cal.Coupling(matrix, 0 * matrix, beta=math.tau / PERIOD)
        plain, _ = spectrum(coupling, 20, spreading=False, sections=14)
        shifted, _ = spectrum(coupling, 20, spreading=True, sections=14)
        lasing = min(plain[plain.real < 0], key=lambda v: -v.imag)
        expected = lasing + math.pi**2 / (4 * math.pi * 20)
        self.assertLess(min(abs(shifted - expected)), 0.02 * abs(expected - lasing))

    def test_recorded_gaps_are_current(self):
        (row,) = (
            r
            for r in table(HERE / "gaps.csv")
            if (r["periods"], r["coupling"], r["model"])
            == ("20", "solver", "spreading")
        )
        pair = lowest(spectrum(self.coupling, 20, spreading=True))
        for value, name in zip(pair, ("first_al", "second_al"), strict=True):
            self.assertAlmostEqual(-value.imag, float(row[name]), delta=2e-4)

    def test_recorded_conclusions(self):
        rows = table(HERE / "gaps.csv")
        grids = {(r["periods"], r["coupling"]) for r in rows if r["model"] == "meep"}
        self.assertEqual(len(grids), 5)
        for grid in grids:
            meep, solver, spreading = (
                {k: float(r[k]) for k in ("first_al", "gap")}
                for name in ("meep", "caladan", "spreading")
                for r in rows
                if (r["periods"], r["coupling"], r["model"]) == (*grid, name)
            )
            with self.subTest(grid=grid):
                ratio = solver["first_al"] / meep["first_al"]
                self.assertAlmostEqual(ratio, 1, delta=0.021)
                self.assertGreater(solver["gap"], 1.6 * meep["gap"])
                errors = [abs(m["gap"] - meep["gap"]) for m in (spreading, solver)]
                self.assertLess(errors[0], errors[1] / 2.9)


if __name__ == "__main__":
    unittest.main()
