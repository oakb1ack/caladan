"""Check the models and the recorded conclusions of benchmarks/finite_3d."""

import math
import unittest
from unittest.mock import patch

import numpy as np
from scipy import sparse
from scipy.constants import c
from scipy.sparse.linalg import LinearOperator, eigs, splu

import caladan as cal
from benchmarks.finite_3d.compare import (
    HERE,
    PERIOD,
    device,
    follow,
    grid_coupling,
    lowest,
    settle,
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

    def test_unconverged_match_cannot_report_a_loss(self):
        mode = {"value": 0j, "shape": None, "mode": "ee+"}
        module = "benchmarks.finite_3d.compare"
        trials = [(0.98, complex(i)) for i in range(1, 7)]
        with (
            patch(f"{module}.outgoing", return_value=(None, None)),
            patch(f"{module}.partner", side_effect=trials),
            self.assertRaisesRegex(RuntimeError, "did not converge"),
        ):
            follow(self.coupling, 20, mode)

    def test_open_sides_match_a_wider_grid(self):
        # Why: Rx and Sx alone, on a grid that goes on beside the crystal without
        # Why: holes, need no condition at the sides.
        matrix = np.zeros((4, 4), complex)
        matrix[0, 1] = matrix[1, 0] = 0.3 / PERIOD
        coupling = cal.Coupling(matrix, 0 * matrix, beta=math.tau / PERIOD)
        errors = []
        for n in (20, 40):
            expected = self.wide(0.3 * 20, n, n)

            def nearest(values, fields, expected=expected):
                i = np.argmin(abs(values - expected))
                return values[i], fields[i]

            value, _ = settle(coupling, 20, expected, nearest, n)
            errors.append(abs(value - expected))
        self.assertLess(errors[1], 0.4 * errors[0])
        plain, _ = spectrum(coupling, 20, spreading=True, sections=20)
        # Why: With zero sides the mode is narrower, so its shift is too large.
        self.assertGreater(min(abs(plain - self.wide(0.3 * 20, 20, 20))), 4 * errors[0])

    def wide(self, strength, n, extra):
        """Return the lasing mode of Rx and Sx with extra cells beside the crystal."""
        rows = n + 2 * extra
        inside = np.zeros(rows)
        inside[extra : extra + n] = 1
        second = 2 * np.eye(rows) - np.eye(rows, k=1) - np.eye(rows, k=-1)
        second *= n**2 / (4 * math.pi * 20)
        before = sparse.kron(sparse.eye(rows), sparse.diags(np.ones(n - 1), -1))
        upstream = sparse.block_diag([before, before.T])
        identity = sparse.eye(2 * rows * n)
        average = ((identity + upstream) / 2).tocsc()
        swap = np.array([[0, strength], [strength, 0]])
        terms = sparse.kron(swap, sparse.kron(sparse.diags(inside), sparse.eye(n)))
        terms += sparse.kron(sparse.eye(2), sparse.kron(second, sparse.eye(n)))
        operator = (terms @ average - 1j * n * (identity - upstream)).tocsc()
        # Why: The lower edge of the stop band, for a cavity along x alone.
        shift = -strength - 0.4j
        factors = splu(operator - shift * average)
        inverse = LinearOperator(
            operator.shape, lambda v: factors.solve(average @ v), dtype=complex
        )
        start = np.random.default_rng(0).normal(size=operator.shape[0])
        roots = eigs(inverse, k=6, v0=start, return_eigenvectors=False)
        return max(shift + 1 / roots, key=lambda value: value.imag)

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
                outgoing = next(
                    float(r["gap"])
                    for r in rows
                    if (r["periods"], r["coupling"], r["model"]) == (*grid, "outgoing")
                )
                self.assertLess(outgoing, 0.75 * solver["gap"])
                errors = [abs(m["gap"] - meep["gap"]) for m in (spreading, solver)]
                self.assertLess(errors[0], errors[1] / 2.9)

    def test_recorded_overlaps(self):
        rows = table(HERE / "modes.csv")
        self.assertEqual(len(rows), 82)
        means = [
            np.mean([float(r[f"{model}_overlap"]) for r in rows])
            for model in ("four_wave", "spreading", "outgoing")
        ]
        np.testing.assert_allclose(means, (0.788, 0.895, 0.949), atol=0.001)


if __name__ == "__main__":
    unittest.main()
