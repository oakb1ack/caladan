"""Check the helpers and the recorded conclusions of benchmarks/own_frequency."""

import math
import unittest
import warnings

import numpy as np

import caladan as cal
from benchmarks.own_frequency.run import HERE, low_contrast, settle, tm_frequency
from benchmarks.rcwa.frequency import Model
from benchmarks.records import table


class OwnFrequencyTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            cls.model = Model(low_contrast(195, 135))

    def test_tm_mode_solves_the_dispersion_of_the_averaged_stack(self):
        (frequency,) = tm_frequency(self.model)
        k = frequency * math.tau / self.model.period
        structure, beta = self.model.structure, self.model.beta
        epsilon = [
            structure.lower.epsilon.real,
            *(structure.epsilon_fourier(i, 0, 0).real for i in range(3)),
            structure.upper.epsilon.real,
        ]
        # Why: Transfer (H, H'/ε) through the films between two decaying tails.
        q = [np.sqrt(complex(e * k**2 - beta**2)) for e in epsilon]
        tail = [abs(q[i].imag) / epsilon[i] for i in (0, -1)]
        state = np.array([1, tail[0]], complex)
        for layer, e, p in zip(structure.layers, epsilon[1:-1], q[1:-1], strict=True):
            phase, y = p * layer.thickness, p / e
            state = (
                np.array(
                    [
                        [np.cos(phase), np.sin(phase) / y],
                        [-y * np.sin(phase), np.cos(phase)],
                    ]
                )
                @ state
            )
        mismatch = abs(state[1] + tail[1] * state[0])
        self.assertLess(mismatch, 1e-4 * abs(tail[1] * state[0]))

    def test_settled_mode_is_resolved_and_at_its_own_frequency(self):
        terms = cal.solve_coupling(self.model.structure)
        start = cal.solve_lasing(terms, 125e-6, count=4).modes
        modes, rank, k, _ = settle(self.model, start, 1, 125e-6)
        self.assertTrue(modes[rank].resolved)
        _, detuning = self.model.solve(k)
        self.assertAlmostEqual(modes[rank].detuning, detuning, delta=60)

    def test_recorded_conclusions(self):
        finite = table(HERE / "finite.csv")
        for name in {row["device"] for row in finite}:
            rows = {r["model"]: r for r in finite if r["device"] == name}
            loss = [float(rows[m]["power_loss_per_cm"]) for m in ("bragg", "shared")]
            self.assertLess(abs(loss[1] / loss[0] - 1), 0.014)
        rows = {
            r["model"]: float(r["q"])
            for r in table(HERE / "thickness.csv")
            if (r["film_nm"], r["band"]) == ("105", "C")
        }
        self.assertGreater(rows["grcwa_197"], 2 * rows["own"])
        self.assertLess(abs(rows["grcwa_101"] / rows["grcwa_197"] - 1), 0.02)


if __name__ == "__main__":
    unittest.main()
