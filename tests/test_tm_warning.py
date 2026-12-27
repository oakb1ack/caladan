"""Check the warning of solve_coupling about guided TM modes near a band edge."""

import math
import unittest
import warnings

import numpy as np

import caladan as cal
from benchmarks.own_frequency.run import HERE, low_contrast
from benchmarks.rcwa.band_edges import guide
from benchmarks.rcwa.frequency import Model, slab
from benchmarks.records import table
from caladan.coupling import _TM_LIMIT, _tm_modes
from caladan.scattering import _bound


def tm_modes(model):
    return _tm_modes(
        model.structure, model.reference, model.films, model.coefficients, model.beta
    )


class TMWarningTests(unittest.TestCase):
    def caught(self, structure, **settings):
        with warnings.catch_warnings(record=True) as log:
            warnings.simplefilter("always")
            cal.solve_coupling(structure, **settings)
        return [w for w in log if "TM mode" in str(w.message)]

    def test_warns_where_rcwa_finds_a_wrong_loss(self):
        structure = low_contrast(195, 105)
        for settings in ({}, {"repeated": False}, {"cutoff": 0}):
            with self.subTest(settings=settings):
                (warning,) = self.caught(structure, **settings)
                self.assertRegex(str(warning.message), r"mix with band .*C")
                self.assertEqual(warning.filename, __file__)

    def test_stays_quiet_for_a_weakly_coupled_tm_mode(self):
        # Why: It lies 0.0004 from bands C and D, but these holes barely couple to it.
        self.assertFalse(self.caught(guide("CC", 3.3)))

    def test_mirror_symmetry_decouples_the_fundamental_modes(self):
        model = Model(slab(0.2))
        _, strength = tm_modes(model)[0]
        self.assertLess(strength, 1e-6 * model.beta)

    def test_coupling_is_the_residue_of_the_tm_pole(self):
        # Why: Near its pole, the TM mode adds a term with the eigenvalue 4κ²/Δ to the
        # Why: matrix. It comes from Green functions, without a mode profile.
        model = Model(low_contrast(195, 135, 3.5), cutoffs=(1,))
        ((wavenumber, strength),) = tm_modes(model)
        k = 1.003 * wavenumber
        (square,) = _bound(model.structure, k, True)
        distance = (square - model.beta**2) / (2 * model.beta)
        change = model.solve(k, True)[0] - model.solve(k)[0]
        residue = max(abs(np.linalg.eigvals(change))) * distance
        self.assertAlmostEqual(math.sqrt(residue / 4) / strength, 1, delta=0.01)

    def test_recorded_errors_above_a_fifth_lie_within_the_limit(self):
        rows = table(HERE / "limit.csv")
        for row in rows:
            error = abs(float(row["own_q"]) / float(row["rcwa_197_q"]) - 1)
            if error > 0.2:
                self.assertLess(abs(float(row["tm_ratio"])), _TM_LIMIT)
        self.assertEqual(sum(abs(float(r["tm_ratio"])) < _TM_LIMIT for r in rows), 16)

    def test_documented_errors(self):
        # Why: The README gives caladan_q. own_q leaves out the error of the Bragg frequency.
        documented = {
            ("caladan_q", True): (8, 0.385),
            ("caladan_q", False): (9, 0.758),
            ("own_q", True): (5, 0.389),
            ("own_q", False): (8, 0.808),
        }
        for (model, flagged), (count, lowest) in documented.items():
            with self.subTest(model=model, flagged=flagged):
                ratios = [
                    float(row[model]) / float(row["rcwa_197_q"])
                    for row in table(HERE / "limit.csv")
                    if (abs(float(row["tm_ratio"])) < _TM_LIMIT) == flagged
                ]
                self.assertEqual(sum(abs(r - 1) > 0.1 for r in ratios), count)
                self.assertAlmostEqual(min(ratios), lowest, places=3)


if __name__ == "__main__":
    unittest.main()
