import unittest
from pathlib import Path

import numpy as np

from benchmarks.gme.run import match, our_modes
from benchmarks.records import table


class GuidedExpansionTests(unittest.TestCase):
    def test_rotated_doublet_and_reordered_singlets(self):
        left = np.eye(4)
        right = left[:, [1, 0, 2, 3]]
        right[2:, 2:] = np.array([[1, 1j], [1j, 1]]) / np.sqrt(2)
        groups = list(match((left,), (right,), True))
        self.assertEqual(
            [(a, b) for a, b, _ in groups], [([2, 3], [2, 3]), ([0], [1]), ([1], [0])]
        )
        np.testing.assert_allclose([v for _, _, v in groups], 1)

    def test_recorded_gamma(self):
        rows = table(Path("benchmarks/gme/results.csv"))
        gamma = {
            r["band"]: r
            for r in rows
            if r["gmax"] == "7.1" and r["basis"] == "5" and r["kx"] == r["ky"] == "0"
        }
        _, freq, decay = next(our_modes())
        for name, ids in (("A", [0]), ("B", [1]), ("CD", [2, 3])):
            row = gamma[name]
            self.assertAlmostEqual(
                np.mean(freq[ids]), float(row["caladan_f"]), places=7
            )
            self.assertAlmostEqual(
                np.mean(decay[ids]), float(row["caladan_decay"]), places=8
            )
            self.assertAlmostEqual(float(row["overlap"]), 1, places=6)
        for name in ("A", "B"):
            self.assertLess(float(gamma[name]["legume_decay"]), 1e-12)
