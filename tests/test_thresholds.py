import csv
import io
import os
import subprocess
import sys
import unittest
from pathlib import Path


class ThresholdTests(unittest.TestCase):
    def test_thresholds_and_balance(self):
        script = Path(__file__).parents[1] / "examples" / "thresholds.py"
        output = subprocess.check_output(
            [sys.executable, str(script)],
            text=True,
            env={**os.environ, "OPENBLAS_NUM_THREADS": "1"},
        )
        rows = list(csv.DictReader(io.StringIO(output)))
        self.assertEqual(len(rows), 32)
        results = {}
        errors = {}
        for r in rows:
            key = (r["shape"], int(r["length_um"]), int(r["sections"]), r["mode"])
            threshold = float(r["alpha_L"])
            lateral = float(r["lateral_L"])
            radiation = float(r["radiation_L"])
            self.assertGreater(lateral, 0)
            self.assertGreater(radiation, 0)
            self.assertAlmostEqual(threshold, lateral + radiation, delta=1e-7)
            self.assertLess(abs(float(r["balance"])), 1e-8)
            self.assertGreater(float(r["overlap"]), 0.6 if key[1] == 70 else 0.95)
            if key[1] == 70:
                errors[key] = float(r["table_2_error"])
            results[key] = threshold
        # Reference: Liang 2012 Table 2 at 70 μm.
        for shape, expected in [
            ("CC", [0.23, 0.52, 2.18, 2.18]),
            ("ET", [0.43, 0.57, 2.08, 2.01]),
        ]:
            for mode, value in zip("ABCD", expected, strict=True):
                coarse = results[shape, 70, 14, mode]
                fine = results[shape, 70, 28, mode]
                self.assertAlmostEqual(errors[shape, 70, 14, mode], coarse - value)
                self.assertAlmostEqual(coarse, fine, delta=0.005)
                if mode in "AB":
                    self.assertAlmostEqual(coarse, value, delta=0.01)
                else:
                    self.assertAlmostEqual(
                        coarse,
                        value,
                        delta=0.05 if shape == "CC" or mode == "D" else 0.10,
                    )
        for n in (14, 28):
            self.assertAlmostEqual(
                results["CC", 70, n, "C"], results["CC", 70, n, "D"], delta=1e-8
            )
            self.assertLess(results["ET", 70, n, "A"], results["ET", 70, n, "B"])
            self.assertGreater(results["ET", 500, n, "A"], results["ET", 500, n, "B"])
