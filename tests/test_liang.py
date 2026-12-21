import csv
import io
import subprocess
import sys
import unittest
from pathlib import Path


class LiangTests(unittest.TestCase):
    def test_benchmark(self):
        script = Path(__file__).parents[1] / "examples" / "liang_2011.py"
        output = subprocess.check_output([sys.executable, str(script)], text=True)
        rows = list(csv.DictReader(io.StringIO(output)))
        self.assertEqual(len(rows), 26)
        sweep = {
            (r["shape"], float(r["fraction"]), r["mode"]): r
            for r in rows
            if r["study"] == "fill"
        }
        self.assertEqual(
            set(sweep),
            {
                (s, f, m)
                for s in ("CC", "ET", "RIT")
                for f in (0.10, 0.16, 0.22)
                for m in "AB"
            },
        )
        for (shape, _, _), row in sweep.items():
            self.assertEqual(row["cutoff"], "10")
            if shape == "CC":
                self.assertAlmostEqual(float(row["loss_cm_inv"]), 0, delta=1e-8)
        # Reference: Liang 2011, Figs. 7(c) and 8(c), filled blue marker.
        a = sweep["RIT", 0.16, "A"]
        self.assertAlmostEqual(float(a["cwt_frequency"]), 0.2958, delta=0.0002)
        self.assertAlmostEqual(float(a["cwt_loss_cm_inv"]), 122, delta=6)
        for row in rows:
            if row["cutoff"] == "15":
                continue
            for quantity in ("frequency", "loss_cm_inv"):
                error = float(row[quantity]) - float(row["cwt_" + quantity])
                self.assertAlmostEqual(float(row["error_" + quantity]), error)
                if row["study"] == "fill" or quantity == "loss_cm_inv":
                    self.assertLessEqual(
                        abs(error), float(row["uncertainty_" + quantity])
                    )
        for mode in "AB":
            cutoff = {
                int(r["cutoff"]): r
                for r in rows
                if r["study"] == "cutoff" and r["mode"] == mode
            }
            self.assertEqual(set(cutoff), {5, 10, 12, 15})
            self.assertEqual(cutoff[15]["error_frequency"], "")
            self.assertEqual(cutoff[15]["cwt_loss_cm_inv"], "")
            self.assertEqual(
                cutoff[10]["frequency"], sweep["RIT", 0.16, mode]["frequency"]
            )
            f5, f10, f15 = (float(cutoff[d]["frequency"]) for d in (5, 10, 15))
            self.assertLess(abs(f15 - f10), abs(f10 - f5))
            # Why: Compare changes independently of the Fig. 6 frequency offset.
            self.assertAlmostEqual(
                f10 - f5, 0.00011 if mode == "A" else 0.00014, delta=0.00006
            )
            change = float(cutoff[10]["loss_cm_inv"]) - float(cutoff[5]["loss_cm_inv"])
            self.assertGreater(change if mode == "A" else -change, 1)
