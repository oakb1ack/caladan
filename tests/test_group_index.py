import unittest

from benchmarks.__main__ import HERE
from benchmarks.group_index import run
from benchmarks.records import table


class GroupIndexTests(unittest.TestCase):
    def test_permittivity_slope(self):
        step = 1e-5
        for name in run.LAWS:
            low, high = (
                run.permittivity(name, 1e-6 / (1 + s))[0] for s in (-step, step)
            )
            slope = run.permittivity(name, 1e-6)[1]
            self.assertAlmostEqual((high - low) / (2 * step), slope, delta=1e-8)

    def test_reference_and_solver_agree(self):
        rows = [dict(zip(run.FIELDS, row, strict=True)) for row in run.rows()]
        for old, new in zip(table(HERE / "group_index/results.csv"), rows, strict=True):
            for name in ("phase_index", "group_index"):
                self.assertAlmostEqual(float(new[name]), float(old[name]), delta=1e-9)
        for row in rows:
            if row["method"] == "caladan":
                with self.subTest(indices=row["indices"], mode=row["mode"]):
                    self.assertLess(abs(float(row["phase_error"])), 1e-12)
                    self.assertLess(abs(float(row["group_error"])), 1e-9)

    def test_differences_converge(self):
        rows = table(HERE / "group_index/results.csv")
        for indices in ("dispersive", "frozen"):
            for mode in ("0", "1"):
                errors = {
                    row["step"]: abs(float(row["group_error"]))
                    for row in rows
                    if (row["indices"], row["mode"], row["method"])
                    == (indices, mode, "difference")
                }
                ratio = errors["0.01"] / errors["0.005"]
                self.assertAlmostEqual(ratio, 4, delta=0.1)
                self.assertLess(errors["0.0001"], 1e-8)


if __name__ == "__main__":
    unittest.main()
