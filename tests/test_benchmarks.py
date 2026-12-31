import io
import json
import unittest
from contextlib import redirect_stderr, redirect_stdout
from dataclasses import replace
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch

import numpy as np

from benchmarks.__main__ import EXTERNAL, HERE, Record, compare, main, records
from benchmarks.records import table


def page(name):
    """Return the write-up of a benchmark on one line."""
    return " ".join((HERE / name / "README.md").read_text(encoding="utf-8").split())


def rows(path, **values):
    """Return the recorded rows whose columns have the given values."""
    return [
        row
        for row in table(HERE / path)
        if all(row[name] == value for name, value in values.items())
    ]


def column(data, name):
    return np.array([float(row[name]) for row in data])


class CompareTests(unittest.TestCase):
    def compare(self, current, recorded, limit=(1e-3, 0.0)):
        record = Record("x.csv", list, ("case",), {"value": limit}, solver="solver")
        data = (
            [{"solver": s, "case": c, "value": v} for s, c, v in values]
            for values in (current, recorded)
        )
        return compare(record, *data)

    def test_largest_change_decides(self):
        old = [("caladan", "a", "1"), ("caladan", "b", "2")]
        new = [("caladan", "a", "1.0005"), ("caladan", "b", "2.002")]
        (change,) = self.compare(new, old)
        self.assertEqual((change.case, change.exceeds), ("b", True))
        self.assertAlmostEqual(change.change, 2e-3)
        (change,) = self.compare(new, old, (0.0, 1e-2))
        self.assertFalse(change.exceeds)

    def test_values_without_a_finite_difference(self):
        for new, old, exceeds in (
            ("inf", "inf", False),
            ("5", "inf", True),
            ("inf", "5", True),
            ("nan", "5", True),
            ("", "5", True),
            ("0", "0", False),
            ("1", "0", True),
        ):
            with self.subTest(new=new, old=old):
                (change,) = self.compare(
                    [("caladan", "a", new)], [("caladan", "a", old)], (0.0, 1e-2)
                )
                self.assertIs(change.exceeds, exceeds)

    def test_missing_rows_and_other_solvers(self):
        ours = ("caladan", "a", "1")
        (change,) = self.compare([ours], [ours, ("meep", "b", "2")])
        self.assertFalse(change.exceeds)
        with self.assertRaisesRegex(ValueError, "rows differ"):
            self.compare([ours], [ours, ("caladan", "b", "2")])
        with self.assertRaisesRegex(ValueError, "do not identify"):
            self.compare([ours, ours], [ours])

    def run_main(self, *names):
        output = io.StringIO()
        with redirect_stdout(output), redirect_stderr(io.StringIO()):
            code = main(names)
        return code, output.getvalue()

    def test_command(self):
        code, output = self.run_main("liang_2011", "liu_2012")
        self.assertEqual(code, 0, output)
        self.assertIn("0.2922", output)
        self.assertIn("liu_2012 uses recorded reference data from S4", output)
        with self.assertRaises(SystemExit), redirect_stderr(io.StringIO()):
            main(["unknown"])

    def test_json_comparison(self):
        for value, failed in (("1", False), ("2", True), ("nan", True), ("inf", True)):
            row = {"case": "A", "value": value}
            record = Record(
                "x.csv", lambda row=row: [row], ("case",), {"value": (0.1, 0)}
            )
            with (
                self.subTest(value=value),
                TemporaryDirectory() as directory,
                patch("benchmarks.__main__.records", return_value=[record]),
                patch("benchmarks.__main__.table", return_value=[dict(row, value="1")]),
            ):
                path = Path(directory) / "report.json"
                expected = self.run_main()
                self.assertEqual(self.run_main("--json", str(path)), expected)
                self.assertEqual(expected[0], int(failed))
                report = json.loads(path.read_text(), parse_constant=self.fail)
                self.assertIs(report["failed"], failed)
                (change,) = report["changes"]
                self.assertEqual(change["current"], value)
                self.assertEqual(change["failed"], failed)
                if value in ("nan", "inf"):
                    self.assertEqual(change["change"], value)

    def test_json_path_is_checked_before_computing(self):
        def compute():
            self.fail("computed before checking the path")

        record = Record("x.csv", compute, ("case",), {})
        with (
            TemporaryDirectory() as directory,
            patch("benchmarks.__main__.records", return_value=[record]),
        ):
            old = Path(directory) / "old.json"
            old.write_text("kept")
            for path in (old, Path(directory) / "missing" / "new.json"):
                with self.subTest(path=path.name), self.assertRaises(SystemExit):
                    self.run_main("--json", str(path))
            self.assertEqual(old.read_text(), "kept")

    def test_json_comparison_error(self):
        record = Record("x.csv", list, ("case",), {})
        with (
            TemporaryDirectory() as directory,
            patch("benchmarks.__main__.records", return_value=[record]),
            patch("benchmarks.__main__.table", return_value=[{"case": "A"}]),
        ):
            path = Path(directory) / "report.json"
            self.assertEqual(self.run_main("--json", str(path))[0], 1)
            report = json.loads(path.read_text())
            self.assertIn("x.csv: rows differ", report["errors"][0])
            self.assertTrue(report["failed"])

    def test_list_uses_registry_without_computing(self):
        available = records()

        def unexpected_compute():
            self.fail("--list must not compute benchmarks")

        listing = [replace(record, compute=unexpected_compute) for record in available]
        with patch("benchmarks.__main__.records", return_value=listing):
            code, output = self.run_main("--list")
            self.assertEqual(code, 0)
            listed = output.splitlines()
            self.assertEqual(
                {line.strip() for line in listed if line.startswith("  ")},
                {record.path for record in available},
            )
            for group in {record.path.split("/")[0] for record in available}:
                annotation = (
                    f" (uses recorded reference data from {EXTERNAL[group]})"
                    if group in EXTERNAL
                    else ""
                )
                self.assertIn(group + annotation, listed)
            code, output = self.run_main("--list", "liu_2012/resonance.csv")
            self.assertEqual(code, 0)
            self.assertEqual(
                output.splitlines(),
                [
                    "liu_2012 (uses recorded reference data from S4 and Meep)",
                    "  liu_2012/resonance.csv",
                ],
            )
            for args in (
                ("--list", "unknown"),
                ("--list", "--checkpoint-dir", "unused"),
                ("--list", "--manifest", "unused.json"),
                ("--list", "--json", "unused.json"),
            ):
                with self.subTest(args=args), self.assertRaises(SystemExit):
                    self.run_main(*args)

    def test_every_limited_column_is_recorded(self):
        for record in records():
            with self.subTest(path=record.path):
                recorded = table(HERE / record.path)
                self.assertLessEqual({*record.keys, *record.limits}, set(recorded[0]))


class PageTests(unittest.TestCase):
    """Compute the main claims of the benchmark pages from the recorded data."""

    def test_liang(self):
        fill = rows("liang_2011/results.csv", study="fill")
        self.assertIn(
            f"All {len(fill)} points of the fill-factor sweep agree", page("liang_2011")
        )
        for name in ("frequency", "loss_cm_inv"):
            error = abs(column(fill, f"error_{name}"))
            self.assertTrue(np.all(error <= column(fill, f"uncertainty_{name}")))
        table_2 = rows("liang_2012/thresholds.csv", length_um="70", sections="14")
        errors = {
            pair: abs(
                column([r for r in table_2 if r["mode"] in pair], "table_2_error")
            )
            for pair in ("AB", "CD")
        }
        self.assertIn("Modes A and B agree within 0.01", page("liang_2012"))
        self.assertLess(errors["AB"].max(), 0.01)
        self.assertIn("Modes C and D do not", page("liang_2012"))
        self.assertGreater(errors["CD"].min(), 0.01)

    def test_wenzel(self):
        text = page("wenzel_2025")
        errors = []
        for feature in ("air", "InGaP"):
            data = [
                r
                for r in rows("wenzel_2025/results.csv", feature=feature)
                if r["setting"] == "default" and "from" in r["quantity"]
            ]
            paper, ours = (
                column(data, f"{name}_real") + 1j * column(data, f"{name}_imag")
                for name in ("paper", "caladan")
            )
            errors.append(f"{abs(ours - paper).max() / abs(paper).max():.1%}")
        self.assertIn(f"{errors[0]} and {errors[1]} of the largest entry", text)
        # Reference: Table III, for a side of 500 µm.
        for feature, gain, current in (("air", 22.3, 0.65), ("InGaP", 27.1, 1.12)):
            (row,) = rows(
                "wenzel_2025/thresholds.csv",
                feature=feature,
                matrix="caladan",
                length_um="500",
            )
            for value, places in ((gain, 1), (current, 3)):
                name = "gain_per_cm" if places == 1 else "current_a"
                self.assertIn(f"| {value} | {float(row[name]):.{places}f} |", text)
            self.assertAlmostEqual(float(row["gain_per_cm"]) / gain, 1, delta=0.02)
            self.assertAlmostEqual(float(row["current_a"]) / current, 1, delta=0.03)

    def test_zhang(self):
        text = page("size_scaling")
        self.assertIn("edge loss falls as L⁻³", text)
        self.assertIn("infinite-lattice value as L⁻²", text)
        last = rows("size_scaling/losses.csv", sections="80", size_periods="16000")
        for name, law in (("edge", -3), ("surface", -2)):
            exponents = column(last, f"{name}_exponent")
            np.testing.assert_allclose(exponents, law, atol=0.005)
            ratios = column(rows("size_scaling/curvature.csv"), f"{name}_ratio")
            np.testing.assert_allclose(ratios, 1, atol=0.005)

    def test_fan(self):
        def quality(radius):
            q = [
                column(
                    rows(
                        "fan_2002/results.csv",
                        source=source,
                        setting=setting,
                        radius=radius,
                        branch="doublet_x",
                    ),
                    "q",
                )[0]
                for source, setting in (("caladan", "15"), ("meep", "40"))
            ]
            return q[0] / q[1]

        small = [
            row
            for row in rows("fan_2002/results.csv", source="caladan", setting="15")
            if float(row["radius"]) <= 0.15 and row["branch"][:3] in ("dou", "sin")
        ]
        text = page("fan_2002")
        self.assertIn("within 0.0006 of Meep in ωa/(2πc) up to r/a = 0.15", text)
        self.assertLess(abs(column(small, "error_meep")).max(), 0.0006)
        self.assertIn("within 1% at r/a = 0.05 and 0.1", text)
        for radius in ("0.05", "0.1"):
            self.assertAlmostEqual(quality(radius), 1, delta=0.01)
        low = [f"{1 - quality(radius):.0%}" for radius in ("0.15", "0.2")]
        self.assertIn(f"{low[0]} too low at 0.15 and {low[1]} at 0.2", text)

    def test_rcwa(self):
        rcwa, ours = (
            column(rows("rcwa/surface.csv", solver=solver, setting=setting), "q")
            for solver, setting in (("grcwa", "101"), ("caladan", "layered"))
        )
        ratio = rcwa / ours
        text = page("rcwa")
        self.assertIn(f"at most {ratio.max():.1f} times with it", text)
        changes = [q[1:].max() / q[1:].min() for q in (rcwa, ours)]
        self.assertIn(
            f"factor of {changes[0]:.1f} in RCWA and {changes[1]:.1f} in Caladan", text
        )


if __name__ == "__main__":
    unittest.main()
