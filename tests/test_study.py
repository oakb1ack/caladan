import contextlib
import io
import unittest
from unittest import mock

import numpy as np

from examples.study import report
from examples.study.run import device, nominal, resonance

LIMITS = {
    "wavelength_nm": [998, 1002],
    "margin_per_cm": [4, None],
    "collected": [0.1, None],
}


def row(wavelength=1000.0, margin=5.0, collected=0.2, rank=0):
    values = wavelength, margin, collected
    return dict(zip(report.METRICS, values, strict=True)) | {"rank": rank}


class StudyTests(unittest.TestCase):
    def test_decisions(self):
        self.assertEqual(report.decide(5, 6, (4, None)), "pass")
        self.assertEqual(report.decide(4, 6, (4, None)), "pass")
        self.assertEqual(report.decide(3, 6, (4, None)), "uncertain")
        self.assertEqual(report.decide(2, 3, (4, None)), "fail")
        self.assertEqual(report.decide(1003, 1004, (998, 1002)), "fail")

    def test_yield_by_hand(self):
        devices = [
            row(),
            row(wavelength=1002.0),
            row(margin=3.9, collected=0.05),
            row(rank=1),
            row(rank="uncertain"),
            row(wavelength=1003.0, rank="uncertain"),
        ]
        self.assertEqual(
            report.broken(devices[2], LIMITS), ["margin_per_cm", "collected"]
        )
        low, high = report.yields(devices, LIMITS)
        self.assertAlmostEqual(low, 2 / 6)
        self.assertAlmostEqual(high, 3 / 6)

    def test_a_common_error_makes_the_yield_uncertain(self):
        margins = {"wavelength_nm": 0.1, "margin_per_cm": 2, "collected": 0}
        devices = [row(margin=7.0), row(margin=5.0), row(margin=1.0)]
        low, high = report.yields(devices, LIMITS, margins)
        self.assertAlmostEqual(low, 1 / 3)
        self.assertAlmostEqual(high, 2 / 3)

    def test_film_deviation_keeps_the_total_thickness(self):
        a, b = nominal(195, 135).layers, device(195, 139, 0, 175).layers
        shifts = [(y.thickness - x.thickness) * 1e9 for x, y in zip(a, b, strict=True)]
        np.testing.assert_allclose(shifts, [0, 4, -4], atol=1e-9)

    def test_two_close_poles(self):
        near, far = 0.296 - 8e-5j, 0.2956 - 1.4e-5j

        def response(f):
            return 1 / (f - near) + 0.05 / (f - far) + 2 + 30 * f

        found, error = resonance(response, 0.29597, 3e-4, 4)
        self.assertLess(abs(found - near), 1e-9)
        self.assertLess(error, 1e-6)

    def test_replay_runs_no_solver(self):
        output = io.StringIO()
        with (
            mock.patch("caladan.solve_coupling", side_effect=AssertionError),
            mock.patch("sys.argv", ["report"]),
            contextlib.redirect_stdout(output),
        ):
            report.main()
        self.assertIn("No solver runs", output.getvalue())
        self.assertEqual(
            [name for name, *_ in report.decisions(report.load())],
            ["wavelength_nm", "margin_per_cm", "collected", "feature_nm", "yield"],
        )


if __name__ == "__main__":
    unittest.main()
