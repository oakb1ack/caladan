import math
import unittest

import numpy as np

from benchmarks.__main__ import HERE
from benchmarks.beam_steering import run
from benchmarks.records import table


class BeamSteeringTests(unittest.TestCase):
    def test_reference_is_the_transform_of_the_aperture(self):
        steer = run.cosines(*np.radians((3, -1.5)))
        nodes, weights = np.polynomial.legendre.leggauss(80)

        def direct(theta_x, theta_y):
            s = run.cosines(theta_x, theta_y)
            total = 1.0
            for a, b, side in zip(s, steer, run.SIDES, strict=True):
                phase = np.exp(1j * run.K * (b - a) * nodes * side / 2)
                total *= abs(weights @ phase / 2) ** 2
            # Reference: Jackson, Eq. 10.109, gives |n × y|² for a field along x.
            return total * (1 - s[1] ** 2)

        for x, y in ((3, -1.5), (3.2, -1.4), (2.5, -1)):
            angles = np.radians((x, y))
            self.assertAlmostEqual(run.intensity(*angles, steer), direct(*angles))
        peak, widths = run.reference(steer)
        top = run.intensity(*peak, steer)
        for step in np.radians(((1e-3, 0), (-1e-3, 0), (0, 1e-3), (0, -1e-3))):
            self.assertLess(run.intensity(*(peak + step), steer), top)
        # Reference: The half-maximum width of sinc² is 0.8859 λ/L at small angles.
        small = 0.88589 * run.WAVELENGTH / run.SIDES[0]
        self.assertAlmostEqual(widths[0] / small, 1, delta=5e-3)

    def test_recorded_errors_converge(self):
        rows = table(HERE / "beam_steering/results.csv")

        def column(study, name):
            return np.array([float(r[name]) for r in rows if r["study"] == study])

        for axis, target in (("x", -8), ("y", 6)):
            shift = column("cells", f"peak_error_{axis}")[-3:]
            cells = column("cells", "cells")[-3:]
            np.testing.assert_allclose(shift * cells**2 / -target, 1, atol=0.05)
            errors = column("angles", f"width_error_{axis}")
            self.assertTrue(np.all(errors[:-1] > 2 * errors[1:]))
            self.assertLess(abs(column("ramp", f"peak_error_{axis}")).max(), 2e-4)

    def test_signs_on_both_surfaces(self):
        for target in ((2, 0), (0, -2), (3, -1.5)):
            for surface in ("upper", "lower"):
                row = run.case("ramp", surface, target, 128, 16)
                np.testing.assert_allclose(
                    [float(v) for v in row[6:8]], target, atol=1e-3
                )
        self.assertTrue(math.isclose(run.K * run.WAVELENGTH, math.tau))


if __name__ == "__main__":
    unittest.main()
