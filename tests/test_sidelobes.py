import math
import unittest
from dataclasses import replace

import numpy as np
from scipy.optimize import brentq
from test_stokes import beam


def sampled(field, amplitude):
    return replace(
        field, x=field.x * amplitude, y=field.y * amplitude, z=field.z * amplitude
    )


class SidelobeTests(unittest.TestCase):
    def test_rectangular_aperture(self):
        # Why: The first sidelobe of sin(u)/u peaks where u cos(u) = sin(u).
        peak = brentq(lambda u: u * math.cos(u) - math.sin(u), math.pi, 1.5 * math.pi)
        expected = -20 * math.log10(abs(math.sin(peak) / peak))
        errors = []
        for n in (25, 49, 97):
            field = beam(1, 0, n=n)
            x, y = np.meshgrid(np.sin(field.theta_x), np.sin(field.theta_y))
            x, y = x / 0.2, y / 0.25
            aperture = sampled(field, np.sinc(x) * np.sinc(y))
            main = (abs(x) < 1) & (abs(y) < 1)
            errors.append(abs(aperture.sidelobe_suppression(main) - expected))
        self.assertTrue(np.all(np.diff(errors) < 0))
        self.assertLess(errors[-1], 0.01)

    def test_two_equal_peaks_and_truncated_window(self):
        field = beam(1, 0, n=17)
        main = np.zeros((17, 17), bool)
        main[:, :8] = True
        amplitude = np.zeros_like(main, dtype=float)
        amplitude[8, 4] = 1
        self.assertEqual(sampled(field, amplitude).sidelobe_suppression(main), math.inf)
        amplitude[8, 12] = 1
        self.assertAlmostEqual(sampled(field, amplitude).sidelobe_suppression(main), 0)
        amplitude[8, -1] = 2
        with self.assertWarnsRegex(UserWarning, "boundary"):
            found = sampled(field, amplitude).sidelobe_suppression(main)
        self.assertAlmostEqual(found, -10 * math.log10(4))

    def test_invalid_regions_and_darkness(self):
        field = beam(1, 0)
        for mask in (
            np.ones((2, 2), bool),
            field.intensity,
            field.intensity > 0,
            field.intensity < 0,
        ):
            with self.assertRaises(ValueError):
                field.sidelobe_suppression(mask)
        main = np.eye(33, dtype=bool)
        with self.assertRaises(ValueError):
            beam(0, 0).sidelobe_suppression(main)
