import math
import unittest
from dataclasses import replace

import numpy as np
from test_stokes import beam


class TiltedTests(unittest.TestCase):
    def test_uniform_and_on_axis(self):
        field = beam(1, 0)
        angle = 0.2
        solid = math.tau * (1 - math.cos(angle))
        self.assertAlmostEqual(
            field.power_fraction(angle, axis=(0.3, -0.2)), solid, places=12
        )
        self.assertEqual(
            field.power_fraction(angle, axis=(0, 0)), field.power_fraction(angle)
        )

    def test_mirrored_lobes_on_both_surfaces(self):
        angle = 0.21
        for side in ("upper", "lower"):
            for sign in (-1, 1):
                axis = (sign * 0.28, -0.24)
                x, y = np.tan(axis)
                # Why: The vector integral of the unit ray over a cap equals
                # Why: the cap axis times the projected disk area.
                projection = (sign * 0.6 * x - 0.35 * y) / math.sqrt(1 + x * x + y * y)
                expected = (
                    math.tau * (1 - math.cos(angle))
                    + math.pi * math.sin(angle) ** 2 * projection
                )
                errors = []
                for n in (17, 33, 65):
                    field = beam(1, 0, side, n)
                    tx, ty = np.meshgrid(np.tan(field.theta_x), np.tan(field.theta_y))
                    scale = np.sqrt(
                        1 + (sign * 0.6 * tx - 0.35 * ty) / np.sqrt(1 + tx**2 + ty**2)
                    )
                    lobe = replace(
                        field, x=field.x * scale, y=field.y * scale, z=field.z * scale
                    )
                    found = lobe.power_fraction(angle, axis=axis)
                    errors.append(abs(found - expected))
                    self.assertGreater(
                        found, lobe.power_fraction(angle, axis=(-axis[0], axis[1]))
                    )
                self.assertTrue(np.all(np.diff(errors) < 0))
                self.assertLess(errors[-1], 1e-9)

    def test_window_must_contain_the_whole_cone(self):
        field = beam(1, 0)
        for axis in ((0.41, 0), (0, -0.41), (0.39, 0.39), (math.nan, 0), (math.pi, 0)):
            with self.assertRaises(ValueError):
                field.power_fraction(0.2, axis=axis)
        with self.assertRaises(ValueError):
            field.power_fraction(axis=(0.1, 0))
