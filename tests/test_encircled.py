import math
import unittest
from dataclasses import replace

import numpy as np
from test_stokes import beam


class EncircledTests(unittest.TestCase):
    def test_uniform_solid_angle(self):
        field = replace(beam(1, 0), peak=math.nan)
        for fraction in (0, 0.1, 0.5, 0.9, 1):
            expected = 2 * math.asin(math.sqrt(fraction) * math.sin(0.25))
            self.assertAlmostEqual(field.encircled_angle(fraction, 0.5), expected)

    def test_ring_converges(self):
        # Why: u is proportional to solid angle. The integral of u exp(-u)
        # Why: from zero to u is 1 - (1 + u) exp(-u).
        reference = 0.5
        width = (1 - math.cos(reference)) / 5
        fractions = [
            (1 - (1 + u) * math.exp(-u)) / (1 - 6 * math.exp(-5)) for u in (1, 2, 3)
        ]
        expected = np.arccos(1 - width * np.arange(1, 4))
        errors = []
        for n in (17, 33, 65):
            field = beam(1, 0, n=n)
            tx, ty = np.meshgrid(np.tan(field.theta_x), np.tan(field.theta_y))
            u = (1 - 1 / np.sqrt(1 + tx**2 + ty**2)) / width
            scale = np.sqrt(u * np.exp(-u))
            ring = replace(
                field, x=field.x * scale, y=field.y * scale, z=field.z * scale
            )
            angles = [ring.encircled_angle(f, reference) for f in fractions]
            self.assertTrue(np.all(np.diff(angles) > 0))
            errors.append(max(abs(angles - expected)))
        self.assertTrue(np.all(np.diff(errors) < 0))
        self.assertLess(errors[-1], 1e-6)

    def test_invalid_cone_or_share(self):
        for fraction, reference in (
            (-0.1, 0.5),
            (1.1, 0.5),
            (math.nan, 0.5),
            (0, 0.7),
            (1, 0),
        ):
            with self.assertRaises(ValueError):
                beam(1, 0).encircled_angle(fraction, reference)
        with self.assertRaises(ValueError):
            beam(0, 0).encircled_angle(0.5, 0.4)
