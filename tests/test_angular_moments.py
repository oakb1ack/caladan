import math
import unittest
from dataclasses import replace

import numpy as np
from test_stokes import beam


def gaussian(n, widths, angle, center):
    field = beam(1, 0, n=n)
    x, y = np.meshgrid(field.theta_x, field.theta_y)
    tx, ty = np.tan(x), np.tan(y)
    # Why: Specify a Gaussian per unit angular area. Convert to power per
    # Why: steradian using the Jacobian of the normalized ray (tx, ty, 1).
    solid = (1 + tx**2) * (1 + ty**2) / (1 + tx**2 + ty**2) ** 1.5
    dx, dy = x - center[0], y - center[1]
    u = dx * math.cos(angle) + dy * math.sin(angle)
    v = dy * math.cos(angle) - dx * math.sin(angle)
    scale = np.exp(-0.25 * ((u / widths[0]) ** 2 + (v / widths[1]) ** 2)) / np.sqrt(
        solid
    )
    return replace(field, x=field.x * scale, y=field.y * scale, z=field.z * scale)


class MomentTests(unittest.TestCase):
    def test_rotated_gaussian(self):
        center, widths = (0.036, -0.052), (0.08, 0.035)
        angle = -math.pi / 4
        mean = (widths[0] ** 2 + widths[1] ** 2) / 2
        cross = (widths[1] ** 2 - widths[0] ** 2) / 2
        expected = [[mean, cross], [cross, mean]]
        errors = []
        for n in (17, 25, 49):
            result = gaussian(n, widths, angle, center).angular_moments()
            errors.append(np.linalg.norm(result.covariance - expected))
        self.assertTrue(np.all(np.diff(errors) < 0))
        np.testing.assert_allclose(result.centroid, center, atol=1e-10)
        np.testing.assert_allclose(result.covariance, expected, atol=1e-10)
        np.testing.assert_allclose(result.widths, widths, atol=1e-10)
        self.assertAlmostEqual(result.orientation, angle % math.pi, places=9)

    def test_circular_and_dark(self):
        field = gaussian(49, (0.06, 0.06), 0, (0, 0))
        self.assertTrue(math.isnan(field.angular_moments().orientation))
        with self.assertRaises(ValueError):
            beam(0, 0).angular_moments()
