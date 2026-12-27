import math
import unittest

import numpy as np

import caladan as cal
from examples.polarization_winding import square, winding


def linear(angle):
    return cal.Stokes(
        np.ones_like(angle), np.cos(2 * angle), np.sin(2 * angle), np.zeros_like(angle)
    )


class WindingTests(unittest.TestCase):
    def test_axis_turns_across_branch_cut(self):
        for count in (12, 24, 48):
            azimuth = math.tau * np.arange(count) / count
            for turns in (1, 0, 0.5):
                angle = turns * azimuth
                self.assertEqual(winding(linear(angle)), turns)
                self.assertEqual(winding(linear(angle[::-1])), -turns)

    def test_square_refinement(self):
        angles = np.radians(np.linspace(-2, 2, 201))
        for stride in (8, 4, 2, 1):
            y, x = square(angles, stride)
            self.assertEqual(len(set(zip(x, y, strict=True))), 160 // stride)
            radial = np.arctan2(angles[y], angles[x])
            self.assertEqual(winding(linear(radial)), 1)

    def test_dark_or_circular_sample(self):
        for intensity in (0, 1):
            contour = linear(np.zeros(8))
            contour.s0[3] = contour.s3[3] = intensity
            contour.s1[3] = 0
            with self.assertRaisesRegex(ValueError, "undefined"):
                winding(contour)

    def test_undersampled_radial_texture(self):
        with self.assertRaisesRegex(ValueError, "refine"):
            winding(linear(np.arange(4) * math.pi / 2))
