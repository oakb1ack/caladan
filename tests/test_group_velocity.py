import math
import unittest
from dataclasses import replace

import numpy as np
from scipy.constants import c
from stacks import liang_2011

import caladan as cal


def quadratic(distance):
    return [
        tuple(
            cal.PeriodicMode(label, vector, 100 + j + 2 * s + 3 * s**2, j, 0, 0)
            for j, (label, vector) in enumerate(zip("ABCD", np.eye(4), strict=True))
        )
        for s in distance
    ]


class GroupVelocityTests(unittest.TestCase):
    def test_unequal_spacing_and_reversal(self):
        s = np.array([0, 1, 3, 4, 9])
        path = np.outer(s, [0.6, 0.8])
        bands = quadratic(s)
        velocity = cal.group_velocity(path, bands)
        self.assertTrue(np.isnan(velocity[[0, -1]]).all())
        for column in velocity.T:
            np.testing.assert_allclose(column[1:-1], 2 + 6 * s[1:-1])
        backward = cal.group_velocity(path[::-1], bands[::-1])
        np.testing.assert_allclose(backward, -velocity[::-1])

    def test_tracking_across_a_change_in_frequency_rank(self):
        ref = cal.solve_bragg(liang_2011())
        matrix = np.diag([0, 1500, 5000, 6000])
        path = [(x, 0) for x in (0, 500, 1100, 2000)]
        bands = cal.solve_bands(matrix, ref, path)
        self.assertEqual(bands[-1][0].label, "B")
        velocity = cal.group_velocity(path, bands)
        np.testing.assert_allclose(velocity[1:-1, 0], c / ref.group_index, rtol=1e-10)
        np.testing.assert_allclose(velocity[1:-1, 1], -c / ref.group_index, rtol=1e-10)

    def test_corner_and_turnaround(self):
        for end in ([(2, 1), (2, 2)], [(1, 0), (0, 0)]):
            path = [(0, 0), (1, 0), (2, 0), *end]
            v = cal.group_velocity(path, quadratic(range(5)))
            self.assertTrue(np.isnan(v[2]).all())
            np.testing.assert_allclose(v[[1, 3], 0], [8, 20])

    def test_degenerate_and_ambiguous_samples_only_mask_affected_slopes(self):
        path = [(x, 0) for x in range(7)]
        for degenerate in (False, True):
            bands = quadratic(range(7))
            a, b, third, fourth = bands[3]
            if degenerate:
                b = replace(b, detuning=a.detuning, omega=a.omega)
            else:
                a = replace(a, amplitudes=np.array([1, 1, 0, 0]) / math.sqrt(2))
                b = replace(b, amplitudes=np.array([1, -1, 0, 0]) / math.sqrt(2))
            bands[3] = (a, b, third, fourth)
            v = cal.group_velocity(path, bands)
            self.assertTrue(np.isnan(v[2:5, :2]).all())
            self.assertTrue(np.isfinite(v[[1, 5]]).all())
            self.assertTrue(np.isfinite(v[1:-1, 2:]).all())

    def test_invalid_path(self):
        bands = quadratic(range(3))
        for path in (
            [(0, 0), (1, 0)],
            [(0, 0), (1, 0), (1, 0)],
            [(0, 0), (1, 0), (np.nan, 0)],
        ):
            with self.assertRaises(ValueError):
                cal.group_velocity(path, bands)
        with self.assertRaises(ValueError):
            cal.group_velocity([(0, 0), (1, 0), (2, 0)], [row[:2] for row in bands])
