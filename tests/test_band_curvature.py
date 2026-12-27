import unittest

import numpy as np
from scipy.constants import c
from stacks import liang_2011

import caladan as cal
from benchmarks.size_scaling import scaling


class BandCurvatureTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.guide = liang_2011()
        cls.ref = cal.solve_bragg(cls.guide)

    def test_rotated_quadratic_limit(self):
        # Why: Couple Rx to Ry with strength g. The upper eigenvalue is
        # Why: (x+y)/2 + sqrt(g²+(x-y)²/4) for stretches x and y. Its quadratic
        # Why: terms are (kx²+ky²)/(4β) + (kx-ky)²/(8g).
        g = 1e5
        matrix = np.diag([0, 3 * g, 0, 4 * g])
        matrix[0, 2] = matrix[2, 0] = g
        expected = np.eye(2) / (2 * self.ref.mode.beta) + np.array(
            [[1, -1], [-1, 1]]
        ) / (4 * g)
        expected *= c / self.ref.group_index
        errors = []
        for step in (4000, 2000, 1000):
            result = cal.band_curvature(matrix, self.ref, 1, step=step)
            errors.append(np.linalg.norm(result - expected))
        np.testing.assert_allclose(result, expected, rtol=6e-5)
        np.testing.assert_allclose(np.array(errors[:-1]) / errors[1:], 4, rtol=0.01)

    def test_fourfold_symmetry(self):
        terms = cal.solve_coupling(self.guide, cutoff=5)
        h = cal.band_curvature(terms, self.ref, 0, step=2000)
        # Why: The perturbation benchmark uses only linear stretches. The
        # Why: transverse quadratic stretch adds 1/(2β) to the mean curvature.
        mode = cal.solve_periodic(terms, self.ref)[0]
        mean = scaling.curvature(terms, mode).real + 0.5 / self.ref.mode.beta
        expected = mean * c / self.ref.group_index
        np.testing.assert_allclose(h[0, 0], expected, rtol=2e-5)
        np.testing.assert_allclose(h, np.eye(2) * h[0, 0], atol=1e-6)
        with self.assertRaisesRegex(ValueError, "degenerate"):
            cal.band_curvature(terms, self.ref, 2, step=2000)

    def test_follow_field_across_frequency_reordering(self):
        matrix = np.diag([0, 100, 5000, 6000])
        h = cal.band_curvature(matrix, self.ref, 0, step=1000)
        expected = c / (self.ref.group_index * self.ref.mode.beta)
        np.testing.assert_allclose(h, np.diag([0, expected]), atol=1e-7)

    def test_degenerate_sample(self):
        with self.assertRaisesRegex(ValueError, "degenerate"):
            cal.band_curvature(np.diag([0, 2000, 5000, 6000]), self.ref, 0, step=1000)

    def test_ambiguous_nonorthogonal_modes(self):
        matrix = np.diag([0, 10000, 20000, 30000])
        # Why: At +kx the diagonal gap is 8000. The second eigenvector then
        # Why: has exactly half or more of its power along the first.
        for coupling in (8000, 20000):
            matrix[0, 1] = coupling
            with self.assertRaisesRegex(ValueError, "ambiguous"):
                cal.band_curvature(matrix, self.ref, 0, step=1000)

    def test_invalid_inputs(self):
        for band, step in [(-1, 100), (4, 100), (0, 0), (0, np.nan)]:
            with self.assertRaises(ValueError):
                cal.band_curvature(np.eye(4), self.ref, band, step=step)
