import math
import unittest

import numpy as np
from scipy.special import roots_legendre

import caladan as cal


class TriangleTests(unittest.TestCase):
    def test_translated_harmonics_against_area_quadrature(self):
        # Integrate vertical slices in units of the period, including a cell wrap.
        a = 295e-9
        air = cal.Material("air", 1)
        host = cal.Material("GaAs", 3.57)
        center = (0.41 * a, -0.23 * a)
        nodes, weights = roots_legendre(96)
        u = (nodes[:, None] + 1) / 2
        v = (nodes + 1) / 2
        for shape, side in [
            (cal.EquilateralTriangle, math.sqrt(0.64 / math.sqrt(3))),
            (cal.RightIsoscelesTriangle, math.sqrt(0.32)),
        ]:
            hole = shape(side * a, air, center)
            guide = cal.Structure(
                cal.Lattice.square(a), [cal.Layer(host, a, pattern=hole)]
            )
            if shape is cal.EquilateralTriangle:
                width = side * math.sqrt(3) / 2
                y = -0.23 + side * (1 - u) * (v - 0.5)
            else:
                width = side
                y = -0.23 + side * ((1 - u) * v - 1 / 3)
            x = 0.41 + width * (u - 1 / 3)
            area = width * side * (1 - u) * weights[:, None] * weights / 4
            for m, n in [
                (0, 0),
                (1, 0),
                (0, -2),
                (-3, 4),
                (11, -10),
                (-10, 11),
                (20, 20),
                (-20, 20),
            ]:
                with self.subTest(shape=shape, m=m, n=n):
                    integral = np.sum(area * np.exp(-2j * np.pi * (m * x + n * y)))
                    expected = (12.7449 if m == n == 0 else 0) - 11.7449 * integral
                    self.assertAlmostEqual(
                        guide.epsilon_fourier(0, m, n), expected, delta=2e-12
                    )

    def test_liang_indices_reverse_both_signs(self):
        self.assertEqual(cal.liang_indices(11, -10), (-11, 10))
        self.assertEqual(cal.liang_indices(*cal.liang_indices(-2, 3)), (-2, 3))

    def test_triangle_periodic_copies(self):
        air = cal.Material("air", 1)
        host = cal.Material("host", 2)
        for shape in (cal.EquilateralTriangle, cal.RightIsoscelesTriangle):
            layer = cal.Layer(host, 1, pattern=shape(1, air))
            cal.Structure(cal.Lattice.square(1), [layer])
            with self.assertRaisesRegex(ValueError, "overlap"):
                cal.Structure(cal.Lattice((1, 0), (3, 0.99)), [layer])
            with self.assertRaisesRegex(ValueError, "side"):
                shape(0, air)

    def test_overlap_is_invariant_under_basis_change(self):
        air = cal.Material("air", 1)
        host = cal.Material("host", 2)
        for shear in (0, 10, -10):
            lattice = cal.Lattice((1, 0), (shear, 1))
            with self.subTest(shear=shear):
                cal.Structure(
                    lattice,
                    [cal.Layer(host, 1, pattern=cal.EquilateralTriangle(0.9, air))],
                )
                with self.assertRaisesRegex(ValueError, "overlap"):
                    cal.Structure(
                        lattice,
                        [cal.Layer(host, 1, pattern=cal.EquilateralTriangle(1.1, air))],
                    )
