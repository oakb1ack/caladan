import math
import unittest

import numpy as np
from scipy.constants import c
from scipy.integrate import dblquad

import caladan as cal


def triangle():
    a = 295e-9
    host = cal.Material("GaAs", 3.57)
    clad = cal.Material("cladding", 3.32)
    hole = cal.RightIsoscelesTriangle(a * math.sqrt(0.32), cal.Material("air", 1))
    return cal.Structure(
        cal.Lattice.square(a),
        [
            cal.Layer(host, 0.2 * a),
            cal.Layer(host, 0.4 * a, pattern=hole),
            cal.Layer(cal.Material("active", math.sqrt(12.8603)), 0.3 * a, active=True),
        ],
        lower=clad,
        upper=clad,
    )


class HigherTests(unittest.TestCase):
    def test_diagonal_order(self):
        guide = triangle()
        result = cal.solve_coupling(guide, cutoff=1)
        self.assertEqual(set(result.orders), {(1, 1), (1, -1), (-1, 1), (-1, -1)})
        ref = cal.solve_bragg(guide)
        k = ref.omega / c
        a = 295e-9
        beta = math.tau / a
        decay = math.sqrt(2 * beta**2 - k**2 * 10.865716)

        def kernel(y, x):
            field = ref.mode.field
            return (
                field(x * a)
                * field(y * a)
                * math.exp(-decay * a * (x - y))
                * a**2
                * k**2
                / decay
            )

        transverse = dblquad(kernel, 0.2, 0.6, 0.2, lambda x: x, epsabs=1e-13)[0]
        longitudinal = -ref.patterned_overlap / 10.865716
        source = guide.epsilon_fourier(1, 0, 1)
        for row, difference, response in [
            (0, (0, -1), longitudinal + transverse),
            (2, (-1, 0), longitudinal - transverse),
            (1, (-2, -1), longitudinal + transverse),
        ]:
            expected = (
                -(k**2)
                / (4 * beta)
                * source
                * guide.epsilon_fourier(1, *difference)
                * response
            )
            np.testing.assert_allclose(
                result.orders[1, 1][row, 0], expected, rtol=1e-10
            )

    def test_square_cutoff_convergence(self):
        matrices = []
        for d in (5, 10, 15):
            result = cal.solve_coupling(triangle(), cutoff=d)
            self.assertEqual(len(result.orders), (2 * d + 1) ** 2 - 5)
            matrices.append(result.higher)
        first, second = np.linalg.norm(np.diff(matrices, axis=0), axis=(1, 2))
        self.assertLess(second, first / 2)
        self.assertLess(second, 0.05 * np.linalg.norm(matrices[-1]))

    def test_coupling_without_higher_orders(self):
        terms = cal.Coupling(np.eye(4), np.zeros((4, 4)))
        self.assertEqual(terms.orders, {})
        np.testing.assert_array_equal(terms.higher, np.zeros((4, 4)))

    def test_disabled_and_invalid_cutoff(self):
        np.testing.assert_array_equal(
            cal.solve_coupling(triangle(), cutoff=0).higher, np.zeros((4, 4))
        )
        with self.assertRaisesRegex(ValueError, "cutoff"):
            cal.solve_coupling(triangle(), cutoff=-1)
