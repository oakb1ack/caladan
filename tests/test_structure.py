import math
import unittest

import caladan as cal


class StructureTests(unittest.TestCase):
    def setUp(self):
        self.host = cal.Material(name="host", n=2.0)
        self.air = cal.Material("air", 1.0)
        self.period = 400e-9
        self.lattice = cal.Lattice.square(period=self.period)

    def patterned(self, x=0.0):
        hole = cal.Circle(self.period / 4, self.air, center=(x, 0))
        return cal.Layer(self.host, 100e-9, pattern=hole, active=True)

    def test_uniform_complex_layer(self):
        mat = cal.Material("film", 2 + 0.1j)
        s = cal.Structure(self.lattice, [cal.Layer(mat, 10e-9)])
        self.assertEqual(s.epsilon_fourier(0, 0, 0), (2 + 0.1j) ** 2)
        self.assertEqual(s.epsilon_fourier(0, 1, 0), 0)
        with self.assertRaises(IndexError):
            s.epsilon_fourier(1, 0, 0)

    def test_circle_average_and_translation(self):
        s = cal.Structure(
            self.lattice, [self.patterned(), self.patterned(self.period / 4)]
        )
        self.assertAlmostEqual(s.epsilon_fourier(0, 0, 0), 4 - 3 * math.pi / 16)
        # Reference: At radius a/4, J1(pi/2) = 0.5668240889058739.
        first = -0.75 * 0.5668240889058739
        self.assertAlmostEqual(s.epsilon_fourier(0, 1, 0), first, places=13)
        self.assertAlmostEqual(s.epsilon_fourier(1, 1, 0), -1j * first, places=13)
        self.assertAlmostEqual(s.epsilon_fourier(1, -1, 0), 1j * first, places=13)

    def test_structure_owns_snapshot(self):
        layers = [self.patterned()]
        s = cal.Structure(self.lattice, layers)
        layers.clear()
        self.assertTrue(s.layers[0].active)
        self.assertEqual(s.layers[0].pattern.material.name, "air")
        with self.assertRaises(AttributeError):
            s.layers[0].thickness = 1

    def test_invalid_geometry(self):
        with self.assertRaises(ValueError):
            cal.Lattice((1, 2), (2, 4))
        with self.assertRaises(ValueError):
            cal.Layer(self.host, math.nan)
        with self.assertRaises(ValueError):
            cal.Material("invalid", complex(1, math.inf))
        with self.assertRaises(ValueError):
            cal.Structure(self.lattice, [])
        with self.assertRaisesRegex(ValueError, "overlap"):
            cal.Structure(cal.Lattice((1e-6, 0), (2e-6, 1e-7)), [self.patterned()])

    def test_dual_basis_for_both_orientations(self):
        for lattice in (
            cal.Lattice.triangular(self.period),
            cal.Lattice.rectangular(self.period, 2 * self.period),
            cal.Lattice((1, 2), (2, 1)),
        ):
            for i, a in enumerate((lattice.a1, lattice.a2)):
                for j, b in enumerate((lattice.b1, lattice.b2)):
                    dot = a[0] * b[0] + a[1] * b[1]
                    self.assertAlmostEqual(dot, math.tau if i == j else 0, places=13)

    def test_nearest_copy_several_cells_away(self):
        lattice = cal.Lattice((1, 0), (5, 0.25))
        # Why: a2 - 5*a1 is the shortest period. Touching copies are allowed.
        tangent = cal.Circle(0.125, self.air)
        cal.Structure(lattice, [cal.Layer(self.host, 0.2, pattern=tangent)])
        overlap = cal.Circle(0.126, self.air)
        with self.assertRaisesRegex(ValueError, "overlap"):
            cal.Structure(lattice, [cal.Layer(self.host, 0.2, pattern=overlap)])

    def test_non_integer_order_and_negative_layer(self):
        structure = cal.Structure(self.lattice, [self.patterned()])
        with self.assertRaises(TypeError):
            structure.epsilon_fourier(0, 0.5, 1)
        with self.assertRaises(IndexError):
            structure.epsilon_fourier(-1, 0, 0)

    def test_liang_vertical_profile(self):
        # Reference: Liang (2011), Fig. 1, Table I and Eq. 11, air fraction 0.16.
        a = 295e-9
        gaas = cal.Material("GaAs", 3.57)
        hole = cal.Circle(a * math.sqrt(0.16 / math.pi), self.air)
        layers = [
            cal.Layer(gaas, 0.2 * a),
            cal.Layer(gaas, 0.4 * a, pattern=hole),
            cal.Layer(cal.Material("active", math.sqrt(12.8603)), 0.3 * a, active=True),
        ]
        s = cal.Structure(
            cal.Lattice.square(a),
            layers,
            lower=cal.Material("p-AlGaAs", 3.32),
            upper=cal.Material("n-AlGaAs", 3.32),
        )
        self.assertEqual(s.layers, layers)
        expected = [11.0224, 12.7449, 10.865716, 12.8603, 11.0224]
        for i, value in enumerate(expected[1:-1]):
            self.assertAlmostEqual(s.epsilon_fourier(i, 0, 0), value, delta=1e-12)
        z = 0.0
        for i in range(4):
            with self.subTest(interface=i):
                self.assertAlmostEqual(
                    s.epsilon_at(math.nextafter(z, -math.inf)), expected[i], delta=1e-12
                )
                self.assertAlmostEqual(s.epsilon_at(z), expected[i + 1], delta=1e-12)
            if i < len(layers):
                z += layers[i].thickness
        for z in (-math.inf, math.inf):
            self.assertAlmostEqual(s.epsilon_at(z), 11.0224, delta=1e-12)

    def test_distinct_and_unspecified_claddings(self):
        layers = [self.patterned()]
        s = cal.Structure(self.lattice, layers, lower=self.host, upper=self.air)
        self.assertEqual(s.epsilon_at(-math.inf), 4)
        self.assertEqual(s.epsilon_at(math.inf), 1)
        with self.assertRaisesRegex(ValueError, "NaN"):
            s.epsilon_at(math.nan)
        bare = cal.Structure(self.lattice, layers)
        for z, side in [(-1, "lower"), (100e-9, "upper")]:
            with self.assertRaisesRegex(ValueError, side):
                bare.epsilon_at(z)
        with self.assertRaisesRegex(TypeError, "lower"):
            cal.Structure(self.lattice, layers, lower=layers[0])
