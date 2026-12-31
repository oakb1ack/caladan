import math
import unittest

import numpy as np
from stacks import liang_2011

import caladan as cal

WAVELENGTH = 980e-9
K = math.tau / WAVELENGTH


def stack(indices, widths):
    """Build a uniform stack from the lower medium to the upper medium."""
    lower, *films, upper = (cal.Material(f"n{n}", n) for n in indices)
    layers = [cal.Layer(m, d) for m, d in zip(films, widths, strict=True)]
    return cal.Structure(cal.Lattice.square(3e-7), layers, lower=lower, upper=upper)


class StackTests(unittest.TestCase):
    def assert_balanced(self, response):
        for side in (response.from_lower, response.from_upper):
            total = side.reflectance + side.transmittance + sum(side.absorbed)
            self.assertAlmostEqual(total, 1, delta=1e-13)

    def test_single_interface(self):
        # Why: A film that matches the substrate leaves one interface and a phase.
        response = cal.solve_stack(stack([3.5, 3.5, 1], [2e-7]), WAVELENGTH)
        phase = np.exp(1j * K * 3.5 * 2e-7)
        below, above = response.from_lower, response.from_upper
        self.assertAlmostEqual(below.reflection, 2.5 / 4.5 * phase**2)
        self.assertAlmostEqual(below.transmission, 7 / 4.5 * phase)
        self.assertAlmostEqual(above.reflection, -2.5 / 4.5)
        self.assertAlmostEqual(above.transmission, 2 / 4.5 * phase)
        self.assertAlmostEqual(below.reflectance, (2.5 / 4.5) ** 2)
        self.assert_balanced(response)

    def test_quarter_wave_coating(self):
        n = math.sqrt(3.5)
        for index, expected in ((n, 0), (2.0, ((3.5 - 4) / (3.5 + 4)) ** 2)):
            coated = stack([1, index, 3.5], [WAVELENGTH / 4 / index])
            response = cal.solve_stack(coated, WAVELENGTH)
            self.assertAlmostEqual(response.from_lower.reflectance, expected)
            self.assertAlmostEqual(response.from_upper.reflectance, expected)

    def test_fabry_perot_film(self):
        n, d = 3.5, 1.234e-6
        r = (1 - n) / (1 + n)
        for wavelength in np.linspace(0.9e-6, 1.1e-6, 7):
            response = cal.solve_stack(stack([1, n, 1], [d]), wavelength)
            # Reference: Airy formula.
            finesse = 4 * r**2 / (1 - r**2) ** 2
            delta = math.tau / wavelength * n * d
            expected = 1 / (1 + finesse * math.sin(delta) ** 2)
            self.assertAlmostEqual(response.from_lower.transmittance, expected)
            self.assert_balanced(response)

    def test_quarter_wave_mirror(self):
        high, low, pairs = 3.5, 2.9, 12
        quarter = [WAVELENGTH / 4 / high, WAVELENGTH / 4 / low] * pairs
        mirror = stack([1, *[high, low] * pairs, 3.5], quarter)
        # Reference: Quarter-wave admittance n_s (n_H / n_L)^(2N).
        admittance = 3.5 * (high / low) ** (2 * pairs)
        expected = ((1 - admittance) / (1 + admittance)) ** 2
        response = cal.solve_stack(mirror, WAVELENGTH)
        self.assertAlmostEqual(response.from_lower.reflectance, expected)

    def test_absorption_balance_and_reciprocity(self):
        lossy = stack(
            [1, 3.5 + 0.02j, 1.5, 0.2 + 6.5j, 3.2, 1.45], [4e-7, 3e-7, 3e-8, 5e-7]
        )
        response = cal.solve_stack(lossy, WAVELENGTH)
        self.assert_balanced(response)
        below, above = response.from_lower, response.from_upper
        self.assertAlmostEqual(below.transmittance, above.transmittance)
        self.assertAlmostEqual(below.transmission, above.transmission / 1.45)
        for side in (below, above):
            self.assertGreater(side.absorbed[0], 0.001)
            self.assertGreater(side.absorbed[2], 0.001)
            self.assertAlmostEqual(side.absorbed[1], 0, delta=1e-15)
            self.assertAlmostEqual(side.absorbed[3], 0, delta=1e-15)

    def test_gain_gives_negative_absorption(self):
        response = cal.solve_stack(stack([1, 3.5 - 0.01j, 1], [1e-6]), WAVELENGTH)
        self.assertLess(response.from_lower.absorbed[0], 0)
        self.assert_balanced(response)

    def test_thick_absorber_stays_finite(self):
        thick = stack([1, 3.5, 0.2 + 6.5j, 3.5, 1], [3e-7, 1e-3, 3e-7])
        response = cal.solve_stack(thick, WAVELENGTH)
        self.assert_balanced(response)
        self.assertEqual(response.from_lower.transmittance, 0)
        # Why: A film this thick reflects like a half-space of the same metal.
        half = stack([1, 3.5, 0.2 + 6.5j, 0.2 + 6.5j, 1], [3e-7, 1e-5, 1e-5])
        self.assertAlmostEqual(
            response.from_lower.reflection,
            cal.solve_stack(half, WAVELENGTH).from_lower.reflection,
        )

    def test_patterned_layer_uses_its_average(self):
        guide = liang_2011()
        uniform = [
            cal.Layer(
                cal.Material("average", guide.epsilon_fourier(i, 0, 0) ** 0.5),
                x.thickness,
            )
            for i, x in enumerate(guide.layers)
        ]
        average = cal.Structure(
            guide.lattice, uniform, lower=guide.lower, upper=guide.upper
        )
        a, b = (cal.solve_stack(s, WAVELENGTH).from_lower for s in (guide, average))
        self.assertAlmostEqual(a.reflection, b.reflection)

    def test_invalid_inputs(self):
        with self.assertRaisesRegex(ValueError, "wavelength"):
            cal.solve_stack(stack([1, 2, 1], [1e-7]), 0)
        with self.assertRaisesRegex(ValueError, "lossless"):
            cal.solve_stack(stack([1 + 0.1j, 2, 1], [1e-7]), WAVELENGTH)
        with self.assertRaisesRegex(ValueError, "source"):
            cal.solve_source(stack([1, 2, 1], [1e-7]), WAVELENGTH, 0, 2e-7)


def characteristic_matrix(indices, widths, angle, magnetic):
    """Return r, t, R and T from below, by the Abelès matrix of each film."""
    # Reference: Born and Wolf, Principles of Optics, section 1.6, for fields along the
    # Reference: layers in the exp(-iωt) convention.
    along = K * indices[0] * math.sin(angle)
    q = [np.sqrt((K * n) ** 2 - along**2 + 0j) for n in indices]
    y = [(K * n) ** 2 / p if magnetic else p for n, p in zip(indices, q, strict=True)]
    matrix = np.eye(2)
    for p, admittance, d in zip(q[1:-1], y[1:-1], widths, strict=True):
        cos, sin = np.cos(p * d), np.sin(p * d)
        film = [[cos, -1j * sin / admittance], [-1j * sin * admittance, cos]]
        matrix = matrix @ np.array(film)
    electric, crossed = matrix @ np.array([1, y[-1]])
    total = y[0] * electric + crossed
    t = 2 * y[0] / total
    r = (y[0] * electric - crossed) / total
    return r, t, abs(r) ** 2, abs(t) ** 2 * y[-1].real / y[0].real


class ObliqueTests(unittest.TestCase):
    assert_balanced = StackTests.assert_balanced

    def test_fresnel_coefficients(self):
        n1, n2 = 1.0, 3.5
        device = stack([n1, n2, n2], [2e-7])
        for angle in (0.0, 0.4, 1.2):
            cos1, sin2 = math.cos(angle), n1 / n2 * math.sin(angle)
            cos2 = math.sqrt(1 - sin2**2)
            # Reference: Fresnel, for the electric field along the interface.
            expected = {
                "TE": (n1 * cos1 - n2 * cos2) / (n1 * cos1 + n2 * cos2),
                "TM": (n1 * cos2 - n2 * cos1) / (n1 * cos2 + n2 * cos1),
            }
            phase = np.exp(1j * K * n2 * cos2 * 2e-7)
            for polarization, r in expected.items():
                with self.subTest(angle=angle, polarization=polarization):
                    result = cal.solve_stack(device, WAVELENGTH, angle, polarization)
                    side = result.from_lower
                    self.assertAlmostEqual(side.reflection, r)
                    self.assertAlmostEqual(side.transmission, (1 + r) * phase)
                    self.assertAlmostEqual(side.transmittance, 1 - r**2)
                    self.assert_balanced(result)

    def test_brewster_angle(self):
        device = stack([1, 3.5, 3.5], [2e-7])
        brewster = math.atan(3.5)
        te, tm = (
            cal.solve_stack(device, WAVELENGTH, brewster, p) for p in ("TE", "TM")
        )
        self.assertLess(tm.from_lower.reflectance, 1e-28)
        self.assertAlmostEqual(tm.from_lower.transmittance, 1)
        self.assertGreater(te.from_lower.reflectance, 0.5)
        inside = cal.solve_stack(device, WAVELENGTH, math.atan(1 / 3.5), "TM")
        self.assertLess(inside.from_upper.reflectance, 1e-28)

    def test_total_internal_reflection(self):
        n, angle = 3.5, 0.5
        device = stack([n, n, 1], [2e-7])
        inner, outer = n * math.cos(angle), math.sqrt((n * math.sin(angle)) ** 2 - 1)
        travel = np.exp(2j * K * inner * 2e-7)
        # Reference: Admittances q and ε/q, with q = i·outer in air.
        for polarization, ratio in (
            ("TE", 1j * outer / inner),
            ("TM", inner / (1j * outer * n**2)),
        ):
            side = cal.solve_stack(device, WAVELENGTH, angle, polarization).from_lower
            expected = (1 - ratio) / (1 + ratio)
            self.assertAlmostEqual(side.reflection, expected * travel)
            self.assertAlmostEqual(side.reflectance, 1)
            self.assertEqual(side.transmittance, 0)
            self.assertGreater(abs(side.transmission), 0.1)

    def test_normal_incidence_has_no_polarization(self):
        device = stack([1, 3.5 + 0.02j, 1.5, 1.45], [4e-7, 3e-7])
        default = cal.solve_stack(device, WAVELENGTH)
        for polarization in ("TE", "TM"):
            other = cal.solve_stack(device, WAVELENGTH, 0, polarization)
            for a, b in (
                (default.from_lower, other.from_lower),
                (default.from_upper, other.from_upper),
            ):
                self.assertAlmostEqual(a.reflection, b.reflection)
                self.assertAlmostEqual(a.transmission, b.transmission)
                np.testing.assert_allclose(a.absorbed, b.absorbed, atol=1e-13)

    def test_absorbing_stack_from_both_sides(self):
        indices = [1.45, 3.5 + 0.02j, 1.5, 0.2 + 6.5j, 3.2, 1]
        widths = [4e-7, 3e-7, 2e-8, 5e-7]
        device = stack(indices, widths)
        for polarization in ("TE", "TM"):
            for angle in (0.2, 0.7, 1.3):
                with self.subTest(angle=angle, polarization=polarization):
                    result = cal.solve_stack(device, WAVELENGTH, angle, polarization)
                    self.assert_balanced(result)
                    for side, order in (
                        (result.from_lower, 1),
                        (result.from_upper, -1),
                    ):
                        expected = characteristic_matrix(
                            indices[::order],
                            widths[::order],
                            angle,
                            polarization == "TM",
                        )
                        found = (
                            *(side.reflection, side.transmission),
                            *(side.reflectance, side.transmittance),
                        )
                        np.testing.assert_allclose(found, expected, atol=1e-12)
                        self.assertGreater(side.absorbed[0], 1e-4)
                        self.assertGreater(side.absorbed[2], 1e-4)
                        self.assertAlmostEqual(side.absorbed[1], 0, delta=1e-14)

            # Why: Reversing one ray gives equal transmittance, even with absorption.
            outside = math.asin(1.45 * math.sin(0.3))
            ahead = cal.solve_stack(device, WAVELENGTH, 0.3, polarization)
            back = cal.solve_stack(device, WAVELENGTH, outside, polarization)
            self.assertAlmostEqual(
                ahead.from_lower.transmittance, back.from_upper.transmittance
            )

    def test_invalid_inputs(self):
        device = stack([1, 2, 1], [1e-7])
        for angle in (-0.1, math.pi / 2, math.nan):
            with self.assertRaisesRegex(ValueError, "angle"):
                cal.solve_stack(device, WAVELENGTH, angle)
        with self.assertRaisesRegex(ValueError, "polarization"):
            cal.solve_stack(device, WAVELENGTH, 0.1, "s")
        # Why: The sine of this float is exactly 1/2, so light grazes the film.
        grazing = math.nextafter(math.pi / 6, 1)
        self.assertEqual(math.sin(grazing), 0.5)
        device = stack([2, 1, 2], [1e-7])
        with self.assertRaisesRegex(ValueError, "critical angle"):
            cal.solve_stack(device, WAVELENGTH, grazing, "TM")

    def test_accurate_next_to_grazing(self):
        indices, widths = [2, 1, 2], [1e-7]
        for offset in (-1e-9, 1e-12, 1e-9):
            angle = math.pi / 6 + offset
            for polarization in ("TE", "TM"):
                side = cal.solve_stack(
                    stack(indices, widths), WAVELENGTH, angle, polarization
                ).from_lower
                expected = characteristic_matrix(
                    indices, widths, angle, polarization == "TM"
                )
                self.assertAlmostEqual(side.reflection, expected[0], delta=1e-9)


class SourceTests(unittest.TestCase):
    def test_uniform_medium(self):
        q = 3.5 * K
        z = np.linspace(-1e-6, 2e-6, 13).reshape(1, 13)
        field = cal.solve_source(
            stack([3.5, 3.5, 3.5, 3.5], [3e-7, 5e-7]), WAVELENGTH, z, 4e-7
        )
        np.testing.assert_allclose(
            field, 0.5j / q * np.exp(1j * q * abs(z - 4e-7)), rtol=1e-12
        )

    def test_solves_the_wave_equation(self):
        indices = [1.45, 3.5 + 0.02j, 1.5, 3.2, 1]
        widths = [4e-7, 3e-7, 5e-7]
        device = stack(indices, widths)
        edges = np.cumsum([0, *widths])
        source = 5.5e-7

        def field(z):
            return cal.solve_source(device, WAVELENGTH, z, source)

        h = 1e-10

        def slope(z, side):
            # Why: A one-sided difference keeps kinks and interfaces outside the stencil.
            f = [field(z + side * j * h) for j in range(4)]
            return side * (-11 * f[0] + 18 * f[1] - 9 * f[2] + 2 * f[3]) / (6 * h)

        scale = abs(field(source)) * K
        for z in edges:
            self.assertLess(abs(field(z - 1e-16) - field(z + 1e-16)), 1e-8 * scale / K)
            self.assertLess(abs(slope(z, 1) - slope(z, -1)), 1e-5 * scale)
        self.assertAlmostEqual(slope(source, 1) - slope(source, -1), -1, delta=1e-5)
        for z, n in zip((-1e-7, 2e-7, 6e-7, 9e-7, 1.4e-6), indices, strict=True):
            step = 2e-9
            curve = (field(z + step) - 2 * field(z) + field(z - step)) / step**2
            # Why: The difference formula errs by (q step)^2 / 12, below 1.7e-4.
            size = abs(n * K) ** 2 * scale / K
            self.assertLess(abs(curve + (n * K) ** 2 * field(z)), 2e-4 * size)
        # Why: Only outgoing waves may remain outside.
        for z, side, n in ((-1e-7, -1, 1.45), (1.4e-6, 1, 1)):
            self.assertAlmostEqual(
                field(z + side * 1e-7) / field(z), np.exp(1j * n * K * 1e-7)
            )

    def test_reciprocity(self):
        device = stack([1, 3.5 + 0.02j, 1.5, 3.2, 1.45], [4e-7, 3e-7, 5e-7])
        a, b = 1e-7, 9e-7
        self.assertAlmostEqual(
            K * cal.solve_source(device, WAVELENGTH, a, b),
            K * cal.solve_source(device, WAVELENGTH, b, a),
        )

    def test_thick_absorber_stays_finite(self):
        device = stack([1, 3.5, 0.2 + 6.5j, 3.5, 1], [3e-7, 1e-3, 3e-7])
        z = np.linspace(-1e-6, 1.002e-3, 50)
        for source in (1e-7, 5e-4, 1.0004e-3):
            self.assertTrue(
                np.isfinite(cal.solve_source(device, WAVELENGTH, z, source)).all()
            )
