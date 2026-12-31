import math
import unittest
from dataclasses import replace

import numpy as np
from scipy.constants import e
from scipy.integrate import quad

import caladan as cal
from benchmarks.wenzel_2025 import run
from examples.carriers import WENZEL_2025

LINEAR = replace(WENZEL_2025, radiative=0, auger=0)
THICKNESS, DIFFUSION = 5e-9, 1e-3
SPREAD = math.sqrt(DIFFUSION * LINEAR.lifetime)


def solve(current, length, medium=WENZEL_2025, **options):
    return cal.solve_carriers(medium, current, length, THICKNESS, DIFFUSION, **options)


class DiffusionTests(unittest.TestCase):
    def test_map_without_a_recombination_breakdown(self):
        result = cal.CarrierMap(np.ones((1, 1)), 3, 2, 1, 0)
        self.assertEqual(result.recombined, 2)
        for term in (result.defect, result.radiative, result.auger):
            self.assertTrue(math.isnan(term))

    def assert_conserved(self, result):
        lost = result.recombined + result.stimulated + result.escaped
        self.assertAlmostEqual(lost / result.injected, 1, delta=1e-8)
        parts = result.defect + result.radiative + result.auger
        self.assertAlmostEqual(parts / result.recombined, 1, delta=1e-12)

    def test_step_current_with_linear_recombination(self):
        length, density = 40 * SPREAD, 1e7
        plateau = density * LINEAR.lifetime / (e * THICKNESS)
        errors = []
        for cells in (400, 800):
            x = ((np.arange(cells) + 0.5) / cells - 0.5) * length / SPREAD
            decay = np.exp(-abs(x)) / 2
            expected = plateau * np.where(x < 0, 1 - decay, decay)
            # Why: One row along x and one column along y test both directions.
            for turn in (False, True):
                current = density * (x[None] < 0)
                sides = (length, 1e-6)
                if turn:
                    current, sides = current.T, sides[::-1]
                result = solve(current, sides, LINEAR)
                error = abs(result.density.ravel() - expected).max() / plateau
                self.assert_conserved(result)
            errors.append(error)
        self.assertLess(errors[1], 2e-4)
        self.assertAlmostEqual(errors[0] / errors[1], 4, delta=0.3)

    def test_surface_recombination(self):
        length, density, cells = 6 * SPREAD, 1e7, 600
        plateau = density * LINEAR.lifetime / (e * THICKNESS)
        x = ((np.arange(cells) + 0.5) / cells - 0.5) * length / SPREAD
        for velocity in (0, 500.0, math.inf):
            result = solve(
                np.full((1, cells), density),
                (length, 1.0),
                LINEAR,
                edge_velocity=velocity,
            )
            half = length / 2 / SPREAD
            # Why: The sides along y are a metre apart and take almost nothing.
            ratio = DIFFUSION / SPREAD / velocity if velocity else math.inf
            depth = 1 / (math.cosh(half) + ratio * math.sinh(half))
            expected = plateau * (1 - depth * np.cosh(x))
            with self.subTest(velocity=velocity):
                np.testing.assert_allclose(
                    result.density[0], expected, atol=2e-4 * plateau
                )
                self.assert_conserved(result)
                self.assertEqual(result.escaped > 0, velocity > 0)

    def test_different_velocities_on_opposite_sides(self):
        length, density = 6 * SPREAD, 1e7
        plateau = density * LINEAR.lifetime / (e * THICKNESS)
        width = length / SPREAD
        # Why: In units of SPREAD and of D/SPREAD, velocity v gives n' = v n at the
        # Why: left side and n' = -v n at the right one.
        for left, right in ((0, 500.0), (200.0, 3000.0), (math.inf, 0), (0, math.inf)):
            a, b = (min(v * SPREAD / DIFFUSION, 1e12) for v in (left, right))
            sinh, cosh = math.sinh(width), math.cosh(width)
            matrix = [[-a, 1], [sinh + b * cosh, cosh + b * sinh]]
            even, odd = np.linalg.solve(matrix, [a, -b])
            leaving = odd - (even * sinh + odd * cosh)
            errors = []
            for cells in (200, 400, 800):
                x = (np.arange(cells) + 0.5) / cells * width
                expected = 1 + even * np.cosh(x) + odd * np.sinh(x)
                current = np.full((1, cells), density)
                sides = (length, 1.0)
                along_x = solve(
                    current, sides, LINEAR, edge_velocity=(left, right, 0, 0)
                )
                along_y = solve(
                    current.T, sides[::-1], LINEAR, edge_velocity=(0, 0, left, right)
                )
                np.testing.assert_allclose(
                    along_y.density.T, along_x.density, rtol=1e-9
                )
                self.assert_conserved(along_x)
                self.assert_conserved(along_y)
                errors.append(
                    [
                        abs(along_x.density[0] / plateau - expected).max(),
                        abs(along_x.escaped / along_x.injected * width - leaving),
                        abs(
                            along_x.recombined / along_x.injected * width
                            - (width - leaving)
                        ),
                    ]
                )
            with self.subTest(left=left, right=right):
                self.assertLess(np.max(errors[-1]), 1e-4)
                ratios = np.divide(errors[:-1], errors[1:])
                np.testing.assert_allclose(ratios, 4, atol=0.15)

    def test_diffusion_that_differs_between_axes(self):
        # Reference: Between closed sides, a source of cos(px) cos(qy) gives a density
        # Reference: of the same shape, divided by 1 + (Dx p² + Dy q²) τ.
        sides, density = (30e-6, 20e-6), 1e7
        spreads = (4e-3, 5e-4)
        p, q = (math.pi * m / side for m, side in zip((1, 2), sides, strict=True))
        plateau = density * LINEAR.lifetime / (e * THICKNESS)

        def spread(current, sides, diffusion):
            return cal.solve_carriers(LINEAR, current, sides, THICKNESS, diffusion)

        errors = []
        for columns, rows in ((24, 32), (48, 64), (96, 128)):
            x = (np.arange(columns) + 0.5) / columns * sides[0]
            y = (np.arange(rows) + 0.5) / rows * sides[1]
            error = []
            for a, b in ((p, 0), (0, q), (p, q)):
                shape = np.outer(np.cos(b * y), np.cos(a * x))
                current = density * (1 + 0.5 * shape)
                result = spread(current, sides, spreads)
                self.assert_conserved(result)
                turned = spread(current.T, sides[::-1], spreads[::-1])
                np.testing.assert_allclose(turned.density.T, result.density, rtol=1e-9)
                rate = 1 + (spreads[0] * a**2 + spreads[1] * b**2) * LINEAR.lifetime
                expected = 1 + 0.5 * shape / rate
                error.append(abs(result.density / plateau - expected).max())
            errors.append(error)
        self.assertLess(max(errors[-1]), 1e-4)
        ratios = np.divide(errors[:-1], errors[1:])
        np.testing.assert_allclose(ratios, 4, atol=0.1)

    def test_flux_to_a_side_uses_the_coefficient_across_it(self):
        length, density, cells = 6 * SPREAD, 1e7, 400
        fast = 4 * DIFFUSION
        sides, velocity = (length, 1.0), (500.0, 500.0, 0, 0)
        current = np.full((1, cells), density)
        wide = cal.solve_carriers(
            LINEAR,
            current,
            sides,
            THICKNESS,
            (fast, DIFFUSION),
            edge_velocity=velocity,
        )
        # Reference: The slab solution of test_surface_recombination.
        spread = 2 * SPREAD
        half = length / 2 / spread
        ratio = fast / spread / 500.0
        lost = math.sinh(half) / (math.cosh(half) + ratio * math.sinh(half)) / half
        self.assertAlmostEqual(wide.escaped / wide.injected / lost, 1, delta=1e-4)
        self.assert_conserved(wide)

    def test_equal_coefficients_match_one_number(self):
        current = np.random.default_rng(0).uniform(0, 1e7, (7, 5))
        one, two = (
            cal.solve_carriers(
                WENZEL_2025, current, (3e-5, 2e-5), THICKNESS, d, edge_velocity=500.0
            )
            for d in (DIFFUSION, (DIFFUSION, DIFFUSION))
        )
        np.testing.assert_array_equal(one.density, two.density)
        self.assertEqual(one.escaped, two.escaped)

    def test_equal_velocities_match_one_number(self):
        current = np.random.default_rng(0).uniform(0, 1e7, (7, 5))
        for velocity in (0.0, 500.0, math.inf):
            one = solve(current, (3e-5, 2e-5), edge_velocity=velocity)
            four = solve(current, (3e-5, 2e-5), edge_velocity=(velocity,) * 4)
            np.testing.assert_array_equal(one.density, four.density)
            self.assertEqual(one.escaped, four.escaped)

    def test_uniform_pumping_matches_the_rate_equation(self):
        density = np.array([[3e24]])
        current = e * THICKNESS * WENZEL_2025.recombination(density)
        result = solve(np.tile(current, (5, 7)), 1e-4)
        np.testing.assert_allclose(result.density, 3e24, rtol=1e-9)

    def test_parts_of_uniform_recombination(self):
        n, sides = 3e24, (2e-4, 1e-4)
        medium = WENZEL_2025
        volume = 2e-8 * THICKNESS
        rates = (n / medium.lifetime, medium.radiative * n**2, medium.auger * n**3)
        for flux in (0, 1e26):
            loss = sum(rates) + flux * float(medium.gain(n))
            current = np.full((5, 7), e * THICKNESS * loss)
            result = solve(current, sides, flux=flux)
            parts = (result.defect, result.radiative, result.auger)
            with self.subTest(flux=flux):
                np.testing.assert_allclose(parts, volume * np.array(rates), rtol=1e-8)
                self.assertEqual(result.stimulated > 0, flux > 0)
                self.assert_conserved(result)

    def test_parts_of_nonuniform_recombination(self):
        # Why: These terms are too weak to change the density, whose solution between
        # Why: absorbing sides is then known.
        medium = replace(WENZEL_2025, radiative=1e-26, auger=1e-50)
        length, density = 6 * SPREAD, 1e7
        plateau = density * medium.lifetime / (e * THICKNESS)
        factors = (1 / medium.lifetime, medium.radiative, medium.auger)

        def profile(x, power):
            return (plateau * (1 - math.cosh(x) / math.cosh(3))) ** power

        expected = [
            factor * SPREAD * THICKNESS * quad(profile, -3, 3, args=(power,))[0]
            for power, factor in enumerate(factors, 1)
        ]
        errors = []
        for cells in (100, 200, 400):
            result = solve(
                np.full((1, cells), density),
                (length, 1.0),
                medium,
                edge_velocity=math.inf,
            )
            self.assert_conserved(result)
            parts = np.array([result.defect, result.radiative, result.auger])
            errors.append(abs(parts / expected - 1))
        self.assertLess(errors[2].max(), 2e-5)
        for coarse, fine in zip(errors, errors[1:], strict=False):
            np.testing.assert_allclose(coarse / fine, 4, atol=0.1)

    def test_converges_far_from_the_starting_guess(self):
        threshold = 0.65 / (500e-6) ** 2
        rows, columns = np.mgrid[-1:1:40j, -1:1:30j]
        circle = np.hypot(rows, columns) < 0.6
        light = np.exp(-3 * (rows**2 + columns**2))
        for level in (1e-4, 1, 5, 50):
            for peak in (0, 1e26, 1e29, 1e32):
                with self.subTest(level=level, peak=peak):
                    result = solve(
                        level * threshold * circle, 300e-6, flux=peak * light
                    )
                    self.assertTrue(np.all(result.density > 0))
                    self.assert_conserved(result)

    def test_no_current(self):
        result = solve(np.zeros((4, 4)), 1e-4)
        np.testing.assert_array_equal(result.density, 0)
        self.assertEqual(result.recombined, 0)
        lit = solve(np.zeros((4, 4)), 1e-4, flux=1e26)
        self.assertTrue(np.all(lit.density > 0))
        self.assertAlmostEqual(lit.recombined / -lit.stimulated, 1, delta=1e-8)

    def test_light_burns_a_hole_and_diffusion_fills_it(self):
        x = np.linspace(-1, 1, 41)
        light = 1e28 * np.exp(-8 * (x**2 + x[:, None] ** 2))
        current = np.full((41, 41), 5e6)
        depth = {}
        for diffusion in (1e-4, 1e-3, 1e3):
            density = cal.solve_carriers(
                WENZEL_2025, current, 300e-6, THICKNESS, diffusion, flux=light
            ).density
            self.assertEqual(np.argmin(density), density.size // 2)
            depth[diffusion] = np.ptp(density) / density.max()
        self.assertGreater(depth[1e-4], depth[1e-3])
        self.assertLess(depth[1e3], 1e-3)

    def test_maps_act_like_a_changed_layer(self):
        guide = run.device("air")
        reference = cal.solve_bragg(guide)
        coupling = cal.solve_coupling(guide)
        wavelength = math.tau / coupling.wavenumber
        mode = cal.solve_lasing(coupling, 300e-6).modes[0]
        gain = cal.solve_threshold_gain(guide, reference, mode)
        density = float(WENZEL_2025.density(2e4))
        detuning, loss = WENZEL_2025.maps(density, gain.confinement, wavelength)
        net = WENZEL_2025.gain(density) - WENZEL_2025.absorption(density)
        self.assertAlmostEqual(loss / (-gain.confinement * net), 1, delta=1e-9)
        # Why: More index lowers the Bragg frequency of the guide.
        change = WENZEL_2025.index_change(density, wavelength).real
        layers = [
            replace(x, material=cal.Material("pumped", x.material.n + change))
            if x.active
            else x
            for x in guide.layers
        ]
        moved = cal.solve_bragg(
            cal.Structure(guide.lattice, layers, lower=guide.lower, upper=guide.upper)
        )
        index = moved.effective_index - reference.effective_index
        shift = -coupling.wavenumber * index
        self.assertGreater(detuning, 0)
        self.assertAlmostEqual(detuning / shift, 1, delta=0.1)

    def test_invalid_inputs(self):
        good = np.ones((3, 3))
        for bad in (1.0, -good, np.full((2, 2), np.nan), np.zeros((0, 2))):
            with self.assertRaisesRegex(ValueError, "current_density"):
                solve(bad, 1e-4)
        with self.assertRaisesRegex(ValueError, "flux"):
            solve(good, 1e-4, flux=-1)
        for bad in (-1, np.nan, (0, 0, -1, 0), (0, 0, np.nan, 0), (0, 0), [[0] * 4]):
            with self.assertRaisesRegex(ValueError, "edge_velocity"):
                solve(good, 1e-4, edge_velocity=bad)
        with self.assertRaisesRegex(ValueError, "confinement"):
            WENZEL_2025.maps(1e24, -0.01, 1e-6)
        for bad in (0, math.inf, math.nan, (1e-3, 0), (1e-3, -1), (1e-3,), (1, 1, 1)):
            with self.assertRaisesRegex(ValueError, "diffusion"):
                cal.solve_carriers(WENZEL_2025, good, 1e-4, THICKNESS, bad)


if __name__ == "__main__":
    unittest.main()
