import math
import unittest
from dataclasses import replace

import numpy as np
from test_beam import synthetic, uniform_mode
from test_stokes import beam

import caladan as cal

LENGTH, WAVENUMBER = 70e-6, 6e6


def window(n=161, reach=0.2, side="upper"):
    """Return an empty beam whose cavity is ten wavelengths long."""
    angles = np.linspace(-reach, reach, n)
    dark = np.zeros((n, n), complex)
    return cal.FarField(
        angles,
        angles,
        dark,
        dark,
        dark,
        (0.1, 0.1),
        1.0,
        (0.0, 0.0),
        (0.0, 0.0),
        side,
    )


def turned(field, factor):
    return replace(field, x=field.x * factor, y=field.y * factor, z=field.z * factor)


class OverlapTests(unittest.TestCase):
    def test_polarizations(self):
        for side in ("upper", "lower"):
            for a, b, expected in (
                ((1, 0), (1, 0), 1),
                ((1, 0), (0, 1), 0),
                ((1, 1), (1, -1), 0),
                ((1, 1j), (1, -1j), 0),
                ((1, 1j), (1, 1j), 1),
                ((1, 1), (1, 0), math.sqrt(0.5)),
                ((1, 1j), (0, 1), 1j * math.sqrt(0.5)),
            ):
                with self.subTest(side=side, a=a, b=b):
                    found = beam(*a, side).overlap(beam(*b, side))
                    self.assertAlmostEqual(found, expected, places=13)

    def test_global_phase_and_exchange(self):
        first, second = beam(1, 0.3j), beam(0.4, 1)
        overlap = first.overlap(second)
        for phase in (0.7, 2.0, -3.0):
            factor = np.exp(1j * phase)
            found = turned(first, 5 * factor).overlap(second)
            self.assertAlmostEqual(found, factor * overlap, places=13)
        self.assertAlmostEqual(second.overlap(first), overlap.conjugate(), places=13)

    def test_shifted_gaussian(self):
        errors = []
        for divergence in (0.04, 0.02):
            sine = math.sin(divergence)
            found = []
            # Why: The first grid has the coarsest steps that gaussian accepts.
            for steps in (2, 4, 8):
                empty = window(10 * steps + 1, 5 * divergence)
                straight = empty.gaussian(divergence)
                tx, ty = np.meshgrid(np.tan(empty.theta_x), np.tan(empty.theta_y))
                x = tx / np.sqrt(1 + tx**2 + ty**2)
                # Why: Moving the waist by d radii gives this phase ramp.
                found.append(
                    [
                        straight.overlap(turned(straight, np.exp(-2j * d * x / sine)))
                        for d in (0.5, 1.0, 2.0)
                    ]
                )
            np.testing.assert_allclose(found[0], found[2], atol=2e-4)
            np.testing.assert_allclose(found[1], found[2], atol=1e-8)
            # Reference: Two equal waists at a distance of d radii overlap by exp(-d²/2).
            expected = np.exp([-(0.5**2) / 2, -1 / 2, -(2**2) / 2])
            errors.append(abs(np.array(found[2]) - expected).max())
        # Why: The reference holds for small angles, with an error of their square.
        self.assertLess(errors[1], 1e-4)
        self.assertAlmostEqual(errors[0] / errors[1], 4, delta=0.1)

    def test_tilted_gaussian(self):
        divergence = 0.03
        sine = math.sin(divergence)
        empty = window(241)
        for tilt in (0.01, 0.03, 0.05):
            tilted = empty.gaussian(divergence, axis=(tilt, 0))
            found = abs(tilted.overlap(empty.gaussian(divergence)))
            # Reference: Two equal Gaussians at an angle α overlap by exp(-α²/2θ²).
            expected = math.exp(-((math.sin(tilt) / sine) ** 2) / 2)
            self.assertAlmostEqual(found, expected, delta=2e-3)

    def test_gaussian_beam(self):
        for side in ("upper", "lower"):
            for axis in ((0, 0), (0.05, -0.04)):
                field = window(side=side).gaussian(
                    0.03, polarization=(1, 0.5j), axis=axis
                )
                tx, ty = np.meshgrid(np.tan(field.theta_x), np.tan(field.theta_y))
                sign = 1 if side == "upper" else -1
                along = tx * field.x + ty * field.y + sign * field.z
                np.testing.assert_allclose(along, 0, atol=1e-14)
                stokes = field.stokes()
                np.testing.assert_allclose(stokes.s3, 0.8 * stokes.s0, atol=1e-13)
                self.assertAlmostEqual(field.power_fraction(), 1)
                self.assertAlmostEqual(field.intensity.max(), 1)
                centroid = field.angular_moments().centroid
                np.testing.assert_allclose(centroid, axis, atol=1e-4)
        straight = window(321).gaussian(0.03)
        level = straight.divergence(math.exp(-2))
        np.testing.assert_allclose(level, 0.06, rtol=1e-3)
        np.testing.assert_allclose(straight.quality(), 1, rtol=2e-3)

    def test_uniform_aperture_against_the_near_field(self):
        # Reference: Overlap of a uniform square of side L with a Gaussian of waist w.
        waves = np.zeros((2, 4), complex)
        waves[0, 0] = 1
        fields = np.ones((4, 24, 24))
        mode = uniform_mode(synthetic(waves, WAVENUMBER), fields, LENGTH)
        limit = math.tau / WAVENUMBER / LENGTH
        for ratio in (0.3, 0.45, 0.6):
            waist = ratio * LENGTH
            divergence = math.asin(2 / (WAVENUMBER * waist))
            line = math.sqrt(math.pi) * waist * math.erf(LENGTH / 2 / waist)
            share = line**2 / (LENGTH * waist * math.sqrt(math.pi / 2))
            errors = []
            for steps in (4, 8):
                angles = np.linspace(-20, 20, 40 * steps + 1) * limit
                field = cal.solve_far_field(mode, angles, angles)
                # Why: This mode has no loss. Parseval's theorem gives the peak
                # Why: relative to the emitted power.
                field = replace(field, peak=limit**-2)
                overlap = field.overlap(field.gaussian(divergence))
                found = abs(overlap) ** 2 * field.power_fraction()
                errors.append(abs(found / share**2 - 1))
            with self.subTest(ratio=ratio):
                self.assertLess(max(errors), 1e-4)

    def test_invalid_inputs(self):
        field = beam(1, 0)
        for other in (beam(1, 0, n=17), beam(1, 0, "lower")):
            with self.assertRaisesRegex(ValueError, "same angles"):
                field.overlap(other)
        with self.assertRaisesRegex(ValueError, "power"):
            field.overlap(beam(0, 0))
        empty = window()
        for bad in (0, -0.1, math.nan, 1.0):
            with self.assertRaisesRegex(ValueError, "divergence"):
                empty.gaussian(bad)
        with self.assertRaisesRegex(ValueError, "narrow"):
            empty.gaussian(0.11)
        with self.assertRaisesRegex(ValueError, "narrow"):
            empty.gaussian(0.03, axis=(0.15, 0))
        with self.assertRaisesRegex(ValueError, "coarse"):
            empty.gaussian(0.004)
        with self.assertRaisesRegex(ValueError, "polarization"):
            empty.gaussian(0.03, polarization=(0, 0))


if __name__ == "__main__":
    unittest.main()
