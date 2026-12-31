"""Finite cavities whose waves also spread across their direction."""

import math
import unittest
from dataclasses import replace

import numpy as np

import caladan as cal
from benchmarks.finite_3d import compare
from benchmarks.liang_2012.device import structure

ZERO = np.zeros((4, 4))


class SpreadingTests(unittest.TestCase):
    def test_uniform_cavity_has_sine_profiles(self):
        # Reference: Between edges of reflectivity r, a wave along x with m half
        # Reference: periods along y has δ − iα = i ln(r) / Lx + (mπ / Ly)² / 2β.
        x, y, r, beta = 100e-6, 60e-6, 0.6 * np.exp(1j), 2e7
        scale = math.sqrt(x * y)
        terms = cal.Coupling(ZERO, ZERO, beta=beta)
        for m in (1, 2, 3):
            shift = (m * math.pi / y) ** 2 / (2 * beta)
            expected = scale * (-np.angle(r) / x + shift + 1j * math.log(abs(r)) / x)
            errors = []
            for n in (12, 24):
                (mode,) = cal.solve_finite(
                    terms,
                    (x, y),
                    sections=n,
                    target=expected,
                    reflectivity=(r, r, 0.1, 0.1),
                    spreading=True,
                )
                errors.append(abs(mode.value - expected))
            with self.subTest(m=m):
                self.assertLess(errors[1], 0.02 * abs(expected))
                self.assertLess(errors[1], 0.27 * errors[0])

    def test_dense_spectrum_of_the_benchmark(self):
        terms = cal.solve_coupling(compare.device())
        length = 20 * compare.PERIOD
        values, _ = compare.spectrum(terms, 20, spreading=True)
        lowest = sorted(values, key=lambda value: -value.imag)[:6]
        for value in lowest:
            (mode,) = cal.solve_finite(
                terms, length, sections=20, target=value, spreading=True
            )
            self.assertAlmostEqual(abs(mode.value - value), 0, delta=1e-7)

    def test_losses_sum_to_the_total(self):
        terms = cal.solve_coupling(structure("ET"))
        for length in (70e-6, (60e-6, 90e-6)):
            modes = cal.solve_finite(
                terms, length, sections=24, target=-1j, count=4, spreading=True
            )
            for mode in modes:
                parts = mode.edge_loss + mode.surface_loss + mode.absorption_loss
                self.assertAlmostEqual(parts / mode.power_loss, 1, delta=1e-7)

    def test_exchange_of_x_and_y(self):
        terms = cal.solve_coupling(structure("CC"))
        sides = 50e-6, 80e-6
        first, second = (
            cal.solve_finite(terms, s, sections=n, target=-1j, spreading=True)[0]
            for s, n in ((sides, (20, 26)), (sides[::-1], (26, 20)))
        )
        self.assertAlmostEqual(abs(first.value - second.value), 0, delta=1e-7)

    def test_large_cavity_barely_changes(self):
        terms = cal.solve_coupling(structure("ET"))
        settings = {
            "sections": 28,
            "target": cal.solve_lasing(terms, 1e-3).modes[0].value,
        }
        without, included = (
            cal.solve_finite(terms, 1e-3, spreading=s, **settings)[0]
            for s in (False, True)
        )
        self.assertNotEqual(without.value, included.value)
        self.assertAlmostEqual(included.power_loss / without.power_loss, 1, delta=2e-3)

    def test_resolved_needs_only_the_grid(self):
        # Reference: Meep finds band A as the lasing mode of this film. Its small loss
        # Reference: hides it without spreading. See benchmarks/finite_3d/README.md.
        guide = compare.device()
        terms = cal.solve_coupling(guide)
        band = cal.solve_periodic(terms, cal.solve_bragg(guide))[0]
        (mode,) = cal.solve_finite(
            terms, 70e-6, sections=28, target=band.detuning * 70e-6, spreading=True
        )
        self.assertTrue(mode.spreading)
        self.assertTrue(mode.resolved)
        self.assertFalse(replace(mode, spreading=False).resolved)
        self.assertLess(
            mode.power_loss, cal.solve_lasing(terms, 70e-6).modes[0].power_loss
        )

    def test_lasing_mode_of_the_film(self):
        guide = compare.device()
        terms = cal.solve_coupling(guide)
        band = cal.solve_periodic(terms, cal.solve_bragg(guide))[0]
        settings = {"sections": 40, "target": band.detuning * 70e-6, "spreading": True}
        (expected,) = cal.solve_finite(terms, 70e-6, **settings)
        first = cal.solve_lasing(terms, 70e-6, spreading=True).modes[0]
        self.assertAlmostEqual(abs(first.value - expected.value), 0, delta=1e-6)

    def test_tilted_loss_of_uncoupled_waves(self):
        # Reference: A wave between two mirrors r loses 2 ln(1/r) / L at any tilt.
        terms = cal.Coupling(ZERO, ZERO, beta=2e7)
        for sides in ((200e-6, 300e-6), (300e-6, 200e-6)):
            result = cal.solve_lasing(
                terms, sides, reflectivity=(0.8, 0.8, 0.5, 0.5), spreading=True
            )
            expected = min(
                2 * math.log(1 / r) / s for r, s in zip((0.8, 0.5), sides, strict=True)
            )
            self.assertAlmostEqual(result.tilted_loss / expected, 1, delta=1e-4)

    def test_tilted_loss_against_the_full_cavity(self):
        terms = cal.solve_coupling(structure("ET"))
        length = 150e-6
        with self.assertWarnsRegex(UserWarning, "would lase next"):
            result = cal.solve_lasing(terms, length, spreading=True)
        self.assertAlmostEqual(
            result.margin, result.tilted_loss - result.modes[0].power_loss
        )
        # Why: The modes with six to eight periods lie near this detuning.
        modes = cal.solve_finite(
            terms,
            length,
            sections=(64, 28),
            target=(5.5e3 - 0.5j * result.tilted_loss) * length,
            count=8,
            spreading=True,
        )
        power = [np.sum(abs(np.fft.fft(m.fields)) ** 2, axis=(0, 1)) for m in modes]
        tilted = [
            m.power_loss
            for m, p in zip(modes, power, strict=True)
            if 5 <= min(np.argmax(p), 64 - np.argmax(p)) <= 8
        ]
        self.assertAlmostEqual(result.tilted_loss / min(tilted), 1, delta=0.03)

    def test_lasing_without_spreading_has_no_tilted_loss(self):
        terms = cal.solve_coupling(structure("ET"))
        self.assertIsNone(cal.solve_lasing(terms, 150e-6).tilted_loss)

    def test_missing_beta(self):
        with self.assertRaisesRegex(ValueError, "beta"):
            cal.solve_lasing(cal.Coupling(ZERO, ZERO), 1e-4, spreading=True)
        with self.assertRaisesRegex(ValueError, "beta"):
            cal.solve_finite(
                cal.Coupling(ZERO, ZERO), 1e-4, sections=8, target=-1j, spreading=True
            )


if __name__ == "__main__":
    unittest.main()
