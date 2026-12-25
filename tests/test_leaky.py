import math
import unittest

import numpy as np

import caladan as cal
from benchmarks.leakage.run import AIR, CORE, WAVELENGTH, finite_difference, guide
from benchmarks.liang_2012.device import structure


class LeakyTests(unittest.TestCase):
    def test_outgoing_finite_differences(self):
        mode = cal.solve_leaky_te(guide(400e-9), WAVELENGTH, effective_index=1.57)
        errors = []
        for cells in (20, 40, 80):
            beta = finite_difference(cells)
            errors.append(abs(2 * beta.imag / mode.power_loss - 1))
        self.assertLess(errors[-1], 0.001)
        self.assertLess(errors[-1], errors[0] / 14)
        self.assertAlmostEqual(beta.real / mode.beta.real, 1, delta=2e-5)

    def test_field_decays_into_air(self):
        mode = cal.solve_leaky_te(guide(400e-9), WAVELENGTH, effective_index=1.57)
        with np.errstate(over="raise", invalid="raise"):
            self.assertAlmostEqual(mode.field(100e-6), 0)
            near, far = mode.field([600e-9, 100e-6])
        self.assertGreater(abs(near), 0)
        self.assertAlmostEqual(far, 0)

    def test_barrier_limit(self):
        sample = guide(400e-9)
        bound = cal.solve_te(
            cal.Structure(sample.lattice, sample.layers, lower=AIR, upper=AIR),
            WAVELENGTH,
        )
        decay = math.sqrt(bound.beta**2 - (math.tau / WAVELENGTH) ** 2)
        modes = [
            cal.solve_leaky_te(guide(d), WAVELENGTH, effective_index=1.57)
            for d in (600e-9, 800e-9, 1e-6)
        ]
        for a, b in zip(modes[:-1], modes[1:], strict=True):
            self.assertAlmostEqual(
                b.power_loss / a.power_loss, math.exp(-2 * decay * 200e-9), delta=2e-5
            )
        self.assertAlmostEqual(modes[-1].beta.real / bound.beta, 1, delta=1e-8)

    def test_flip_real_stack(self):
        base = structure("CC")
        substrate = cal.Material("GaAs", 3.524)
        lower = cal.Structure(
            base.lattice, base.layers, lower=substrate, upper=base.upper
        )
        upper = cal.Structure(
            base.lattice, base.layers[::-1], upper=substrate, lower=base.upper
        )
        seed = cal.solve_te(base, 980e-9).beta * 980e-9 / math.tau
        a, b = [
            cal.solve_leaky_te(s, 980e-9, effective_index=seed) for s in (lower, upper)
        ]
        self.assertGreater(a.power_loss, 0)
        self.assertAlmostEqual(a.power_loss / b.power_loss, 1, delta=1e-7)
        height = sum(layer.thickness for layer in lower.layers)
        z = np.linspace(-1e-7, height + 1e-7, 101)
        np.testing.assert_allclose(
            a.field(z) / a.field(height / 2),
            b.field(height - z) / b.field(height / 2),
            atol=1e-9,
        )

    def test_invalid_seed_and_loss(self):
        sample = guide(400e-9)
        for index in (0, math.nan, 1, 2):
            with self.assertRaisesRegex(ValueError, "effective_index"):
                cal.solve_leaky_te(sample, WAVELENGTH, effective_index=index)
        lossy = cal.Structure(
            sample.lattice,
            sample.layers,
            lower=cal.Material("loss", 2 + 0.01j),
            upper=CORE,
        )
        with self.assertRaisesRegex(ValueError, "lossless"):
            cal.solve_leaky_te(lossy, WAVELENGTH, effective_index=1.57)
