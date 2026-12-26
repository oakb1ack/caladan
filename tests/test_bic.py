import unittest

import numpy as np

from benchmarks.gme.bic import check_channels, slab_model, trace, winding


class BoundStateTests(unittest.TestCase):
    def test_protected_zero_and_axis(self):
        terms, ref = slab_model(10)
        _, vectors, field, decay = trace(terms, ref, 0.001, 32)
        self.assertLess(abs(decay[0]), 1e-18)
        self.assertGreater(decay[1:].min(), 1e-8)
        np.testing.assert_allclose(terms.lower_waves @ vectors, field, atol=1e-10)
        ring = field[:, 1:]
        self.assertAlmostEqual(winding(ring), 1)
        self.assertAlmostEqual(winding(ring[:, ::-1]), -1)
        phase = np.exp(1j * np.arange(32) ** 2)
        self.assertAlmostEqual(winding(ring * phase), 1)

    def test_broken_half_turn(self):
        _, _, field, decay = trace(*slab_model(10, satellite=True), 0.001, 32)
        self.assertGreater(decay[0], 1e-8)
        self.assertAlmostEqual(winding(field[:, 1:]), 0)

    def test_undefined_axis(self):
        for y in (0, 1j):
            with self.assertRaises(ValueError):
                winding(np.array([[abs(y)], [y]]))

    def test_guided_grazing_or_multiple_orders(self):
        for f in (0.005, 0.01, 1.1):
            with self.assertRaises(ValueError):
                check_channels(np.array([[0.01, 0]]), f)
