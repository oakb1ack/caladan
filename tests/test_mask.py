import importlib.util
import tempfile
import unittest
from pathlib import Path

import numpy as np

import caladan as cal
from benchmarks.mask.run import PERIOD, design, geometry, readback


@unittest.skipUnless(importlib.util.find_spec("gdstk"), "gdstk is not installed")
class MaskTests(unittest.TestCase):
    def setUp(self):
        folder = tempfile.TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        self.path = Path(folder.name) / "mask.gds"

    def test_polygon_round_trip(self):
        stack = design("polygon")
        cal.write_gds(self.path, stack, 3 * PERIOD, unit=1e-10)
        loaded = readback(stack, self.path)
        for found, intended in zip(geometry(loaded), geometry(stack), strict=True):
            np.testing.assert_allclose(found, intended, atol=1e-12)
        self.assertEqual(loaded.upper, stack.upper)
        self.assertEqual(loaded.lower, stack.lower)
        self.assertEqual(loaded.layers[1], stack.layers[1])

    def test_fill_fraction_matches_the_area_in_the_file(self):
        import gdstk

        for shape in ("double", "polygon"):
            stack = design(shape)
            cal.write_gds(self.path, stack, 3 * PERIOD)
            library = gdstk.read_gds(self.path)
            area = sum(p.area() for p in library.top_level()[0].get_polygons())
            fill, _ = geometry(readback(stack, self.path))
            self.assertAlmostEqual(
                fill, area * library.unit**2 / (9 * PERIOD**2), places=12
            )

    def test_reject_shifted_array(self):
        stack = design("double")
        for origin in ((PERIOD, 0), (PERIOD / 2, 0)):
            cal.write_gds(self.path, stack, 3 * PERIOD, origin=origin)
            with self.assertRaises(ValueError):
                readback(stack, self.path)

    def test_reject_incomplete_array_and_wrong_layer(self):
        stack = design("double")
        for length, layer in ((PERIOD, 1), (3 * PERIOD, 2)):
            cal.write_gds(self.path, stack, length, layer=layer)
            with self.assertRaises(ValueError):
                readback(stack, self.path)
