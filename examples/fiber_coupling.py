"""Coupling of two beams into the Gaussian mode of a fiber.

An ideal lens images the fiber core onto the center of the cavity. The beams are those
of far_field.py. Circular holes give a ring that couples nothing, although it carries
power. The last column compares with all the power that the mode loses, also through its
edges and the other surface.
"""

import math

import numpy as np
from far_field import HOLES, LENGTH, far_field

for name, hole in HOLES.items():
    mode, beam = far_field(hole)
    emitted = beam.power_fraction()
    wavelength = math.tau / mode.coupling.wavenumber
    print(f"{name}: {emitted:.3f} of the lost power lies in the window")
    print("  waist (um)  divergence (deg)  overlap  coupled share")
    for waist in np.array([0.3, 0.4, 0.5, 0.6]) * LENGTH:
        divergence = math.asin(wavelength / (math.pi * waist))
        # Why: Two orthogonal polarizations together hold every polarization.
        overlap = sum(
            abs(beam.overlap(beam.gaussian(divergence, polarization=axis))) ** 2
            for axis in ((1, 0), (0, 1))
        )
        print(
            f"  {waist * 1e6:10.0f}  {math.degrees(divergence):16.2f}  {overlap:7.4f}"
            f"  {overlap * emitted:13.4f}"
        )
