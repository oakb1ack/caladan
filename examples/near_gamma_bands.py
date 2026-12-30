"""Print four tracked bands along two paths near Γ in the Liang 2011 slab.

Run `python examples/near_gamma_bands.py`. A track number is a position
returned by solve_bands, not the A–D frequency rank at every point.
Sorting by that rank again can switch physical branches near a crossing.
The two degenerate modes at Γ have no distinct identity there; their track
numbers need not mean the same thing on the axial and diagonal paths.

The RCWA benchmark in benchmarks/rcwa compares the Liang 2011 stack with
16% circular or equilateral triangular holes of index 2.5 or 3 out to
0.03 × 2π/a. This example uses its circular, index-2.5 case out to 0.01 × 2π/a.
"""

import math
from itertools import permutations

import numpy as np
from scipy.constants import c

import caladan as cal

a = 295e-9
host = cal.Material("GaAs", 3.57)
clad = cal.Material("AlGaAs", 3.32)
hole = cal.Circle(a * math.sqrt(0.16 / math.pi), cal.Material("hole", 2.5))
structure = cal.Structure(
    cal.Lattice.square(a),
    [
        cal.Layer(host, 0.2 * a),
        cal.Layer(host, 0.4 * a, pattern=hole),
        cal.Layer(cal.Material("active", math.sqrt(12.8603)), 0.3 * a, active=True),
    ],
    lower=clad,
    upper=clad,
)


def spectrum(modes):
    """Return the paired detunings and power losses, both in inverse metres."""
    return [(mode.detuning, mode.power_loss) for mode in modes]


if __name__ == "__main__":
    reference = cal.solve_bragg(structure)
    terms = cal.solve_coupling(structure)
    gamma = cal.solve_periodic(terms, reference)
    fractions = (0.0, 0.001, 0.002, 0.005, 0.01)
    diagonal = 1 / math.sqrt(2)
    print("path  |k|/(2π/a)  track  wavelength (nm)  power loss (/cm)")
    for name, ux, uy in (("Γ–X", 1.0, 0.0), ("Γ–M", diagonal, diagonal)):
        path = [(q * math.tau / a * ux, q * math.tau / a * uy) for q in fractions]
        bands = cal.solve_bands(terms, reference, path)
        # Why: A degenerate pair can change order without changing the spectrum.
        assert any(
            np.allclose(spectrum(bands[0]), spectrum(order), rtol=1e-9, atol=1e-7)
            for order in permutations(gamma)
        )
        for q, modes in zip(fractions, bands, strict=True):
            for track, mode in enumerate(modes, 1):
                wavelength_nm = math.tau * c / mode.omega * 1e9
                print(
                    f"{name:>4}  {q:9.3f}  {track:5d}  {wavelength_nm:15.5f}"
                    f"  {mode.power_loss / 100:16.5f}"
                )
