"""Resolve two synthetic Gaussian lines with a Gaussian spectrometer.

Only the center frequencies come from the periodic solver. Assume integrated
strengths 1 and 0.8 and intrinsic standard deviations of 100 GHz for both
lines. These dark modes at Γ illustrate resolution, not above-threshold
emission. Count maxima with prominence above 1% of the largest peak.
"""

import math

import numpy as np
from near_gamma_bands import structure
from scipy.signal import fftconvolve, find_peaks

import caladan as cal


def gaussian(offset, sigma):
    return np.exp(-0.5 * (offset / sigma) ** 2) / (math.sqrt(math.tau) * sigma)


def observe(grid, spectrum, sigma):
    if sigma == 0:
        return spectrum
    response = gaussian(grid, sigma)
    return fftconvolve(spectrum, response / response.sum(), mode="same")


modes = cal.solve_periodic(cal.solve_coupling(structure), cal.solve_bragg(structure))
gap = (modes[1].omega - modes[0].omega) / (math.tau * 1e9)
print(f"A–B separation: {gap:.3f} GHz")
print("step (GHz)  instrument σ (GHz)  area  apparent separation (GHz)")
for step in (4, 2, 1):
    grid = np.arange(-6000, 6000 + step, step)
    lines = gaussian(grid + gap / 2, 100) + 0.8 * gaussian(grid - gap / 2, 100)
    for sigma in (0, 350, 500):
        measured = observe(grid, lines, sigma)
        area = measured.sum() * step
        assert math.isclose(area, 1.8, rel_tol=1e-12)
        if sigma == 0:
            np.testing.assert_array_equal(measured, lines)
        # Why: Independent Gaussian variances add under convolution.
        width = math.hypot(100, sigma)
        expected = gaussian(grid + gap / 2, width) + 0.8 * gaussian(
            grid - gap / 2, width
        )
        np.testing.assert_allclose(measured, expected, atol=1e-15)
        peaks, _ = find_peaks(measured, prominence=0.01 * measured.max())
        assert len(peaks) == (1 if sigma == 500 else 2)
        if sigma == 0:
            assert abs(grid[peaks[1]] - grid[peaks[0]] - gap) <= step
        split = (
            "unresolved"
            if len(peaks) == 1
            else f"{grid[peaks[1]] - grid[peaks[0]]:.1f}"
        )
        print(f"{step:10.1f}  {sigma:18d}  {area:.2f}  {split}")
