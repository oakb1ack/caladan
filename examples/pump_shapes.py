"""Compare circular pumps at equal current on a 60 × 40 µm cavity.

Use the Liang slab for the optical weights and illustrative Wenzel carrier
parameters throughout its active layer. Hold the resolved mode fixed and
neglect stimulated emission and side escape. The overlap is the carrier
density averaged with the cell intensities. Diffusion lengths below use
the lifetime alone. The broad case is a numerical limit.

The disk radius is twice the Gaussian standard deviation, giving the
same mean square radius before clipping. Halve the carrier cell width
at each step while holding the optical cells fixed.
"""

import math

import numpy as np
from carriers import WENZEL_2025 as medium
from near_gamma_bands import structure
from scipy.constants import e

import caladan as cal

sides = (60e-6, 40e-6)
thickness = sum(layer.thickness for layer in structure.layers if layer.active)
current = 0.02
radius = 12e-6
coupling = cal.solve_coupling(structure)
mode = cal.solve_lasing(coupling, sides, sections=(30, 20)).modes[0]
assert mode.resolved
intensity = np.sum(abs(mode.fields) ** 2, axis=0)
weights = intensity / intensity.sum()

print("Peak and mode-weighted carrier densities in 1e24/m³")
print(
    "pump   cell (µm)  current (mA)  peak J (A/cm²)  L (µm)   peak n   overlap   balance error"
)
ny, nx = weights.shape
for factor in (1, 2, 4, 8):
    rows, columns = ny * factor, nx * factor
    area = math.prod(sides) / (rows * columns)
    x = ((np.arange(columns) + 0.5) / columns - 0.5) * sides[0]
    y = ((np.arange(rows) + 0.5) / rows - 0.5) * sides[1]
    r = np.hypot(x, y[:, None]) / radius
    for name, shape in (("top-hat", r <= 1), ("Gaussian", np.exp(-2 * r**2))):
        pump = current * shape / (area * shape.sum())
        if name == "top-hat" and factor == 8:
            assert math.isclose(
                pump.max(), current / (math.pi * radius**2), rel_tol=0.005
            )
        for length in (1e-6, 20e-6):
            diffusion = length**2 / medium.lifetime
            result = cal.solve_carriers(medium, pump, sides, thickness, diffusion)
            total = result.injected * e
            balance = result.recombined / result.injected - 1
            assert math.isclose(total, current, rel_tol=1e-12)
            assert abs(balance) < 1e-8
            cells = result.density.reshape(ny, factor, nx, factor)
            overlap = np.sum(weights * cells.mean(axis=(1, 3)))
            print(
                f"{name:8} {math.sqrt(area) * 1e6:6.2f} {total * 1e3:12.3f} "
                f"{pump.max() / 1e4:14.1f} {length * 1e6:7.1f} "
                f"{result.density.max() / 1e24:9.4f} {overlap / 1e24:9.4f} {balance:14.2e}"
            )
