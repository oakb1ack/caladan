"""Refine the slope of band A on the Liang 2011 slab near Γ.

Run `python examples/group_velocity.py`. Follow the band from Γ along +x
and compare the same point halfway along each successively finer path.
For 32, 64 and 128 steps the signed slopes are −19,251,804, −19,250,190
and −19,249,786 m/s. Each halving reduces the change about fourfold.
The negative sign means frequency falls as kx increases.

An independent derivative of the same four-wave model gives −19,249,651 m/s.
At (k, 0) the matrix derivative is diag(1, −1, u, u) with u = k / hypot(β, k).
Multiply it on the left and right by the corresponding left and right
eigenvectors normalized to unit mutual overlap, then take the real part
and multiply by c / n_g.
"""

import math

import numpy as np

import caladan as cal

a = 295e-9
host = cal.Material("GaAs", 3.57)
clad = cal.Material("AlGaAs", 3.32)
hole = cal.Circle(a * math.sqrt(0.16 / math.pi), cal.Material("air", 1))
layers = [
    cal.Layer(host, 0.2 * a),
    cal.Layer(host, 0.4 * a, pattern=hole),
    cal.Layer(cal.Material("active", math.sqrt(12.8603)), 0.3 * a, active=True),
]
guide = cal.Structure(cal.Lattice.square(a), layers, lower=clad, upper=clad)
reference = cal.solve_bragg(guide)
terms = cal.solve_coupling(guide)
end = 0.008 * math.tau / a
print("Band A at kx = 0.004 × 2π/a, ky = 0")
print("step (rad/m)   dω/ds (m/s)")
for steps in (8, 16, 32, 64, 128):
    path = [(x, 0.0) for x in np.linspace(0, end, steps + 1)]
    bands = cal.solve_bands(terms, reference, path)
    velocity = cal.group_velocity(path, bands)
    print(f"{end / steps:12.2f} {velocity[steps // 2, 0]:13.2f}")
