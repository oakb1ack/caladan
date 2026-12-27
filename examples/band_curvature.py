"""Refine the angular-frequency Hessian of band A at Γ.

Run `python examples/band_curvature.py`. In the Liang 2011 stack, compare a
circle and a right triangle of equal area. The triangle keeps x-y exchange
symmetry but loses the quarter turn, so equal axial curvatures can hide
different curvatures along the two diagonals.

As the step falls from 2000 to 1000 to 500 rad/m, the triangle's mixed
derivative goes from 96.374 to 96.400 to 96.406 m²/s. The change falls by
about four each time. At the finest step its principal curvatures are
−539.68 and −346.87 m²/s. Both are −216.47 m²/s for the circle.
"""

import math

import numpy as np

import caladan as cal

a = 295e-9
host = cal.Material("GaAs", 3.57)
clad = cal.Material("AlGaAs", 3.32)
air = cal.Material("air", 1)
active = cal.Material("active", math.sqrt(12.8603))
holes = {
    "circle": cal.Circle(a * math.sqrt(0.16 / math.pi), air),
    "triangle": cal.RightIsoscelesTriangle(a * math.sqrt(0.32), air),
}

for name, hole in holes.items():
    stack = cal.Structure(
        cal.Lattice.square(a),
        [
            cal.Layer(host, 0.2 * a),
            cal.Layer(host, 0.4 * a, pattern=hole),
            cal.Layer(active, 0.3 * a, active=True),
        ],
        lower=clad,
        upper=clad,
    )
    reference = cal.solve_bragg(stack)
    terms = cal.solve_coupling(stack)
    print(f"{name}, band A at Γ, curvature in m²/s")
    print("step (rad/m)          xx          xy          yy")
    for step in (8000, 4000, 2000, 1000, 500):
        h = cal.band_curvature(terms, reference, 0, step=step)
        print(f"{step:12d}{h[0, 0]:12.5f}{h[0, 1]:12.5f}{h[1, 1]:12.5f}")
    low, high = np.linalg.eigvalsh(h)
    print(f"principal curvatures {low:.2f}, {high:.2f} m²/s")
