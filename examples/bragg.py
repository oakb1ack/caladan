"""Liang 2011 Fig. 5(a) averaged guide at filling fraction 0.16."""

import math

from scipy.constants import c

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
ref = cal.solve_bragg(guide)
print("omega*a/(2*pi*c)", ref.omega * a / (math.tau * c))
print("effective index", ref.effective_index)
print("beta - 2*pi/a (rad/m)", ref.residual)
print("overlaps from bottom to top", ref.overlaps)
print("active", ref.active_overlap, "patterned", ref.patterned_overlap)
print("z/a  sqrt(a)*field")
for i in range(-20, 30):
    x = i / 10
    print(f"{x:4.1f} {math.sqrt(a) * ref.mode.field(x * a):.8f}")
