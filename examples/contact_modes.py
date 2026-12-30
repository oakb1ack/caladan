"""Choose a TE mode in the Liang 2012 circular device with a 300 nm GaAs contact.

The fundamental sits in the contact. Here the mode with the most active
overlap is the laser candidate. Recheck the overlaps during a sweep because
a thicker contact can bind another mode and change the laser mode's order.
"""

import math

from scipy.integrate import quad

import caladan as cal

a = 295e-9
air = cal.Material("air", 1)
clad = cal.Material("AlGaAs", 3.307)
host = cal.Material("GaAs", 3.524)
hole = cal.Circle(a * math.sqrt(0.16 / math.pi), air)
guide = cal.Structure(
    cal.Lattice.square(a),
    [
        cal.Layer(clad, 1500e-9),
        cal.Layer(host, 30e-9),
        cal.Layer(cal.Material("active", 3.553), 64e-9, active=True),
        cal.Layer(host, 40e-9),
        cal.Layer(cal.Material("AlGaAs barrier", 3.279), 40e-9),
        cal.Layer(host, 22e-9),
        cal.Layer(host, 118e-9, pattern=hole),
        cal.Layer(host, 20e-9),
        cal.Layer(clad, 1500e-9),
        cal.Layer(host, 300e-9),
    ],
    lower=clad,
    upper=air,
)


def active_overlap(mode):
    bottom = 0.0
    overlap = 0.0
    for layer in guide.layers:
        top = bottom + layer.thickness
        if layer.active:
            overlap += quad(lambda z: abs(mode.field(z)) ** 2, bottom, top)[0]
        bottom = top
    return overlap


wavelength = 980e-9
k0 = math.tau / wavelength
modes = cal.solve_te_modes(guide, wavelength)
overlaps = [active_overlap(mode) for mode in modes]
print("TE order   effective index   active overlap at 980 nm")
for order, mode in enumerate(modes):
    print(f"{order:8d}   {mode.beta / k0:15.6f}   {overlaps[order]:.4g}")

selected = overlaps.index(max(overlaps))
reference = cal.solve_bragg(guide, mode=selected)
print(f"TE {reference.order} at Bragg: active overlap {reference.active_overlap:.4g}")
assert reference.order == 1
