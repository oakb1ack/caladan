"""Reflection of a quarter-wave mirror against the angle in air.

Light enters through the top surface. By reciprocity, the transmitted fraction is the
same for light that leaves the substrate along the reversed ray.
"""

import math

import caladan as cal

WAVELENGTH = 980e-9
PAIRS = 12
HIGH, LOW = 3.52, 2.95
high, low = cal.Material("GaAs", HIGH), cal.Material("AlAs", LOW)
pair = [cal.Layer(low, WAVELENGTH / 4 / LOW), cal.Layer(high, WAVELENGTH / 4 / HIGH)]
mirror = cal.Structure(
    cal.Lattice.square(295e-9), pair * PAIRS, lower=high, upper=cal.Material("air", 1)
)

# Reference: A quarter-wave stack has the admittance n_H (n_H / n_L)^(2N) in air.
admittance = HIGH * (HIGH / LOW) ** (2 * PAIRS)
expected = ((admittance - 1) / (admittance + 1)) ** 2
normal = cal.solve_stack(mirror, WAVELENGTH).from_upper
assert math.isclose(normal.reflectance, expected, rel_tol=1e-12)

print("angle in air (deg)      NA    R (TE)    R (TM)")
for degrees in range(0, 90, 10):
    angle = math.radians(degrees)
    reflected = []
    for polarization in ("TE", "TM"):
        side = cal.solve_stack(mirror, WAVELENGTH, angle, polarization).from_upper
        assert math.isclose(side.reflectance + side.transmittance, 1, rel_tol=1e-12)
        reflected.append(side.reflectance)
    print(
        f"{degrees:18d}  {math.sin(angle):6.3f}  {reflected[0]:.6f}  {reflected[1]:.6f}"
    )
