"""Convert one periodic mode of the README device to nm and inverse centimetres.

The field decays as exp(−αx), so power decays as exp(−2αx).
For example, α = 500 /m gives a power loss of 1000 /m, or 10 /cm.
"""

import math

from scipy.constants import c

import caladan as cal

a = 295e-9
gaas = cal.Material("GaAs", 3.52)
algaas = cal.Material("AlGaAs", 3.31)
hole = cal.EquilateralTriangle(0.4 * a, cal.Material("air", 1))
structure = cal.Structure(
    cal.Lattice.square(a),
    [cal.Layer(gaas, 80e-9), cal.Layer(gaas, 90e-9, pattern=hole)],
    lower=algaas,
    upper=algaas,
)

reference = cal.solve_bragg(structure)
mode = cal.solve_periodic(cal.solve_coupling(structure), reference)[0]
shift = c * mode.detuning / reference.group_index
omega = reference.omega + shift
wavelength_nm = math.tau * c / omega * 1e9
power_loss_cm = 2 * mode.amplitude_loss / 100

assert math.isclose(omega, mode.omega)
assert math.isclose(power_loss_cm, mode.power_loss / 100)
print(
    f"Mode {mode.label}: detuning {mode.detuning:.6g} /m, group index {reference.group_index:.6g}"
)
print(f"Angular frequency: {reference.omega:.8g} {shift:+.6g} = {omega:.8g} rad/s")
print(f"Vacuum wavelength: {wavelength_nm:.3f} nm")
print(f"Amplitude loss: {mode.amplitude_loss:.6g} /m")
print(f"Power loss: {power_loss_cm:.6g} /cm")
