"""Group delay of light reflected by a mirror.

A pulse exp(-iωt) returns after τ = dφ/dω, where φ is the phase of reflection. Here
τ is the real part of -i r'(ω) / r, which needs no phase and so has no false spike
where the phase wraps. The imaginary part is -d ln|r| / dω, which shifts the center
frequency of a pulse. The reference plane is the outer face of the stack, on the side
of the light. Each index is constant, so material dispersion adds no delay.
"""

import cmath
import math

from scipy.constants import c

import caladan as cal

WAVELENGTH = 980e-9
CENTER = math.tau * c / WAVELENGTH
HIGH, LOW = 3.52, 2.95


def stack(films, lower):
    """Films of (index, thickness) from bottom to top, under air."""
    layers = [cal.Layer(cal.Material(f"n{n}", n), d) for n, d in films]
    outer = (cal.Material("lower", lower), cal.Material("air", 1))
    return cal.Structure(
        cal.Lattice.square(295e-9), layers, lower=outer[0], upper=outer[1]
    )


def reflection(mirror, omega):
    return cal.solve_stack(mirror, math.tau * c / omega).from_upper.reflection


def delay(mirror, omega, step):
    """Complex delay in seconds from a central difference, or NaN at a zero of r."""
    r = reflection(mirror, omega)
    below, above = (reflection(mirror, omega + s) for s in (-step, step))
    # Why: The phase jumps by π at a zero. If r changes by more than itself within
    # Why: the step, a zero is too close to tell the delay.
    if abs(r) <= max(abs(above - r), abs(below - r)):
        return complex(math.nan, math.nan)
    return -1j * (above - below) / (2 * step * r)


# Reference: Light crosses a spacer of air twice, so τ = 2d/c at any frequency.
spacer = stack([(1, 5e-6)], lower=HIGH)
exact = 2 * 5e-6 / c
errors = [abs(delay(spacer, CENTER, CENTER * h) / exact - 1) for h in (1e-3, 5e-4)]
print(f"5 um spacer: {delay(spacer, CENTER, CENTER * 1e-5).real * 1e15:.4f} fs")
print(f"2d/c:        {exact * 1e15:.4f} fs")
assert errors[1] < 1e-3 and math.isclose(errors[0] / errors[1], 4, rel_tol=0.01)

# Reference: A half-wave film between equal media reflects nothing.
film = stack([(HIGH, WAVELENGTH / 2 / HIGH)], lower=1)
undefined = delay(film, CENTER, CENTER * 1e-5)
print(f"half-wave film in air, where r = 0: {undefined.real} fs")
assert cmath.isnan(undefined)

pair = [(LOW, WAVELENGTH / 4 / LOW), (HIGH, WAVELENGTH / 4 / HIGH)]
mirror = stack(pair * 40, lower=HIGH)
# Reference: To first order in the detuning, a thick quarter-wave mirror whose high
# Reference: index faces air returns light after λ / 2c(n_H - n_L) at the center.
expected = WAVELENGTH / (2 * c * (HIGH - LOW))
assert math.isclose(delay(mirror, CENTER, CENTER * 1e-5).real, expected, rel_tol=1e-4)

# Why: The phase is ±π at the center, so this shows the error that delay avoids.
step = CENTER * 1e-5
phases = [cmath.phase(reflection(mirror, CENTER + s)) for s in (-step, step)]
print(f"\nmirror at the center: {expected * 1e15:.4f} fs expected")
print(f"from wrapped phases:  {(phases[1] - phases[0]) / (2 * step) * 1e15:.0f} fs")

# Why: The error of a central difference falls fourfold when the step halves.
steps = (1e-3, 5e-4, 2.5e-4)
print("\nω / center       R   delay (fs) at relative steps of 1e-3, 5e-4 and 2.5e-4")
for relative in (0.95, 0.96, 0.98, 1, 1.02, 1.04, 1.05):
    omega = relative * CENTER
    power = abs(reflection(mirror, omega)) ** 2
    coarse, medium, fine = (delay(mirror, omega, CENTER * h).real for h in steps)
    assert math.isclose((coarse - medium) / (medium - fine), 4, rel_tol=0.05)
    row = "  ".join(f"{t * 1e15:8.4f}" for t in (coarse, medium, fine))
    print(f"{relative:10.2f}  {power:.4f}   {row}")
