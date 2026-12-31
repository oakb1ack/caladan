"""Collect light from a 300 µm cavity with one quantum well.

Hold the mode and beam shape fixed as current rises. An ideal objective in air
accepts rays within asin(NA) after transmission through the cladding surface.
power_fraction divides the transmitted cone power by all passive mode losses.
Divide by the upward share of those losses to get the fraction of result.upward
that reaches the objective. Counting upward escape twice would understate it.
"""

import math

import numpy as np

import caladan as cal

PERIOD = 295e-9
LENGTH = 300e-6

gaas = cal.Material("GaAs", 3.524)
hole = cal.EquilateralTriangle(
    PERIOD * math.sqrt(0.64 / math.sqrt(3)), cal.Material("air", 1)
)
structure = cal.Structure(
    cal.Lattice.square(PERIOD),
    [
        cal.Layer(gaas, 100e-9),
        cal.Layer(cal.Material("quantum well", 3.673), 5e-9, active=True),
        cal.Layer(gaas, 40e-9),
        cal.Layer(gaas, 118e-9, pattern=hole),
        cal.Layer(gaas, 40e-9),
    ],
    lower=cal.Material("n-AlGaAs", 3.307),
    upper=cal.Material("p-AlGaAs", 3.307),
)
# Reference: Wenzel et al., IEEE JQE 61(1), 2025, Table II, for wells at 1070 nm.
medium = cal.GainMedium(
    differential_gain=1.7e-19,
    transparency_density=1.7e24,
    gain_clamp=1e22,
    index_clamp=1e22,
    henry=1,
    absorption_cross_section=16e-22,
    lifetime=1.5e-9,
    radiative=1.6e-16,
    auger=4e-42,
)
reference = cal.solve_bragg(structure)
mode = cal.solve_lasing(cal.solve_coupling(structure), LENGTH).modes[0]
result = cal.solve_light_current(
    structure,
    reference,
    mode,
    medium,
    np.r_[0, 0.1, 0.25:2.01:0.25],
    injection_efficiency=0.9,
)

print(f"threshold {result.threshold_current:.3f} A, slope {result.slope:.3f} W/A")
print("current (A)  density (1e18/cm3)  up (W)  down (W)  edge (W)  absorbed (W)")
for i, current in enumerate(result.current):
    print(
        f"{current:11.2f}  {result.density[i] / 1e24:18.2f}  {result.upward[i]:6.3f}"
        f"  {result.downward[i]:8.3f}  {result.edge[i]:8.3f}  {result.absorbed[i]:12.3f}"
    )

assert mode.resolved
apertures = (0.002, 0.005, 0.02, 0.04)
upward_share = mode.upward_loss / mode.power_loss
# Why: A wide cone around this narrow beam approaches normal Fresnel transmission.
index = math.sqrt(structure.upper.epsilon.real)
transmission = 4 * index / (index + 1) ** 2
print(f"Wide cone limit for a paraxial beam: {transmission:.5f}")
print("samples per axis   fraction of upward power at NA", *apertures)
samples = []
for points in (121, 241, 481):
    angles = np.linspace(-0.041, 0.041, points)
    beam = cal.solve_far_field(mode, angles, angles, structure=structure)
    fractions = (
        np.array([beam.power_fraction(math.asin(na)) for na in apertures])
        / upward_share
    )
    samples.append(fractions)
    print(f"{points:16d}", *(f"{f:.6f}" for f in fractions))

np.testing.assert_allclose(samples[-2], samples[-1], atol=1e-4, rtol=0)
assert np.all(np.diff(fractions) > 0)
assert math.isclose(fractions[-1], transmission, rel_tol=0.02)
collected = result.upward[:, None] * fractions
assert np.all(collected[result.current < result.threshold_current] == 0)
print("current (A)  collected power (W) at NA", *apertures)
for current, powers in zip(result.current, collected, strict=True):
    print(f"{current:11.2f}", *(f"{power:8.4f}" for power in powers))
