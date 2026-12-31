"""Infer edge and distributed loss from the threshold loss of a cavity length series.

Assume the power loss P(L) = P0 + C2/L² + C3/L³ of a large square cavity. P0 is the
loss of the infinite lattice with absorption. Surface loss above it falls as 1/L², and
edge loss as 1/L³. A measured series gives only P(L), so the fit is compared here with
the parts that the solver computes separately. Every loss is a power loss in 1/cm,
twice the amplitude loss.

The fit finds P0 but not the edge loss. Surface loss has a negative 1/L³ term of its
own, which the total cannot tell from edge loss, however small the residual is.
"""

import numpy as np
from electrode import structure

import caladan as cal

LENGTHS = np.array([50, 70, 100, 140, 200, 280, 400, 560, 800]) * 1e-6
ABSORPTION = 5e2
SHOWN = 280e-6

coupling = cal.solve_coupling(structure)
band = cal.solve_periodic(coupling, cal.solve_bragg(structure))[1]
infinite = band.power_loss + ABSORPTION


def series(sections):
    """Return band-edge mode B from the longest to the shortest cavity."""
    modes = []
    value = band.detuning - 0.5j * infinite
    for length in LENGTHS[::-1]:
        (mode,) = cal.solve_finite(
            coupling,
            length,
            sections=sections,
            target=value * length,
            loss=ABSORPTION,
        )
        value = mode.value / length
        modes.append(mode)
    (track,) = cal.track_finite_modes([mode] for mode in modes)
    assert None not in track.modes and min(track.overlaps[1:]) > 0.98
    return modes[::-1]


def fit(lengths, losses):
    """Return P0, C2 and C3 with the least relative error, and the largest error."""
    terms = lengths[:, None] ** -np.array([0.0, 2.0, 3.0])
    scale = terms[0]
    matrix = terms / scale / losses[:, None]
    found = np.linalg.lstsq(matrix, np.ones(len(losses)), rcond=None)[0]
    return found / scale, abs(matrix @ found - 1).max()


modes = series(28)
losses, edge, surface = (
    np.array([getattr(mode, name) for mode in modes])
    for name in ("power_loss", "edge_loss", "surface_loss")
)
print("Direct losses (1/cm)")
print("L (µm)     total      edge   surface  absorbed")
for mode, length in zip(modes, LENGTHS, strict=True):
    parts = (mode.power_loss, mode.edge_loss, mode.surface_loss, mode.absorption_loss)
    print(f"{length * 1e6:6.0f}", *(f"{part / 100:9.3f}" for part in parts))

shown = int(np.argmin(abs(LENGTHS - SHOWN)))
direct = infinite, edge[shown], losses[shown] - edge[shown]
print(
    f"\nInferred losses (1/cm), with edge and distributed loss at {SHOWN * 1e6:.0f} µm"
)
print("shortest (µm)  infinite   edge  distributed  largest residual")
for first in range(6):
    (constant, square, cube), residual = fit(LENGTHS[first:], losses[first:])
    inferred = constant, cube / SHOWN**3, constant + square / SHOWN**2
    print(
        f"{LENGTHS[first] * 1e6:13.0f}  {inferred[0] / 100:8.3f}  {inferred[1] / 100:5.3f}"
        f"  {inferred[2] / 100:11.3f}  {residual:16.2%}"
    )
print(f"{'direct':>13}  {direct[0] / 100:8.3f}  {direct[1] / 100:5.3f}", end="")
print(f"  {direct[2] / 100:11.3f}")
assert abs(constant / infinite - 1) < 0.002

# Why: The direct parts show where the 1/L³ term of the total comes from.
parts = [fit(LENGTHS[first:], part[first:])[0][2] for part in (edge, surface)]
print("\n1/L³ coefficients of the same cavities (1/cm at 280 µm)")
for name, value in zip(
    ("edge", "surface", "sum", "total"), (*parts, sum(parts), cube), strict=True
):
    print(f"{name:>8} {value / SHOWN**3 / 100:7.3f}")

finer = np.array([mode.power_loss for mode in series(40)])
refined = fit(LENGTHS[first:], finer[first:])[0]
print(
    f"40 instead of 28 sections change the last fit by {refined[0] / constant - 1:.2%}"
)
print(f"in P0 and {refined[2] / cube - 1:.2%} in the inferred edge loss.")
