"""Compare diffusion around a uniform round pump with the radial solution.

Every error is relative to the density under a wide pump, or to the injected current
of the ideal disk.
"""

import csv
import math
import sys

import numpy as np
from scipy.constants import e
from scipy.special import i0, i1, k0, k1

import caladan as cal

RADIUS = 20e-6
THICKNESS = 5e-9
CURRENT_DENSITY = 1e7
PROFILE_RADIUS = 3 * RADIUS
# Why: Only the lifetime matters without light, radiative or Auger recombination.
MEDIUM = cal.GainMedium(
    differential_gain=1.7e-19,
    transparency_density=1.7e24,
    gain_clamp=1e22,
    index_clamp=1e22,
    henry=1,
    absorption_cross_section=0,
    lifetime=1.5e-9,
    radiative=0,
    auger=0,
)
FIELDS = (
    *("study", "diffusion_length_um", "pump", "box_um", "cells"),
    *("center", "center_error", "profile_error", "inside_error", "total_error"),
)


def radial(r, radius, spread):
    """Return the density in an unbounded plane as a fraction of the plateau."""
    # Reference: Inside, n = 1 - A I0(r/L). Outside, n = B K0(r/L). Continuity of n and
    # Reference: dn/dr at r = a and I0(z) K1(z) + I1(z) K0(z) = 1/z fix A and B.
    edge = radius / spread
    inner = 1 - edge * k1(edge) * i0(np.minimum(r, radius) / spread)
    outer = edge * i1(edge) * k0(np.maximum(r, radius) / spread)
    return np.where(r < radius, inner, outer)


def coverage(edges, radius):
    """Return the exact fraction of each square cell that the disk covers."""

    def corner(x, y):
        """Area of the disk between the axes and the lines at x and y."""
        x, y = np.minimum(abs(x), radius), np.minimum(abs(y), radius)
        start = np.minimum(np.sqrt(radius**2 - y**2), x)

        def under(t):
            return (
                t * np.sqrt(radius**2 - t**2) + radius**2 * np.arcsin(t / radius)
            ) / 2

        return start * y + under(x) - under(start)

    sign = np.sign(edges)
    area = np.outer(sign, sign) * corner(edges[None], edges[:, None])
    width = edges[1] - edges[0]
    return np.clip(np.diff(np.diff(area, axis=0), axis=1) / width**2, 0, 1)


def case(study, spread, pump, box, cells):
    """Return the errors of one map. cells is odd, so that a cell has its center at 0."""
    edges = (np.arange(cells + 1) / cells - 0.5) * box
    x = (edges[1:] + edges[:-1]) / 2
    r = np.hypot(x, x[:, None])
    covered = coverage(edges, RADIUS)
    shape = covered if pump == "area" else (r <= RADIUS).astype(float)
    diffusion = spread**2 / MEDIUM.lifetime
    result = cal.solve_carriers(
        MEDIUM, CURRENT_DENSITY * shape, box, THICKNESS, diffusion
    )
    density = result.density * e * THICKNESS / (CURRENT_DENSITY * MEDIUM.lifetime)
    error = density - radial(r, RADIUS, spread)
    disk = math.pi * RADIUS**2
    edge = RADIUS / spread
    # Reference: The integral of the inner solution over the disk.
    inside = 1 - 2 * i1(edge) * k1(edge)
    middle = cells // 2
    values = (
        density[middle, middle],
        error[middle, middle],
        abs(error[r <= PROFILE_RADIUS]).max(),
        np.sum(density * covered) * (box / cells) ** 2 / disk - inside,
        result.recombined * e / (CURRENT_DENSITY * disk) - 1,
    )
    labels = (study, f"{spread * 1e6:g}", pump, f"{box * 1e6:g}", cells)
    return (*labels, *(f"{value:.9f}" for value in values))


def main():
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(FIELDS)
    for spread in (5e-6, 20e-6):
        for pump in ("center", "area"):
            for cells in (61, 121, 241, 481):
                writer.writerow(case("grid", spread, pump, 240e-6, cells))
        # Why: The cells stay 1 µm wide while the box grows.
        for cells in (61, 81, 121, 161, 241):
            writer.writerow(case("box", spread, "area", cells * 1e-6, cells))


if __name__ == "__main__":
    main()
