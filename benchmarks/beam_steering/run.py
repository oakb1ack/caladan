"""Compare the beam of a rectangular aperture under a linear phase with its transform.

All angles are in degrees. Errors are Caladan minus the reference.
"""

import csv
import math
import sys

import numpy as np
from scipy.optimize import brentq

import caladan as cal

WAVELENGTH = 980e-9
SIDES = (100e-6, 70e-6)
K = math.tau / WAVELENGTH
RAMPS = ((0, 0), (2, 0), (-2, 0), (0, 2), (0, -2), (3, -1.5), (-8, 6))
FIELDS = (
    *("study", "surface", "target_x", "target_y", "cells", "steps"),
    *("peak_x", "peak_y", "width_x", "width_y"),
    *("peak_error_x", "peak_error_y", "width_error_x", "width_error_y"),
)


def cosines(theta_x, theta_y):
    """Return the direction cosines along x and y of the ray at two deflections."""
    tx, ty = np.tan(theta_x), np.tan(theta_y)
    z = 1 / np.sqrt(1 + tx**2 + ty**2)
    return tx * z, ty * z


def deflections(sx, sy):
    """Return the angles in the xz and yz planes of a direction."""
    z = math.sqrt(1 - sx**2 - sy**2)
    return math.atan(sx / z), math.atan(sy / z)


def intensity(theta_x, theta_y, steer):
    """Return the intensity of a continuous aperture with its field along x."""
    # Reference: Jackson, Eq. 10.109. The field along x radiates |n × y|², the
    # Reference: factor 1 - sy², times the squared transform of the aperture.
    s = cosines(theta_x, theta_y)
    x, y = (
        np.sinc((a - b) * side / WAVELENGTH)
        for a, b, side in zip(s, steer, SIDES, strict=True)
    )
    return (1 - s[1] ** 2) * (x * y) ** 2


def reference(steer):
    """Return the peak direction and the full widths at half maximum through it."""
    # Why: The factor 1 - sy² moves the peak along y only.
    side = K * SIDES[1] / 2

    def slope(u):
        s = steer[1] + u / side
        # Why: cot u - 1/u loses digits near zero, where it is -u/3.
        lobe = -u / 3 if abs(u) < 1e-4 else 1 / math.tan(u) - 1 / u
        return side * lobe - s / (1 - s**2)

    peak = deflections(steer[0], steer[1] + brentq(slope, -1, 1, xtol=1e-15) / side)
    top = intensity(*peak, steer)
    widths = []
    for axis, length in enumerate(SIDES):

        def excess(offset, axis=axis):
            angles = list(peak)
            angles[axis] += offset
            return intensity(*angles, steer) / top - 0.5

        reach = 0.8 * WAVELENGTH / length
        widths.append(brentq(excess, 0, reach) - brentq(excess, -reach, 0))
    return peak, widths


def aperture(steer, cells):
    """Return a mode with uniform power and a phase that is linear at cell centers."""
    x, y = (
        np.exp(1j * K * s * ((np.arange(cells) + 0.5) / cells - 0.5) * side)
        for s, side in zip(steer, SIDES, strict=True)
    )
    fields = np.zeros((4, cells, cells), complex)
    fields[2] = np.outer(y, x)
    # Why: Only Ry emits here, with its field along x through both surfaces.
    waves = np.array([[0, 0, 1, 0], [0, 0, 0, 0]])
    zero = np.zeros((4, 4))
    coupling = cal.Coupling(zero, zero, waves=waves, wavenumber=K, lower_waves=waves)
    return cal.FiniteMode(0j, (), fields, 0.0, SIDES, coupling)


def measure(mode, surface, near, steps):
    """Return the peak and widths of the sampled beam near a direction."""
    # Why: The offset keeps every sample away from the exact peak.
    offsets = np.arange(-steps, steps + 1) + 0.3
    x, y = (
        a + offsets * WAVELENGTH / side / steps
        for a, side in zip(near, SIDES, strict=True)
    )
    log = np.log(cal.solve_far_field(mode, x, y, surface=surface).intensity)
    i, j = np.unravel_index(np.argmax(log), log.shape)
    # Why: A quadratic through nine samples also holds the tilt of the contours.
    u, v = np.meshgrid((-1, 0, 1), (-1, 0, 1))
    terms = np.stack([u * 0 + 1, u, v, u * u, u * v, v * v], axis=-1).reshape(9, 6)
    part = log[i - 1 : i + 2, j - 1 : j + 2].ravel()
    _, a, b, aa, ab, bb = np.linalg.lstsq(terms, part, rcond=None)[0]
    du, dv = np.linalg.solve([[2 * aa, ab], [ab, 2 * bb]], [-a, -b])
    peak = x[j] + du * (x[1] - x[0]), y[i] + dv * (y[1] - y[0])
    widths = []
    for axis, angles in enumerate((x, y)):
        points = [np.array([peak[0]]), np.array([peak[1]])]
        points[axis] = np.append(angles, peak[axis])
        beam = cal.solve_far_field(mode, *points, surface=surface)
        cut = beam.intensity.ravel()
        cut = cut[:-1] / cut[-1]
        above = np.flatnonzero(cut >= 0.5)
        low, high = above[0], above[-1]
        left = np.interp(0.5, cut[low - 1 : low + 1], angles[low - 1 : low + 1])
        right = np.interp(-0.5, -cut[high : high + 2], angles[high : high + 2])
        widths.append(right - left)
    return peak, widths


def case(study, surface, target, cells, steps):
    steer = cosines(*np.radians(target))
    expected = np.ravel(reference(steer))
    found = np.ravel(measure(aperture(steer, cells), surface, expected[:2], steps))
    values = np.degrees([*found, *(found - expected)])
    return (study, surface, *target, cells, steps, *(f"{v:.7f}" for v in values))


def main():
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(FIELDS)
    for target in RAMPS:
        for surface in ("upper", "lower"):
            writer.writerow(case("ramp", surface, target, 256, 32))
    for cells in (32, 64, 128, 256, 512):
        writer.writerow(case("cells", "upper", (-8, 6), cells, 64))
    for steps in (4, 8, 16, 32, 64):
        writer.writerow(case("angles", "upper", (-8, 6), 512, steps))


if __name__ == "__main__":
    main()
