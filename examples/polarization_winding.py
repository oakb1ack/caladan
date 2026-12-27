"""Count turns of the polarization axis around the center of a finite beam.

Run `python examples/polarization_winding.py`. On the upper surface the
analyzer axes start at +x and +y and tilt with each ray. This measures a
finite far-field texture. It cannot establish a Bloch-state invariant or a
bound state in an infinite periodic slab.
"""

import math

import numpy as np

import caladan as cal


def winding(contour):
    """Return signed turns for Stokes samples in order around a closed loop.

    The axis repeats after half a turn, so a loop can have half-integer
    winding. Sample closely enough that the axis turns less than 90 degrees
    between neighbors. Larger turns can look like smaller turns in reverse.
    """
    if contour.s0.ndim != 1 or contour.s0.size < 3:
        raise ValueError("sample at least three points along the contour")
    if not np.isfinite(contour.orientation).all():
        raise ValueError("undefined polarization axis on the contour")

    # Why: S1 + i S2 has twice the axis angle. Include the last-to-first step
    # Why: before halving the accumulated phase to cross the ±π/2 cut safely.
    z = contour.s1 + 1j * contour.s2
    z = z / abs(z)
    steps = np.angle(np.roll(z, -1) * z.conj())
    if np.any(np.isclose(abs(steps), math.pi)):
        raise ValueError("ambiguous quarter turn, refine the contour")
    return round(steps.sum() / math.tau) / 2


def square(angles, stride):
    """Walk counterclockwise from bottom left, visiting each corner once."""
    lo, hi = (np.argmin(abs(angles - a)) for a in np.radians([-0.4, 0.4]))
    edge = np.arange(lo, hi, stride)
    low, high = np.full_like(edge, lo), np.full_like(edge, hi)
    x = np.concatenate((edge, high, hi + lo - edge, low))
    y = np.concatenate((low, edge, high, hi + lo - edge))
    return y, x


def main():
    if __package__:
        from .far_field import HOLES, far_field
    else:
        from far_field import HOLES, far_field

    for name, hole in HOLES.items():
        mode, beam = far_field(hole)
        if not mode.resolved:
            raise ValueError("refine the finite cavity mesh")
        s = beam.stokes()
        center = np.argmin(abs(beam.theta_x))
        print(f"{name} holes, on-axis intensity / peak {s.s0[center, center]:.3g}")
        for stride in (8, 4, 2, 1):
            indices = square(beam.theta_x, stride)
            contour = cal.Stokes(*(v[indices] for v in (s.s0, s.s1, s.s2, s.s3)))
            print(f"  {contour.s0.size:3d} samples, winding {winding(contour):.2f}")


if __name__ == "__main__":
    main()
