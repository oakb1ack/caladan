"""Compare a Fan slab with Legume using the four resonant Fourier harmonics.

Wavevectors are in 2π/a. Frequencies and power decay rates are in 2πc/a, and their ratio
is the radiative Q. Legume reports the imaginary frequency, which is half the power decay.
Caladan uses the fundamental TE guide and repeated scattering at cutoff 15. Legume uses
the sector of the symmetric slab with an even in-plane electric field.

Match modes by the field at the midplane. Project Legume's Ey at (±1, 0) and Ex at (0, ±1)
in Rx, Sx, Ry, Sy order and maximize the summed squared overlap. The bright pair at Γ is
degenerate, so compare its mean and the largest angle between the two subspaces. Labels
follow Caladan's order in frequency, which Legume reverses along the diagonal.
"""

import csv
import math
import sys

import numpy as np
from scipy.constants import c
from scipy.optimize import linear_sum_assignment

import caladan as cal
from benchmarks.quality import radiative_q

A = 1e-6
POINTS = [(0, 0), (0.003, 0), (0.006, 0), (0.003, 0.003), (0.006, 0.006)]
BASIS = [0, 3, 4, 7, 8, 11, 12]


def slab_model(cutoff, satellite=False):
    air = cal.Material("air", 1)
    holes = [cal.Circle(0.1 * A, air)]
    if satellite:
        holes.append(cal.Circle(0.03 * A, air, (0.24 * A, 0.13 * A)))
    slab = cal.Layer(cal.Material("host", math.sqrt(12)), 0.5 * A, pattern=holes)
    stack = cal.Structure(cal.Lattice.square(A), [slab], lower=air, upper=air)
    ref = cal.solve_bragg(stack, mode=0)
    return cal.solve_coupling(stack, cutoff=cutoff, mode=0), ref


def our_modes():
    terms, ref = slab_model(15)
    for point in POINTS:
        modes = cal.solve_periodic(terms, ref, math.tau / A * np.array(point))
        vectors = np.column_stack([m.amplitudes for m in modes])
        f = np.array([m.omega * A / (math.tau * c) for m in modes])
        yield vectors, f, f / [radiative_q(m, ref, terms) for m in modes]


def expansion(cutoff, count, points):
    import legume

    crystal = legume.PhotCryst(legume.Lattice("square"))
    crystal.add_layer(d=0.5, eps_b=12)
    crystal.add_shape(legume.Circle(eps=1, r=0.1))
    gme = legume.GuidedModeExp(crystal, gmax=cutoff)
    gme.run(
        kpoints=math.tau * np.array(points).T,
        gmode_inds=BASIS[:count],
        numeig=7,
        verbose=False,
    )
    return gme


def legume_modes(gme):
    indices = []
    for order in [(1, 0), (-1, 0), (0, 1), (0, -1)]:
        (i,) = np.flatnonzero(
            np.linalg.norm(gme.gvec.T / math.tau - order, axis=1) < 1e-8
        )
        indices.append(i)
    for k, freq in enumerate(gme.freqs):
        modes = np.flatnonzero((freq > 0.32) & (freq < 0.38))
        if len(modes) != 4:
            raise ValueError("expected four TE-like resonances")
        vectors = []
        for j in modes:
            x, y, _ = gme.ft_field_xy("E", k, j, 0.25)
            v = np.r_[y[indices[:2]], x[indices[2:]]]
            vectors.append(v / np.linalg.norm(v))
        yield np.column_stack(vectors), freq[modes], 2 * gme.freqs_im[k, modes]


def match(left, right, gamma):
    """Return index groups and the worst squared overlap within each group."""
    a, b = left[0], right[0]
    if gamma:
        # Why: At Γ the two upper bands span the same bright subspace
        # Why: regardless of the polarization axes chosen by either solver.
        u, v = [np.linalg.qr(w[:, 2:])[0] for w in (a, b)]
        yield [2, 3], [2, 3], np.linalg.svd(u.conj().T @ v, compute_uv=False)[-1] ** 2
        a, b = a[:, :2], b[:, :2]
    overlaps = abs(a.conj().T @ b) ** 2
    rows, cols = linear_sum_assignment(-overlaps)
    for i, j in zip(rows, cols, strict=True):
        yield [i], [j], overlaps[i, j]


def main():
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(
        "gmax,basis,kx,ky,band,overlap,caladan_f,legume_f,caladan_decay,legume_decay".split(
            ","
        )
    )
    ours = list(our_modes())
    for cutoff, count in [
        (3.1, 5),
        (5.1, 5),
        (7.1, 1),
        (7.1, 3),
        (7.1, 5),
        (7.1, 7),
        (9.1, 5),
    ]:
        for point, left, right in zip(
            POINTS, ours, legume_modes(expansion(cutoff, count, POINTS)), strict=True
        ):
            for i, j, score in match(left, right, point == (0, 0)):
                name = "".join("ABCD"[n] for n in i)
                values = [
                    score,
                    *[
                        np.mean(s[k][ids])
                        for k in (1, 2)
                        for s, ids in ((left, i), (right, j))
                    ],
                ]
                writer.writerow(
                    [cutoff, count, *point, name, *(f"{v:.9g}" for v in values)]
                )


if __name__ == "__main__":
    main()
