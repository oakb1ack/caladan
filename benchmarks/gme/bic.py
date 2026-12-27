"""Trace the Γ-point bound state of the Fan slab and test its protection.

Write contours.csv and bic.csv beside this script. For q = ka/(2π) and f = ωa/(2πc), every
sample satisfies |q| < f < 1 - |q|. This leaves out guided states and keeps only the zeroth
order open. The outgoing field is terms.waves @ v for the tracked amplitudes v. Only the
detunings vary with q, so it holds near Γ.

Legume gives the outgoing TE and TM amplitudes. If |TM/TE| < 1, the polarization axis stays
within 45° of the tangent of the circle and winds once with it. bic.csv leaves out modes
with a squared overlap below 0.9.
"""

import csv
import math
from itertools import product
from pathlib import Path

import numpy as np
from scipy.constants import c

import caladan as cal
from benchmarks.gme.run import A, expansion, legume_modes, slab_model

HERE = Path(__file__).parent
RADII = (0.001, 0.003, 0.006, 0.012)
N = 64


def winding(field):
    """Signed turns of the polarization axis on a cyclic sample of Ex, Ey."""
    x, y = field
    z = abs(x) ** 2 - abs(y) ** 2 + 2j * (x.conj() * y).real
    if np.any(abs(z) <= 1e-10 * (abs(x) ** 2 + abs(y) ** 2)):
        raise ValueError("undefined axis at zero or circular polarization")
    steps = np.angle(np.roll(z, -1) * z.conj())
    if np.any(abs(steps) >= math.pi * 0.99):
        raise ValueError("refine the angular sampling")
    return steps.sum() / (2 * math.tau)


def trace(terms, ref, radius, count):
    angles = np.arange(count) * math.tau / count
    ring = radius * np.column_stack((np.cos(angles), np.sin(angles)))
    spoke = np.linspace((0, 0), ring[0], 12, endpoint=False)
    path = np.vstack((spoke, ring, ring[0]))
    bands = cal.solve_bands(terms, ref, path * math.tau / A)
    branch = [modes[0] for modes in bands]
    if abs(np.vdot(branch[-1].amplitudes, branch[len(spoke)].amplitudes)) < 0.999:
        raise ValueError("branch did not close")
    modes = [branch[0], *branch[len(spoke) : -1]]
    points = np.vstack(((0, 0), ring))
    check_channels(points, np.array([m.omega * A / (math.tau * c) for m in modes]))
    vectors = np.column_stack([m.amplitudes for m in modes])
    power = (
        (vectors.conj() * ((terms.upward + terms.downward) @ vectors)).sum(axis=0).real
    )
    return (
        points,
        vectors,
        terms.waves @ vectors,
        power * A / (math.tau * ref.group_index),
    )


def check_channels(points, frequencies):
    q = np.linalg.norm(points, axis=1)
    if not np.all((q < frequencies) & (frequencies < 1 - q)):
        raise ValueError("need just the open zeroth order in air")


def compare(points, vectors, decay):
    for cutoff, count in [(3.1, 5), (5.1, 5), (7.1, 5), (7.1, 7)]:
        gme = expansion(cutoff, count, points)
        for k, (basis, f, rates) in enumerate(legume_modes(gme)):
            scores = abs(vectors[:, k].conj() @ basis) ** 2
            j = np.argmax(scores)
            if scores[j] < 0.9:
                yield [cutoff, count, *points[k], scores[j], decay[k], "", ""]
                continue
            check_channels(points[k : k + 1], f[j])
            mode = np.flatnonzero(gme.freqs[k] == f[j]).item()
            te, tm = [
                abs(gme.rad_coup[key][k][mode].item()) for key in ("u_te", "u_tm")
            ]
            yield [
                cutoff,
                count,
                *points[k],
                scores[j],
                decay[k],
                rates[j],
                tm / te if k else "",
            ]


def save(name, header, rows):
    with (HERE / name).open("w", newline="") as file:
        writer = csv.writer(file, lineterminator="\n")
        writer.writerow(header.split())
        for row in rows:
            writer.writerow([f"{v:.9g}" if v != "" else "" for v in row])


def main():
    contours, samples = [], []
    for satellite, cutoff in product((False, True), (10, 15)):
        terms, ref = slab_model(cutoff, satellite)
        for radius, count in product(RADII, (32, N)):
            points, vectors, field, decay = trace(terms, ref, radius, count)
            ring = decay[1:]
            charge = winding(field[:, 1:])
            contours.append(
                [
                    int(satellite),
                    cutoff,
                    radius,
                    count,
                    decay[0],
                    ring.min(),
                    ring.max(),
                    round(2 * charge) / 2,
                ]
            )
            if not satellite and cutoff == 15 and count == N:
                # Why: Square symmetry repeats the first octant eight times. Include Γ once.
                sector = slice(1 if samples else 0, 2 + N // 8)
                samples.extend(
                    zip(points[sector], vectors.T[sector], decay[sector], strict=True)
                )

    points, vectors, decay = map(np.array, zip(*samples, strict=True))
    reference = list(compare(points, vectors.T, decay))
    save(
        "contours.csv",
        "satellite cutoff radius samples gamma_decay min_decay max_decay winding",
        contours,
    )
    save(
        "bic.csv",
        "gmax basis kx ky overlap caladan_decay legume_decay abs_tm_over_te",
        reference,
    )


if __name__ == "__main__":
    main()
