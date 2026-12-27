"""What solving at the frequency of each mode would change, and what it costs.

    OPENBLAS_NUM_THREADS=1 python -m benchmarks.own_frequency.run finite
    OPENBLAS_NUM_THREADS=1 python -m benchmarks.own_frequency.run thickness
    OPENBLAS_NUM_THREADS=1 python -m benchmarks.own_frequency.run limit

finite needs only Caladan. thickness and limit also need grcwa. Each writes its CSV beside this
file. See README.md.

At threshold, gain cancels the loss and the frequency of a mode is real. The cavity then
needs the matrix at that frequency. The model shared uses one matrix, at the frequency of
the lasing mode, and own repeats this for each of the four lowest modes. A mode without
gain also depends on the slope of the matrix with frequency, which is energy stored
outside the four waves.
"""

import math
import sys
import time
import warnings
from concurrent.futures import ProcessPoolExecutor
from itertools import product
from pathlib import Path

import numpy as np
from scipy.optimize import brentq

import caladan as cal
from benchmarks.crosscheck.fit import fit_scan
from benchmarks.liang_2012.device import structure as liang
from benchmarks.rcwa.band_edges import layers_of
from benchmarks.rcwa.frequency import Model
from benchmarks.rcwa.resonance import evanescent
from benchmarks.records import write
from caladan.coupling import _tm_modes
from caladan.scattering import _bound
from examples.double_lattice import device as double_lattice

HERE = Path(__file__).parent
PERIOD = 295e-9
FILMS = range(85, 176, 10)
ORDERS = 101, 197
INDICES, LIMIT_FILMS = (2.0, 2.5, 3.25), (95, 135, 175)


def low_contrast(triangle, film, index=3.0):
    """Return the stack of examples/design.py for lengths in nm."""
    host = cal.Material("GaAs", 3.524)
    clad = cal.Material("AlGaAs", 3.307)
    hole = cal.EquilateralTriangle(triangle * 1e-9, cal.Material("inclusion", index))
    return cal.Structure(
        cal.Lattice.square(PERIOD),
        [
            cal.Layer(cal.Material("active", 3.553), 100e-9, active=True),
            cal.Layer(host, film * 1e-9, pattern=hole),
            cal.Layer(host, 40e-9),
        ],
        lower=clad,
        upper=clad,
    )


DEVICES = {
    "Liang ET, air": (lambda: liang("ET"), 70e-6),
    "Liang CC, air": (lambda: liang("CC"), 70e-6),
    "double lattice, air": (lambda: double_lattice(0.24), 300e-6),
    "triangle 180/118, index 3": (lambda: low_contrast(180, 118), 150e-6),
    "triangle 195/120, index 3": (lambda: low_contrast(195, 120), 150e-6),
    "triangle 195/135, index 3": (lambda: low_contrast(195, 135), 125e-6),
}


def tm_frequency(model):
    """Return where the guided TM modes of the averaged stack meet the lattice.

    These are values of ωa/2πc within 4% of the Bragg frequency, without coupling.
    """
    grid = model.k * np.linspace(0.96, 1.04, 17)
    squares = [sorted(_bound(model.structure, k, True))[::-1] for k in grid]
    found = []
    for order in range(min(map(len, squares))):

        def excess(k, order=order):
            bound = sorted(_bound(model.structure, k, True))[::-1]
            return bound[order] - model.beta**2

        values = [s[order] - model.beta**2 for s in squares]
        for a, b, x, y in zip(grid, grid[1:], values, values[1:], strict=False):
            if x * y < 0:
                found.append(brentq(excess, a, b, xtol=1e-9 * model.k))
    return [k * model.period / math.tau for k in found]


def assembled(matrix, model, k):
    """Wrap a matrix for the finite solver, which needs its lossy part apart."""
    direct = (matrix + matrix.conj().T) / 2
    return cal.Coupling(
        direct, matrix - direct, wavenumber=k, beta=model.beta, absorption=0.0
    )


def settle(model, start, position, length, others=False):
    """Solve a cavity with the matrix at the real frequency of one of its modes.

    At threshold, gain cancels the loss and the frequency is real. Return the lasing
    modes for that matrix, the rank of the mode in them, its wavenumber and the
    number of matrices. The rank is None if the mode was lost.
    """
    index = model.reference.group_index
    rank, modes, k = position, start, model.k + start[position].detuning / index
    for count in range(1, 9):
        matrix, detuning = model.solve(k, others)
        solved = cal.solve_lasing(assembled(matrix, model, k), length, count=4).modes
        # Why: Only resolved modes count. Cell-to-cell modes crowd around them.
        (track,) = (
            t for t in cal.track_finite_modes([modes, solved]) if t.ranks[0] == rank
        )
        if track.ranks[1] is None or track.ambiguous[1]:
            return solved, None, k, count
        modes, rank = solved, track.ranks[1]
        step = (modes[rank].detuning - detuning) / index
        k += step
        if abs(step) < 1e-6 * k:
            return modes, rank, k, count
    return modes, None, k, count


def finite(name):
    build, length = DEVICES[name]
    structure = build()
    start = time.perf_counter()
    terms = cal.solve_coupling(structure)
    assembly = time.perf_counter() - start
    start = time.perf_counter()
    modes = cal.solve_lasing(terms, length, count=4).modes
    cavity = time.perf_counter() - start
    model = Model(structure)
    index = model.reference.group_index
    k = model.k + modes[0].detuning / index
    lasing = k * model.period / math.tau
    nearest = min((f - lasing for f in tm_frequency(model)), key=abs, default=math.nan)
    rows = []

    def add(kind, losses, k, matrices, seconds):
        first, second = sorted(losses)[:2]
        rows.append(
            {
                "device": name,
                "side_um": f"{length * 1e6:g}",
                "model": kind,
                "wavelength_nm": f"{math.tau * 1e9 / k:.4f}",
                "power_loss_per_cm": f"{first / 100:.3f}",
                "margin_per_cm": f"{(second - first) / 100:.3f}",
                "matrices": matrices,
                "seconds": f"{seconds:.1f}",
                "tm_offset": f"{nearest:.5f}",
            }
        )

    add("bragg", [m.power_loss for m in modes], k, 1, assembly + cavity)
    for others in (False, True):
        suffix = "_tm" if others else ""
        start = time.perf_counter()
        shared, rank, k, count = settle(model, modes, 0, length, others)
        spent = time.perf_counter() - start
        if rank is None:
            rows.append({"device": name, "model": f"shared{suffix}", "matrices": count})
            continue
        add(f"shared{suffix}", [m.power_loss for m in shared], k, count, spent)
        if others:
            continue
        start = time.perf_counter()
        losses, total = [], 0
        for position in range(4):
            solved, rank, _, count = settle(model, modes, position, length)
            total += count
            if rank is not None:
                losses.append(solved[rank].power_loss)
        if len(losses) > 1:
            add("own", losses, k, total, time.perf_counter() - start)
    return rows


def bright_pole(structure, waves, guess, orders):
    """Return the RCWA pole that a bright mode excites most, and the misfit.

    Where the mode mixes with a guided TM mode, the scan holds two poles.
    """
    layers = layers_of(structure, 600)
    media = structure.lower.epsilon.real, structure.upper.epsilon.real
    half = 8e-4
    for _ in range(3):
        f = np.linspace(guess - half, guess + half, 17)
        light = [evanescent(x, layers, *media, orders, waves) for x in f]
        poles, residues, misfit = fit_scan(f, np.array(light)[:, None], 3)
        inside = abs(poles.real - guess) < half
        strength = np.where(inside, abs(residues[:, 0]), 0)
        best = int(np.argmax(strength))
        guess = poles[best].real
        half = max(4 * abs(poles[best].imag), 2e-4)
    return poles[best], misfit


def thickness(film):
    structure = low_contrast(195, film)
    model = Model(structure)
    unit = model.period / math.tau
    index = model.reference.group_index
    matrix, _ = model.solve(model.k)
    values, vectors = np.linalg.eig(matrix)
    offsets = tm_frequency(model)
    rows = []
    for i in np.argsort(values.real)[2:]:
        label = "ABCD"[int(np.argsort(np.argsort(values.real))[i])]
        waves = vectors[:, i]
        own, fixed = model.own(waves)
        try:
            extended = model.own(waves, True)
        except RuntimeError:
            extended = None
        found = [
            ("bragg", model.k + values[i] / index),
            ("own_matrix", fixed),
            ("own", own),
            ("own_tm", extended and extended[0]),
        ]
        guess = own.real * unit
        base = {"film_nm": film, "band": label}
        base["tm_offset"] = f"{min((f - guess for f in offsets), key=abs):.5f}"
        for kind, k in found:
            q = k and k.real / (2 * abs(k.imag))
            rows.append(
                base
                | {
                    "model": kind,
                    "frequency": f"{k.real * unit:.6f}" if k else "",
                    "q": f"{q:.1f}" if k else "",
                    "misfit": "",
                }
            )
        for orders in ORDERS:
            pole, misfit = bright_pole(structure, waves, guess, orders)
            guess = pole.real
            rows.append(
                base
                | {
                    "model": f"grcwa_{orders}",
                    "frequency": f"{pole.real:.6f}",
                    "q": f"{pole.real / (2 * abs(pole.imag)):.1f}",
                    "misfit": f"{misfit:.0e}",
                }
            )
    return rows


def limit(point):
    """Compare every band edge with RCWA against its distance to the TM modes."""
    index, film = point
    structure = low_contrast(195, film, index)
    model = Model(structure)
    unit = model.period / math.tau
    group = model.reference.group_index
    tm = _tm_modes(
        structure, model.reference, model.films, model.coefficients, model.beta
    )
    values, vectors = np.linalg.eig(cal.solve_coupling(structure).total)
    rows = []
    for label, i in zip("ABCD", np.argsort(values.real), strict=True):
        edge = model.k + values[i].real / group
        ratio = min(((k - edge) * group / x for k, x in tm), key=abs, default=math.inf)
        own, _ = model.own(vectors[:, i])
        row = {"hole_index": index, "film_nm": film, "band": label}
        row["tm_ratio"] = f"{ratio:.2f}"
        row["caladan_q"] = f"{edge * group / (2 * abs(values[i].imag)):.5g}"
        row["own_q"] = f"{own.real / (2 * abs(own.imag)):.5g}"
        guess = own.real * unit
        for orders in ORDERS:
            pole, misfit = bright_pole(structure, vectors[:, i], guess, orders)
            guess = pole.real
            row[f"rcwa_{orders}_q"] = f"{pole.real / (2 * abs(pole.imag)):.5g}"
            row[f"rcwa_{orders}_frequency"] = f"{pole.real:.6f}"
        rows.append(row | {"misfit": f"{misfit:.0e}"})
    return rows


def main():
    points = list(product(INDICES, LIMIT_FILMS))
    jobs = {
        "finite": (finite, DEVICES),
        "thickness": (thickness, FILMS),
        "limit": (limit, points),
    }
    if len(sys.argv) != 2 or sys.argv[1] not in jobs:
        raise SystemExit(__doc__)
    function, points = jobs[sys.argv[1]]
    warnings.simplefilter("ignore")
    with ProcessPoolExecutor(4) as pool:
        rows = [row for group in pool.map(function, points) for row in group]
    fields = max(rows, key=len)
    write(
        HERE / f"{sys.argv[1]}.csv",
        [{key: row.get(key, "") for key in fields} for row in rows],
    )


if __name__ == "__main__":
    main()
