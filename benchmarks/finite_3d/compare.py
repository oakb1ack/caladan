"""Modes of a finite 3D crystal from the four-wave equations and from Meep.

Run `python -m benchmarks.finite_3d.compare FOLDER` on the output of simulate.py.
Detuning and loss are (δ − iα)L, where L is the side of the crystal.
"""

import math
import sys
import warnings
from pathlib import Path

import numpy as np
from scipy import sparse
from scipy.linalg import eig, solve, sqrtm
from scipy.sparse.linalg import LinearOperator, eigs, splu

import caladan as cal
from benchmarks.finite_3d.simulate import (
    CENTER,
    CLADDING,
    FILM,
    HOLE,
    RADIUS,
    THICKNESS,
)
from benchmarks.meep_2d.compare import CLASSES, fit, parts
from benchmarks.records import write
from caladan.finite import _edges, _lengths, _slopes, _upstream

HERE = Path(__file__).parent
PERIOD = 300e-9
# Why: The band edges lie up to 0.011 from the Bragg frequency, and modes beyond.
WIDTH = 0.025
SIGNS = {label: signs for signs, label in CLASSES.items()}
MODES = {"ee": 8, "oe": 6, "oo": 4}
# Why: Modes of the larger crystal are closer in frequency, so they need longer runs.
TIMES = {20: {"ee": 700, "oe": 700, "oo": 700}, 30: {"ee": 2000, "oe": 2000}}
RUNS = ((20, 10), (20, 15), (20, 20), (30, 15), (30, 20))
FITS = ((0, None, 1e-7), (0, None, 1e-6), (15, None, 1e-7), (0, -40, 1e-7))


def device():
    film = cal.Material("film", FILM)
    cladding = cal.Material("cladding", CLADDING)
    hole = cal.Circle(RADIUS * PERIOD, cal.Material("hole", HOLE))
    return cal.Structure(
        cal.Lattice.square(PERIOD),
        [cal.Layer(film, THICKNESS * PERIOD, pattern=hole)],
        lower=cladding,
        upper=cladding,
    )


def grid_coupling(guide, a, b, pair, quality, group_index):
    """Return the four-wave coupling with the band edges of a Meep grid.

    The grid shifts the edges by up to a tenth of their splitting. Symmetry fixes the
    modes, so four edges and the Q of the bright pair give the whole matrix.
    """

    def detuning(frequency):
        return math.tau * (frequency - guide) * group_index / PERIOD

    bright = detuning(pair) - 1j * math.pi * pair / quality * group_index / PERIOD
    first, second = np.array([[1, -1, -1, 1], [1, -1, 1, -1]]) / 2
    matrix = bright * np.eye(4, dtype=complex)
    matrix += (detuning(a) - bright) * np.outer(first, first)
    matrix += (detuning(b) - bright) * np.outer(second, second)
    direct = (matrix + matrix.conj().T) / 2
    return cal.Coupling(direct, matrix - direct, beta=math.tau / PERIOD)


def spectrum(coupling, periods, spreading, sections=None):
    """Return every mode of the cavity as values and envelopes [mode, wave, y, x].

    spreading adds what the four-wave equations leave out: a wave along x also
    spreads along y, which shifts it by q²/2β. The light beside the crystal is too
    far from the frequency of a guided wave to follow, so the envelopes end at zero
    on the sides that they run along.
    """
    n = sections or periods
    length = periods * PERIOD
    upstream = _upstream(n, n, _edges(0.0)).toarray()
    identity = np.eye(4 * n * n)
    slopes = _slopes(_lengths(length), n, n)[:, None]
    operator = np.kron(length * coupling.total, np.eye(n * n)).astype(complex)
    operator -= 2j * slopes * solve(identity + upstream, identity - upstream)
    if spreading:
        second = 2 * np.eye(n) - np.eye(n, k=1) - np.eye(n, k=-1)
        # Why: The sides lie half a cell beyond the outer cell centers.
        second[0, 0] = second[-1, -1] = 3
        second *= (n / length) ** 2 / (2 * coupling.beta) * length
        across = np.kron(second, np.eye(n)), np.kron(np.eye(n), second)
        for wave in range(4):
            block = slice(wave * n * n, (wave + 1) * n * n)
            operator[block, block] += across[wave // 2]
    values, vectors = eig(operator)
    return values, vectors.T.reshape(-1, 4, n, n)


def outgoing(coupling, periods, value, count, sections=None):
    """Return the modes near a value as spectrum does, with light that leaves sideways.

    Beside the crystal the holes are gone, so a wave along x only spreads along y:
    (δ + i∂x) R = -∂y² R / 2β. The solution that leaves sets the slope at the side,
    ∂y R = i K R with K² = 2β (δ + i∂x). It is taken at δ − iα = value / length, so a
    result holds if it is close to value.
    """
    n = sections or periods
    length = periods * PERIOD
    step = length / n
    upstream = _upstream(n, n, _edges(0.0)).tocsr()
    identity = np.eye(n)
    ghosts = []
    for before in (np.eye(n, k=-1), np.eye(n, k=1)):
        along = -2j / step * solve(identity + before, identity - before)
        square = 2 * coupling.beta * (value / length * identity - along)
        # Why: This root decays below the Bragg frequency and leaves above it.
        root = np.exp(0.25j * math.pi) * sqrtm(-1j * square)
        half = 0.5j * step * root
        ghosts.append(solve(identity - half, identity + half))
    ends = np.zeros((n, n))
    ends[0, 0] = ends[-1, -1] = 1
    second = 2 * identity - np.eye(n, k=1) - np.eye(n, k=-1)
    blocks = [
        sparse.kron(second, identity) - sparse.kron(ends, ghost) for ghost in ghosts
    ]
    blocks += [
        sparse.kron(identity, second) - sparse.kron(ghost, ends) for ghost in ghosts
    ]
    spread = sparse.block_diag(blocks) * (length / step**2 / (2 * coupling.beta))
    every = sparse.eye(4 * n * n)
    average = ((every + upstream) / 2).tocsc()
    slopes = sparse.diags(_slopes(_lengths(length), n, n))
    matrix = sparse.kron(length * coupling.total, sparse.eye(n * n)) + spread
    operator = (matrix @ average - 1j * slopes @ (every - upstream)).tocsc()
    # Why: The shift must not hit an eigenvalue.
    shift = value + 1e-3
    factors = splu(operator - shift * average)
    inverse = LinearOperator(
        operator.shape, lambda v: factors.solve(average @ v), dtype=complex
    )
    start = np.random.default_rng(0).normal(size=len(slopes.diagonal()))
    roots, vectors = eigs(inverse, k=count, ncv=60 + 2 * count, tol=1e-9, v0=start)
    return shift + 1 / roots, (average @ vectors).T.reshape(-1, 4, n, n)


def settle(coupling, periods, value, choose, sections=None):
    """Return the mode that choose picks once its own value sets the sides."""
    for count in (10, 4, 4, 4, 4, 4):
        old = value
        modes = outgoing(coupling, periods, value, count, sections)
        value, result = choose(*modes)
        if abs(value - old) < 1e-4:
            return value, result
    return math.nan, result


def follow(coupling, periods, mode):
    """Return the overlap and value of the outgoing mode most like that of Meep."""

    def choose(*modes):
        overlap, value = partner(mode["shape"], mode["mode"], modes, share=1)
        return value, overlap

    value, overlap = settle(coupling, periods, mode["value"], choose)
    if not np.isfinite(value):
        raise RuntimeError(
            f"open sides did not converge for {mode['mode']} at {periods} periods"
        )
    return overlap, value


def project(fields, signs):
    """Return the part of the envelopes in one symmetry class of CLASSES."""
    x, y, swap = signs
    rx, sx, ry, sy = fields
    fields = fields + x * np.array([-sx, -rx, ry, sy])[..., ::-1]
    rx, sx, ry, sy = fields
    fields = fields + y * np.array([rx, sx, -sy, -ry])[:, ::-1]
    if swap:
        fields = fields - swap * fields[[2, 3, 0, 1]].transpose(0, 2, 1)
    return fields / (8 if swap else 4)


def partner(shape, label, modes, share=0.2):
    """Return the overlap and value of the mode most like the envelope of Meep."""
    values, fields = modes
    best = 0.0, math.nan
    # Why: Modes with several times the loss of the lasing mode do not matter here.
    for i in np.argsort(-values.imag)[: math.ceil(share * len(values))]:
        part = project(fields[i], SIGNS[label])
        # Why: Degenerate modes of two classes come in any mixture.
        if np.linalg.norm(part) > 0.3 * np.linalg.norm(fields[i]):
            overlap = abs(np.vdot(parts(part), shape))
            best = max(best, (overlap, values[i]), key=lambda pair: pair[0])
    return best


def flux(fields, weight):
    """Return the power through a plane from its fields E1, E2, H1, H2."""
    e1, e2, h1, h2 = fields
    return np.sum(weight * (e1 * h2.conj() - e2 * h1.conj()).real) / 2


def meep_modes(path, symmetry, guide, scale):
    """Return the modes of one run by loss, as dictionaries.

    One fit covers the envelopes and the fields on the planes, so that each mode
    keeps its own light. error is the largest change of the value among FITS. Modes
    above an error of 0.03 are left out.
    """
    data = np.load(path)
    step, count = float(data["step"]), len(data["plane_z"])
    signal = np.moveaxis(data["signal"], 0, -1)
    x, y = signal[:2], signal[2:].transpose(0, 2, 1, 3)
    planes = {k: np.moveaxis(data[f"plane_{k}"].astype(float), 0, -1) for k in "xyz"}
    found = []
    for swap in (0,) if symmetry == "oe" else (1, -1):
        label = symmetry + {0: "", 1: "+", -1: "-"}[swap]
        if label not in SIGNS:
            continue
        waves, sides = signal, planes
        if swap:
            waves = np.concatenate([x + swap * y, (swap * x + y).transpose(0, 2, 1, 3)])
            waves = waves / 2
            sides = symmetrize(planes, swap)
        flat = waves.reshape(-1, waves.shape[-1])
        fits = [fit(flat[:, a:b], step, t, CENTER, WIDTH) for a, b, t in FITS]
        joint = np.vstack(
            [flat[:, :count], *(p.reshape(-1, count) for p in sides.values())]
        )
        split = [
            (row[0], row[1], surface_share(row[3][len(flat) :], sides, data))
            for row in fit(joint, step, 1e-6, CENTER, WIDTH)
        ]

        def value(frequency, rate):
            return (math.tau * (frequency - guide) - 1j * rate) * scale

        strongest = max(row[2] for row in fits[0])
        for frequency, rate, amplitude, vector in fits[0]:
            if amplitude < 1e-4 * strongest:
                continue
            here = value(frequency, rate)
            error = max(
                min(abs(value(*row[:2]) - here) for row in other) for other in fits[1:]
            )
            if error > 0.03:
                continue
            distance, share = min(
                (abs(value(f, r) - here), share) for f, r, share in split
            )
            shape = vector.reshape(waves.shape[:-1])
            found.append(
                {
                    "mode": label,
                    "value": here,
                    "error": error,
                    # Why: The planes cover a short time, which may blur close modes.
                    "surface": share if distance < 0.02 else math.nan,
                    "shape": shape / np.linalg.norm(shape),
                }
            )
    return sorted(found, key=lambda mode: -mode["value"].imag)


def symmetrize(planes, swap):
    """Return the part of the fields on the planes that x ↔ y maps to ± itself."""
    # Why: Hz is a pseudovector, so Ex ↔ Ey has the opposite sign to Hz.
    z = planes["z"]
    turned = z[[1, 0, 3, 2]].transpose(0, 2, 1, 3)
    turned = turned * np.array([1, 1, -1, -1])[:, None, None, None]
    y = planes["y"] * np.array([1, 1, -1, -1])[:, None, None, None]
    return {"x": (planes["x"] - swap * y) / 2, "z": (z - swap * turned) / 2}


def surface_share(vector, planes, data):
    """Return the share of the light that leaves through the top."""
    power, start = {}, 0
    for key, plane in planes.items():
        size = plane[..., 0].size
        fields = vector[start : start + size].reshape(plane.shape[:-1])
        # Why: The components on the y plane are stored in left-handed order.
        sign = -1 if key == "y" else 1
        power[key] = sign * flux(fields, data[f"weight_{key}"])
        start += size
    if "y" not in power:
        power["y"] = power["x"]
    return power["z"] / sum(power.values())


def compare(folder, periods, resolution):
    """Yield one row for each of the lowest modes of Meep in each class."""
    structure = device()
    reference = cal.solve_bragg(structure)
    guide, *edges = np.load(folder / f"guide_{resolution}.npy")
    coupling = grid_coupling(guide, *edges, reference.group_index)
    models = {
        "four_wave": spectrum(coupling, periods, spreading=False),
        "spreading": spectrum(coupling, periods, spreading=True),
    }
    for symmetry, time in TIMES[periods].items():
        (path,) = folder.glob(f"{periods}_{symmetry}_{resolution}_1.0_2.0_{time}.npz")
        modes = meep_modes(path, symmetry, guide, reference.group_index * periods)
        for mode in modes[: MODES[symmetry]]:
            row = {"periods": periods, "resolution": resolution, "mode": mode["mode"]}
            row |= numbers("meep", mode["value"])
            row["fit_error"] = f"{mode['error']:.0e}"
            share = mode["surface"]
            row["meep_surface"] = "" if math.isnan(share) else f"{share:.3f}"
            for name, model in models.items():
                overlap, value = partner(mode["shape"], mode["mode"], model)
                row |= numbers(name, value) | {f"{name}_overlap": f"{overlap:.3f}"}
            overlap, value = follow(coupling, periods, mode)
            row |= numbers("outgoing", value) | {"outgoing_overlap": f"{overlap:.3f}"}
            yield row


def numbers(name, value):
    return {f"{name}_dl": f"{value.real:.3f}", f"{name}_al": f"{-value.imag:.4f}"}


def lowest(modes, count=2, limit=0.3):
    """Return the lowest-loss modes that the sections resolve, one of each value."""
    values, fields = modes
    kept = []
    for i in np.argsort(-values.imag):
        steps = [np.sum(abs(np.diff(fields[i], axis=k)) ** 2) for k in (1, 2)]
        rough = max(steps) / 2 / np.sum(abs(fields[i]) ** 2)
        if rough < limit and all(abs(values[i] - v) > 1e-3 for v in kept):
            kept.append(values[i])
        if len(kept) == count:
            return kept
    raise ValueError(f"fewer than {count} resolved modes")


def lowest_outgoing(coupling, periods, sections=None):
    """Return the two lowest-loss resolved modes when light leaves sideways."""
    starts = lowest(spectrum(coupling, periods, True, sections), count=30)
    found = []
    # Why: The sides change a loss by up to a third, so more than two are candidates.
    for start in starts:

        def nearest(values, fields, start=start):
            i = np.argmin(abs(values - start))
            return values[i], fields[i]

        value, fields = settle(coupling, periods, start, nearest, sections)
        found.append((value, fields))
    found = [(v, f) for v, f in found if not math.isnan(v.real)]
    return lowest((np.array([v for v, _ in found]), [f for _, f in found]))


def summarize(folder, rows):
    """Yield the two lowest losses on every grid, and those of the solver itself."""
    structure = device()
    reference, coupling = cal.solve_bragg(structure), cal.solve_coupling(structure)

    def row(periods, setting, model, losses):
        first, second = losses
        return {
            "periods": periods,
            "coupling": setting,
            "model": model,
            "first_al": f"{first:.4f}",
            "second_al": f"{second:.4f}",
            "gap": f"{second - first:.4f}",
        }

    def models(periods, setting, terms):
        found = cal.solve_lasing(terms, periods * PERIOD, count=2).modes
        yield row(periods, setting, "caladan", [-m.value.imag for m in found])
        pair = lowest(spectrum(terms, periods, spreading=True))
        yield row(periods, setting, "spreading", [-value.imag for value in pair])
        pair = lowest_outgoing(terms, periods)
        yield row(periods, setting, "outgoing", [-value.imag for value in pair])

    for periods, resolution in RUNS:
        losses = sorted(
            float(r["meep_al"])
            for r in rows
            if (r["periods"], r["resolution"]) == (periods, resolution)
        )
        yield row(periods, f"grid {resolution}", "meep", losses[:2])
        edges = np.load(folder / f"guide_{resolution}.npy")
        terms = grid_coupling(*edges, reference.group_index)
        yield from models(periods, f"grid {resolution}", terms)
    for periods in TIMES:
        yield from models(periods, "solver", coupling)


def main():
    warnings.simplefilter("ignore")
    folder = Path(sys.argv[1])
    rows = [row for setting in RUNS for row in compare(folder, *setting)]
    write(HERE / "modes.csv", rows)
    write(HERE / "gaps.csv", list(summarize(folder, rows)))
    names = ("resolution", "guide", "a", "b", "pair", "pair_q")
    grids = sorted({resolution for _, resolution in RUNS})
    edges = [[r, *np.load(folder / f"guide_{r}.npy")] for r in grids]
    write(HERE / "band_edges.csv", [dict(zip(names, e, strict=True)) for e in edges])


if __name__ == "__main__":
    main()
