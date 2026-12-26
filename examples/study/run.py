"""Regenerate the design study. Needs grcwa and gdstk, see README.md.

Run OPENBLAS_NUM_THREADS=1 python -m examples.study.run from the repository root. It
overwrites the recorded data beside this file. Use examples.study.report to read it.

1. Solve 100 candidates and keep those that meet the first four limits.
2. Solve the three with the largest margin again with 44 sections, and with a plain cutoff
   of 20. Drop any whose lasing mode changes.
3. Sample 64 devices of each, with uniform deviations of 3 nm in triangle side, 4 nm in film
   thickness and 2 nm in the active layer. Select the one with most passing devices, then
   the larger margin.
4. Score it with 64 new devices. Follow its lasing mode from the baseline.
5. Compare its four modes at Γ with RCWA, up to 293 orders.
6. Export it to GDSII, read a cell back and solve the cavity again.

The range adds the changes from sections and cutoff, the grid error, the mask and the
difference from RCWA. The last takes the largest relative difference of any band and
applies it to the surface losses of both modes in opposite directions. This is cautious
and not a confidence interval. The errors can move all devices together.
"""

import json
import math
import platform
import tempfile
from concurrent.futures import ProcessPoolExecutor
from importlib.metadata import version
from itertools import product
from pathlib import Path

import numpy as np
from scipy.constants import c
from scipy.stats import qmc

import caladan as cal
from benchmarks.manifest import blas, revision
from benchmarks.mask.run import readback
from benchmarks.quality import radiative_q
from benchmarks.rcwa.band_edges import layers_of
from benchmarks.rcwa.frequency import Model
from benchmarks.rcwa.resonance import evanescent
from benchmarks.records import write
from examples.study.report import METRICS, broken, clearance, yields

HERE = Path(__file__).parent
PERIOD = 295e-9
FILM = 1
INPUTS = {
    "limits": {
        "wavelength_nm": [998, 1002],
        "margin_per_cm": [4, None],
        "collected": [0.1, None],
        "feature_nm": [100, None],
        "yield": [0.9, None],
    },
    "cone_half_angle_deg": 2,
    "period_nm": 295,
    "baseline": {"triangle_nm": 180, "film_nm": 118, "cavity_um": 150},
    "sweep": {
        "triangle_nm": [165, 175, 185, 195],
        "film_nm": [90, 105, 120, 135, 150],
        "cavity_um": [100, 125, 150, 175, 200],
    },
    "finalists": 3,
    "tolerances_nm": {"triangle": 3, "film": 4, "active": 2},
    "devices": 64,
    "selection_seed": 331,
    "scoring_seed": 332,
    "mask_unit_nm": 0.1,
    "rcwa": {"orders": [49, 101, 197, 293], "pixels": 600},
}


def device(triangle, film, active=0.0, total=158.0):
    """Return the stack of examples/design.py. Lengths are in nm.

    A thicker patterned film consumes the GaAs above it, so total stays fixed.
    active is the deviation of the active layer from 100 nm.
    """
    host = cal.Material("GaAs", 3.524)
    clad = cal.Material("AlGaAs", 3.307)
    hole = cal.EquilateralTriangle(triangle * 1e-9, cal.Material("inclusion", 3.0))
    return cal.Structure(
        cal.Lattice.square(PERIOD),
        [
            cal.Layer(
                cal.Material("active", 3.553), (100 + active) * 1e-9, active=True
            ),
            cal.Layer(host, film * 1e-9, pattern=hole),
            cal.Layer(host, (total - film) * 1e-9),
        ],
        lower=clad,
        upper=clad,
    )


def nominal(triangle, film):
    return device(triangle, film, total=film + 40)


def measure(stack, cavities, cutoff=None, sections=28):
    """Return the metrics and the two lowest-loss modes of each cavity side in µm."""
    ref = cal.solve_bragg(stack)
    terms = cal.solve_coupling(stack, cutoff=cutoff)
    results = []
    for side in cavities:
        lasing = cal.solve_lasing(terms, side * 1e-6, sections=sections)
        first, second = lasing.modes
        k = ref.omega / c + first.detuning / ref.group_index
        beam = cal.solve_far_field(first, structure=stack)
        cone = math.radians(INPUTS["cone_half_angle_deg"])
        row = {
            "wavelength_nm": math.tau * 1e9 / k,
            "margin_per_cm": lasing.margin / 100,
            "collected": beam.power_fraction(cone),
            "power_loss_per_cm": first.power_loss / 100,
            "surface_loss_per_cm": first.surface_loss / 100,
            "rival_surface_loss_per_cm": second.surface_loss / 100,
            "grid_error_per_cm": sum(lasing.grid_errors) / 100,
        }
        results.append((row, lasing.modes))
    return results


def rounded(row):
    return {k: f"{v:.6g}" if isinstance(v, float) else v for k, v in row.items()}


def sweep_point(point):
    names = "triangle_nm", "film_nm", "cavity_um"
    triangle, film, cavities = point
    rows = measure(nominal(triangle, film), cavities)
    return [
        dict(zip(names, (triangle, film, side), strict=True)) | row
        for side, (row, _) in zip(cavities, rows, strict=True)
    ]


def design_of(row):
    return tuple(row[key] for key in ("triangle_nm", "film_nm", "cavity_um"))


def refine(design):
    """Solve a design with finer sections, and there with a plain cutoff of 20."""
    triangle, film, side = design
    rows = []
    for cutoff, sections in ((None, 28), (None, 44), (20, 44)):
        ((row, modes),) = measure(nominal(triangle, film), [side], cutoff, sections)
        label = {"cutoff": cutoff or "default", "sections": sections}
        rows.append((label | row, modes))
    tracks = cal.track_finite_modes([modes for _, modes in rows])
    # Why: The mode that lases on the finest default grid must be the same throughout.
    same = tracks[0].ranks == (0, 0, 0) and not any(tracks[0].ambiguous)
    base = {"triangle_nm": triangle, "film_nm": film, "cavity_um": side}
    return [base | row | {"same_mode": same} for row, _ in rows]


def follow(start, end, steps=6):
    """Follow the lasing mode of one design to another through designs in between."""
    points = [
        np.add(start, np.subtract(end, start) * t / steps) for t in range(steps + 1)
    ]
    modes = [measure(nominal(t, f), [side])[0][1] for t, f, side in points]
    track = cal.track_finite_modes(modes)[0]
    return {
        "rank": list(track.ranks),
        "ambiguous": [bool(x) for x in track.ambiguous],
    }


def deviate(job):
    (triangle, film, side), offsets = job
    ((row, modes),) = measure(
        device(triangle + offsets[0], film + offsets[1], offsets[2], film + 40), [side]
    )
    return row, modes


def tolerance(pool, design, purpose):
    """Sample devices with the seed of one purpose, selection or scoring."""
    limits = np.array(list(INPUTS["tolerances_nm"].values()))
    power = round(math.log2(INPUTS["devices"]))
    sampler = qmc.Sobol(3, scramble=True, seed=INPUTS[f"{purpose}_seed"])
    offsets = (2 * sampler.random_base2(power) - 1) * limits
    jobs = [(design, x) for x in np.vstack([np.zeros(3), offsets])]
    (_, intended), *results = pool.map(deviate, jobs)
    names = ("purpose", *INPUTS["baseline"])
    base = dict(zip(names, (purpose, *design), strict=True))
    rows = []
    for x, (row, modes) in zip(offsets, results, strict=True):
        track = cal.track_finite_modes([intended, modes])[0]
        rank = "missing" if track.ranks[1] is None else track.ranks[1]
        rank = "uncertain" if track.ambiguous[1] else rank
        keys = (f"{name}_offset_nm" for name in INPUTS["tolerances_nm"])
        offset = dict(zip(keys, map(float, x), strict=True))
        rows.append(base | offset | row | {"rank": rank})
    return rows


def resonance(response, guess, width, rounds):
    """Return the complex pole nearest guess and the fit error.

    Fit two poles on a cubic background, because a guided TM mode can lie close by.
    """
    x = np.linspace(-1.5, 1.5, 9)
    for _ in range(rounds):
        light = np.array([response(guess + width * v) for v in x])
        # Why: light (x^2 + a x + b) equals a cubic polynomial, which is linear in a and b.
        matrix = np.column_stack([light * x, light, -np.vander(x, 4)])
        target = -light * x**2
        solution = np.linalg.lstsq(matrix, target, rcond=None)[0]
        error = np.max(abs(matrix @ solution - target)) / np.max(abs(target))
        roots = guess + width * np.roots([1, *solution[:2]])
        found = roots[np.argmin(abs(roots - guess))]
        guess, width = found.real, max(1.5 * abs(found.imag), 2e-6)
    return found, error


def rcwa(job):
    """Compare one resonance at Γ of the infinite crystal with RCWA."""
    (triangle, film, _), i = job
    stack = nominal(triangle, film)
    ref, terms = cal.solve_bragg(stack), cal.solve_coupling(stack)
    mode = cal.solve_periodic(terms, ref)[i]
    frequency, q = mode.omega * PERIOD / math.tau / c, radiative_q(mode, ref, terms)
    rows = []

    def add(solver, orders, frequency, q, error):
        rows.append(
            {
                "band": mode.label,
                "solver": solver,
                "orders": orders,
                "frequency": f"{frequency:.7f}",
                "q": f"{q:.5g}",
                "fit_error": error,
            }
        )

    add("caladan", "", frequency, q, "")
    extended = Model(stack).own(mode.amplitudes, others=True)
    if extended:
        value = extended[0] * PERIOD / math.tau
        add("caladan_with_tm", "", value.real, value.real / (2 * abs(value.imag)), "")
    layers = layers_of(stack, INPUTS["rcwa"]["pixels"])
    media = stack.lower.epsilon.real, stack.upper.epsilon.real
    guess, width, rounds = frequency, 1.5 * frequency / q, 5
    for orders in INPUTS["rcwa"]["orders"]:

        def response(f, orders=orders):
            return evanescent(f, layers, *media, orders, mode.amplitudes)

        found, error = resonance(response, guess, width, rounds)
        guess, width, rounds = found.real, 3 * abs(found.imag), 2
        add("grcwa", orders, guess, guess / (2 * abs(found.imag)), f"{error:.0e}")
    return rows


def mask(design):
    """Solve the cavity again with the cell read back from its GDSII export."""
    triangle, film, side = design
    stack = nominal(triangle, film)
    rows = []
    with tempfile.TemporaryDirectory() as folder:
        path = Path(folder) / "mask.gds"
        for unit in (0, 1, INPUTS["mask_unit_nm"]):
            cell = stack
            if unit:
                cal.write_gds(path, stack, 3 * PERIOD, unit=unit * 1e-9)
                cell = readback(stack, path, FILM)
            ((row, modes),) = measure(cell, [side])
            if not unit:
                intended = modes
            track = cal.track_finite_modes([intended, modes])[0]
            same = track.ranks == (0, 0) and not track.ambiguous[1]
            (hole,) = cell.layers[FILM].holes
            width, height = np.ptp(hole.outline(), axis=0) * 1e9
            feature = min(width, height, INPUTS["period_nm"] - max(width, height))
            size = {"unit_nm": unit, "feature_nm": float(feature)}
            rows.append(size | row | {"same_mode": same})
    return rows


def main():
    sweep = INPUTS["sweep"]
    with ProcessPoolExecutor(4) as pool:
        points = [
            (triangle, film, sweep["cavity_um"])
            for triangle, film in product(sweep["triangle_nm"], sweep["film_nm"])
        ]
        start = tuple(INPUTS["baseline"].values())
        rows = [
            row
            for group in pool.map(sweep_point, [(*start[:2], start[2:]), *points])
            for row in group
        ]
        write(HERE / "designs.csv", [rounded(row) for row in rows])
        for row in rows:
            row["feature_nm"] = clearance(row["triangle_nm"], INPUTS["period_nm"])
        feasible = [row for row in rows if not broken(row, INPUTS["limits"])]
        feasible.sort(key=lambda row: -row["margin_per_cm"])
        finalists = [design_of(row) for row in feasible[: INPUTS["finalists"]]]
        groups = list(pool.map(refine, finalists))
        write(HERE / "refined.csv", [rounded(row) for group in groups for row in group])
        kept = [
            group[1]
            for group in groups
            if group[1]["same_mode"]
            and not any(
                broken({key: group[1][key]}, {key: INPUTS["limits"][key]})
                for key in METRICS
            )
        ]
        sampled = [
            tolerance(pool, design_of(row), "selection")
            for row in sorted(kept, key=lambda row: -row["margin_per_cm"])
        ]
        # Why: max keeps the first of equal designs, which has the larger margin.
        best = max(sampled, key=lambda rows: yields(rows, INPUTS["limits"])[0])
        choice = design_of(best[0])
        print("selected", choice, flush=True)
        path = follow(start, choice)
        sampled.append(tolerance(pool, choice, "scoring"))
        write(
            HERE / "tolerance.csv", [rounded(row) for rows in sampled for row in rows]
        )
        write(HERE / "mask.csv", [rounded(row) for row in mask(choice)])
        bands = pool.map(rcwa, [(choice, i) for i in range(4)])
        write(HERE / "rcwa.csv", [row for group in bands for row in group])
    packages = "caladan", "numpy", "scipy", "grcwa", "gdstk"
    record = {
        "inputs": INPUTS,
        "selected": dict(zip(INPUTS["baseline"], choice, strict=True)),
        "path_from_baseline": path,
        "environment": {
            "revision": revision(HERE.parents[1]),
            "python": platform.python_version(),
            "machine": platform.machine(),
            "blas": blas(),
            **{name: version(name) for name in packages},
        },
    }
    (HERE / "study.json").write_text(json.dumps(record, indent=2) + "\n")


if __name__ == "__main__":
    main()
