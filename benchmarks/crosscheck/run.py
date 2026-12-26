"""Check one bright mode of a periodic design with Meep and S4.

    python -m benchmarks.crosscheck.run fan --output out
    python -m benchmarks.crosscheck.run --replay benchmarks/crosscheck/fan

The design is fan, triangle, or a file of caladan.save_results. It needs a square
lattice, one patterned layer and no absorption. A replay fits the recorded raw data
again and runs no solver. See README.md.
"""

import argparse
import json
import math
import os
import platform
import subprocess
import sys
from datetime import date
from pathlib import Path

import numpy as np
import scipy
from scipy.constants import c

import caladan as cal
from benchmarks.crosscheck.backends import MISSING, middle
from benchmarks.crosscheck.fit import (
    CHANNELS,
    fit_ringdown,
    fit_scan,
    match,
    project,
    quality,
    waves,
)
from benchmarks.quality import radiative_q

SETTINGS = {"meep": "resolutions", "s4": "orders"}
LARGEST_MISFIT = 0.01
LEAST_OVERLAP = 0.5


def slab(hole):
    air = cal.Material("air", 1)
    host = cal.Material("slab", math.sqrt(12))
    return cal.Structure(
        cal.Lattice.square(1e-6),
        [cal.Layer(host, 0.5e-6, pattern=hole)],
        lower=air,
        upper=air,
    )


def design(name):
    if name == "fan":
        return slab(cal.Circle(0.2e-6, cal.Material("air", 1)))
    if name == "triangle":
        return slab(cal.EquilateralTriangle(0.5e-6, cal.Material("hole", 2)))
    return cal.load_results(name).structure


def check(structure):
    """Raise ValueError for a design that the comparison does not support."""
    a, b = structure.lattice.a1, structure.lattice.a2
    if a[1] or b[0] or a[0] <= 0 or a[0] != b[1]:
        raise ValueError("the design needs a square lattice along x and y")
    if sum(bool(layer.holes) for layer in structure.layers) != 1:
        raise ValueError("the design needs exactly one patterned layer")
    if structure.lower is None or structure.upper is None:
        raise ValueError("the design needs both claddings")
    media = [structure.lower, structure.upper]
    for layer in structure.layers:
        media += [layer.material, *(hole.material for hole in layer.holes)]
    if any(medium.epsilon.imag or medium.epsilon.real <= 0 for medium in media):
        raise ValueError("the design needs lossless dielectrics")


def target(structure, band=None):
    """Return the bright mode of Caladan that the other solvers look for.

    band is A to D. By default it is the mode that radiates most. The second mode of
    a degenerate pair belongs to it, and the pair is then driven along x.
    """
    period = structure.lattice.a1[0]
    reference, terms = cal.solve_bragg(structure), cal.solve_coupling(structure)
    modes = cal.solve_periodic(terms, reference)
    losses = [mode.power_loss for mode in modes]
    if band is None:
        chosen = modes[int(np.argmax(losses))]
    else:
        (chosen,) = (mode for mode in modes if mode.label == band)
    q = radiative_q(chosen, reference, terms)
    if not math.isfinite(q) or q > 1e6:
        raise ValueError(f"mode {chosen.label} is dark, choose a bright one")
    pair = [m for m in modes if abs(m.omega - chosen.omega) < 1e-7 * chosen.omega]
    if len(pair) > 1:
        polarization = np.array([1.0, 0.0])
    else:
        emitted = terms.waves @ chosen.amplitudes
        emitted = emitted * np.exp(-0.5j * np.angle(emitted @ emitted))
        emitted = emitted / np.linalg.norm(emitted)
        if np.linalg.norm(emitted.imag) > 0.02:
            raise ValueError("the mode must emit linear polarization")
        polarization = emitted.real
    columns = []
    for mode in pair:
        field = cal.solve_cell_field(
            structure, mode.amplitudes, middle(structure) * period
        )
        x, y = field.x / period, field.y / period
        columns.append(waves(project(*field.total[:2], x, y)))
    basis = np.linalg.qr(np.array(columns).T)[0]
    return {
        "band": "".join(mode.label for mode in pair),
        "frequency": chosen.omega * period / (math.tau * c),
        "q": q,
        "polarization": [float(v) for v in polarization],
        "waves_real": basis.real.tolist(),
        "waves_imag": basis.imag.tolist(),
    }


def launch(name, python, folder):
    """Run one solver and return what happened."""
    result = subprocess.run(
        [python, "-m", "benchmarks.crosscheck.backends", name, str(folder.resolve())],
        cwd=Path(__file__).parents[2],
        capture_output=True,
        text=True,
        env={"OPENBLAS_NUM_THREADS": "1", "OMP_NUM_THREADS": "1", **os.environ},
    )
    lines = result.stderr.strip().splitlines()
    if result.returncode:
        status = "missing" if result.returncode == MISSING else "failed"
        message = lines[-1] if lines else f"exit code {result.returncode}"
        return {"status": status, "message": message}
    file = folder / f"{name}.version"
    version = file.read_text()
    file.unlink()
    return {"status": "ran", "version": version}


def read(path):
    """Return the first column and the channels of a raw file."""
    data = np.loadtxt(path, delimiter=",", skiprows=1)
    axis, data = data[:, 0], data[:, 1:]
    if data.shape[1] == 2 * len(CHANNELS):
        data = data[:, ::2] + 1j * data[:, 1::2]
    return axis, data


def fits(name, report, folder):
    """Fit the raw data of one solver at each setting."""
    wanted, rows = report["target"], []
    expected = np.array(wanted["waves_real"]) + 1j * np.array(wanted["waves_imag"])
    for setting in report["settings"][SETTINGS[name]]:
        axis, data = read(folder / f"{name}_{setting}.csv")
        poles, amplitudes, misfit = (fit_ringdown if name == "meep" else fit_scan)(
            axis, data
        )
        found = match(
            poles,
            amplitudes,
            expected,
            wanted["frequency"],
            report["settings"]["reach"],
        )
        row = {"setting": setting, "misfit": misfit}
        if found is not None:
            pole, overlap = found
            row |= {"frequency": pole.real, "q": quality(pole), "overlap": overlap}
        rows.append(row)
    return rows


def remaining(values):
    """Estimate how far the last value is from the limit of a refinement.

    Changes that shrink by a factor r at each step add up to r / (1 - r) times the
    last one. Use at least the last change, and at most three times it, because three
    values cannot tell a slower sequence from one that does not converge.
    """
    *_, before, last = values
    step = last - before
    if len(values) < 3:
        return 3 * abs(step)
    ratio = step / (before - values[-3]) if before != values[-3] else 1.0
    factor = ratio / (1 - ratio) if 0 < ratio < 0.75 else 3 if ratio >= 0.75 else 1
    return abs(step) * max(1, factor)


def judge(rows, wanted, limits):
    """Return a verdict and its reason from the fits of one solver.

    A disagreement or agreement is reported only for a mode that was found, fitted
    and recognized, and only if the remaining error of the solver cannot reverse it.
    """
    last = rows[-1]
    if "frequency" not in last:
        return "unresolved", "no resonance within reach"
    if last["misfit"] > LARGEST_MISFIT:
        return "unresolved", f"misfit {last['misfit']:.1g}"
    if last["overlap"] < LEAST_OVERLAP:
        return "different mode", f"overlap {last['overlap']:.2f}"
    good = [row for row in rows if row.get("overlap", 0) >= LEAST_OVERLAP]
    if len(good) < 2:
        return "unresolved", "no coarser setting to compare with"
    apart, unclear = [], []
    for name, key, limit in zip(
        ("frequency", "Q"), ("frequency", "q"), limits, strict=True
    ):
        # Why: The limit of Q is relative and that of the frequency is not.
        scale = last["q"] if key == "q" else 1
        difference = abs(wanted[key] - last[key]) / scale
        error = remaining([row[key] for row in good]) / scale
        if difference > limit + error:
            apart.append(name)
        elif difference + error > limit:
            unclear.append(name)
    if apart:
        return "disagrees", " and ".join(apart)
    if unclear:
        return "unresolved", f"{' and '.join(unclear)} not converged well enough"
    return "agrees", ""


def show(report, folder, replay):
    """Print the comparison and return the verdict of each solver."""
    wanted, settings = report["target"], report["settings"]
    print(
        f"Replay of raw data recorded on {report['date']}. No solver runs."
        if replay
        else "New calculation."
    )
    limits = settings["frequency_tolerance"], settings["q_tolerance"]
    print(f"Tolerances: {limits[0]:g} in ωa/2πc and {limits[1]:.0%} in Q\n")
    print("solver   setting  ωa/2πc        Q  overlap  misfit")
    print(
        f"caladan  {'mode ' + wanted['band']:7}  {wanted['frequency']:.5f}  {wanted['q']:7.1f}"
    )
    verdicts = {}
    for name, state in report["solvers"].items():
        if state["status"] != "ran":
            verdicts[name] = state["status"], state["message"]
            continue
        rows = fits(name, report, folder)
        for row in rows:
            text = f"{name:7}  {row['setting']:7}  "
            if "frequency" in row:
                text += (
                    f"{row['frequency']:.5f}  {row['q']:7.1f}  {row['overlap']:7.3f}"
                )
            else:
                text += f"{'none':>25}"
            print(f"{text}  {row['misfit']:.0e}")
        verdicts[name] = judge(rows, wanted, limits)
    print()
    for name, (verdict, reason) in verdicts.items():
        print(f"{name}: {verdict}" + (f" ({reason})" if reason else ""))
    return {name: verdict for name, (verdict, _) in verdicts.items()}


def main():
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("design", nargs="?", help="fan, triangle or an NPZ file")
    parser.add_argument("--replay", type=Path, metavar="FOLDER")
    parser.add_argument("--output", type=Path, metavar="FOLDER", help="a new folder")
    parser.add_argument("--band", choices="ABCD", help="default: the brightest")
    parser.add_argument(
        "--solvers", nargs="+", choices=SETTINGS, default=list(SETTINGS)
    )
    parser.add_argument("--resolutions", nargs="+", type=int, default=[16, 24, 32])
    parser.add_argument("--orders", nargs="+", type=int, default=[50, 100, 200])
    parser.add_argument("--reach", type=float, default=0.01, help="in ωa/2πc")
    parser.add_argument("--meep-time", type=float, default=200, help="in a/c")
    parser.add_argument("--frequency-tolerance", type=float, default=0.001)
    parser.add_argument("--q-tolerance", type=float, default=0.05)
    for name in SETTINGS:
        parser.add_argument(
            f"--{name}-python",
            default=sys.executable,
            metavar="PATH",
            help=f"Python with {name} and Caladan",
        )
    args = parser.parse_args()
    if (args.replay is None) == (args.design is None):
        parser.error("give a design or --replay")
    if args.replay:
        show(json.loads((args.replay / "report.json").read_text()), args.replay, True)
        return
    if args.output is None:
        parser.error("a new calculation needs --output")
    structure = design(args.design)
    check(structure)
    # Why: Data of an earlier run must never pass for the result of this one.
    args.output.mkdir(parents=True)
    report = {
        "date": date.today().isoformat(),
        "design": Path(args.design).name,
        "settings": {
            "resolutions": args.resolutions,
            "orders": args.orders,
            "reach": args.reach,
            "frequency_tolerance": args.frequency_tolerance,
            "q_tolerance": args.q_tolerance,
            "meep_time": args.meep_time,
            "meep_wait": 20,
            "meep_step": 0.5,
            "meep_fwidth": 0.1,
            "meep_padding": 1.5,
            "meep_pml": 1.5,
            "s4_grid": 24,
            "s4_points": 21,
        },
        "versions": {
            "caladan": cal.__version__,
            "python": platform.python_version(),
            "numpy": np.__version__,
            "scipy": scipy.__version__,
        },
        "target": target(structure, args.band),
        "solvers": {},
    }
    cal.save_results(args.output / "design.npz", {}, structure=structure, settings={})
    file = args.output / "report.json"
    file.write_text(json.dumps(report, indent=2) + "\n")
    for name in args.solvers:
        report["solvers"][name] = launch(
            name, getattr(args, f"{name}_python"), args.output
        )
        file.write_text(json.dumps(report, indent=2) + "\n")
    show(report, args.output, False)


if __name__ == "__main__":
    main()
