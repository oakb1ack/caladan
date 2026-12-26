"""Run Meep or S4 for one design and write the raw channels, see fit.py.

run.py starts this in a process of its own, so that a solver can live in another
Python environment and a crash does not end the comparison.
"""

import importlib
import json
import sys
from importlib import metadata
from pathlib import Path

import numpy as np

import caladan as cal
from benchmarks.crosscheck.fit import CHANNELS, fit_scan, match, project, quality
from benchmarks.export import meep_geometry, s4_simulation

MODULES = {"meep": "meep", "s4": "S4"}
MISSING = 3


def middle(structure):
    """Return the height of the middle of the patterned film in periods."""
    period = structure.lattice.a1[0]
    bottom = 0.0
    for layer in structure.layers:
        if layer.holes:
            return (bottom + layer.thickness / 2) / period
        bottom += layer.thickness
    raise ValueError("the design needs a patterned layer")


def symmetric(structure):
    layers = structure.layers
    return layers == layers[::-1] and structure.lower == structure.upper


def save(path, name, axis, data):
    columns = [axis]
    names = [name]
    for channel, values in zip(CHANNELS, np.asarray(data).T, strict=True):
        if np.iscomplexobj(values):
            columns += [values.real, values.imag]
            names += [f"{channel}_real", f"{channel}_imag"]
        else:
            columns.append(values)
            names.append(channel)
    np.savetxt(
        path,
        np.column_stack(columns),
        "%.9g",
        delimiter=",",
        header=",".join(names),
        comments="",
    )


def recorder(plane):
    """Return a list and the Meep step function that adds the channels to it."""
    import meep as mp

    samples = []

    def record(sim):
        x, y, _, weights = sim.get_array_metadata(vol=plane)
        fields = [sim.get_array(name, vol=plane) for name in (mp.Ex, mp.Ey)]
        weights = np.reshape(weights, fields[0].shape)
        samples.append(project(*(f.T for f in fields), x, y, weights.T))

    return samples, record


def run_meep(structure, job, folder):
    import meep as mp

    mp.verbosity(0)
    settings, target = job["settings"], job["target"]
    pml = settings["meep_pml"]
    padding = settings["meep_padding"] + pml
    total = sum(layer.thickness for layer in structure.layers)
    z = middle(structure) - total / structure.lattice.a1[0] / 2
    for resolution in settings["resolutions"]:
        cell, geometry = meep_geometry(structure, padding)
        plane = mp.Volume(center=mp.Vector3(z=z), size=mp.Vector3(1, 1, 0))
        # Why: A uniform sheet drives every mode that emits this polarization.
        sources = [
            mp.Source(
                mp.GaussianSource(target["frequency"], fwidth=settings["meep_fwidth"]),
                component=component,
                center=plane.center,
                size=plane.size,
                amplitude=amplitude,
            )
            for component, amplitude in zip(
                (mp.Ex, mp.Ey), target["polarization"], strict=True
            )
            if abs(amplitude) > 1e-6
        ]
        sim = mp.Simulation(
            cell_size=cell,
            resolution=resolution,
            geometry=geometry,
            sources=sources,
            boundary_layers=[mp.PML(pml, direction=mp.Z)],
            k_point=mp.Vector3(),
            symmetries=[mp.Mirror(mp.Z, phase=1)] if symmetric(structure) else [],
        )
        samples, record = recorder(plane)
        step = settings["meep_step"]
        sim.run(until_after_sources=settings["meep_wait"])
        sim.run(mp.at_every(step, record), until=settings["meep_time"])
        time = step * np.arange(len(samples))
        save(folder / f"meep_{resolution}.csv", "time", time, np.real(samples))


def run_s4(structure, job, folder):
    settings, target = job["settings"], job["target"]
    expected = np.array(target["waves_real"]) + 1j * np.array(target["waves_imag"])
    height, points = middle(structure), settings["s4_grid"]
    positions = np.arange(points) / points

    def scan(sim, centre, half, count):
        frequencies = np.linspace(centre - half, centre + half, count)
        rows = []
        for frequency in frequencies:
            sim.SetFrequency(float(frequency))
            electric, _ = sim.GetFieldsOnGrid(
                z=height, NumSamples=(points, points), Format="Array"
            )
            fields = np.array(electric)
            rows.append(project(fields[..., 0], fields[..., 1], positions, positions))
        return frequencies, np.array(rows)

    ex, ey = target["polarization"]
    guess, half = target["frequency"], settings["reach"]
    for number, orders in enumerate(settings["orders"]):
        sim = s4_simulation(structure, orders)
        sim.SetExcitationPlanewave(IncidenceAngles=(0, 0), sAmplitude=ey, pAmplitude=ex)
        if not number:
            frequencies, rows = scan(sim, guess, half, 41)
            save(folder / "s4_wide.csv", "frequency", frequencies, rows)
            poles, amplitudes, _ = fit_scan(frequencies, rows, 4)
            found = match(poles, amplitudes, expected, guess, half)
            if found is None:
                raise RuntimeError("no resonance in the first scan")
            guess, half = found[0].real, max(4 * abs(found[0].imag), 1e-7)
        for _ in range(2):
            frequencies, rows = scan(sim, guess, half, settings["s4_points"])
            poles, amplitudes, _ = fit_scan(frequencies, rows)
            found = match(poles, amplitudes, expected, guess, half)
            if found is None:
                break
            guess, half = found[0].real, max(4 * abs(found[0].imag), 1e-7)
        save(folder / f"s4_{orders}.csv", "frequency", frequencies, rows)
        if found is not None:
            print(orders, found[0].real, quality(found[0]), file=sys.stderr, flush=True)


def main():
    name, folder = sys.argv[1], Path(sys.argv[2])
    try:
        importlib.import_module(MODULES[name])
    except ImportError as error:
        print(error, file=sys.stderr)
        raise SystemExit(MISSING) from None
    job = json.loads((folder / "report.json").read_text())
    structure = cal.load_results(folder / "design.npz").structure
    # Why: The solver may print to stdout, so the version goes to a file.
    try:
        version = metadata.version(MODULES[name])
    except metadata.PackageNotFoundError:
        version = getattr(sys.modules[MODULES[name]], "__version__", "unknown")
    {"meep": run_meep, "s4": run_s4}[name](structure, job, folder)
    (folder / f"{name}.version").write_text(version)


if __name__ == "__main__":
    main()
