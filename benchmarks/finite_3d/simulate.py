"""Record the light in a finite photonic crystal in 3D with Meep, for compare.py.

Run `python -m benchmarks.finite_3d.simulate FOLDER` with Meep, and with
`--balance RESOLUTION WAIT` for the energy balance of the lasing mode. Finished cases
are kept. Lengths are in periods and frequencies in c/a.
"""

import argparse
import math
from multiprocessing import Pool
from pathlib import Path

import numpy as np

from benchmarks.meep_2d.simulate import SYMMETRIES, projections

FILM, CLADDING, HOLE = 3.5, 2.5, 2.0
FRACTION = 0.16
RADIUS = math.sqrt(FRACTION / math.pi)
AVERAGE = FILM**2 + FRACTION * (HOLE**2 - FILM**2)
THICKNESS = 0.4
CENTER = 0.348
# Why: The planes that split edge from surface loss lie beyond the guided field.
SIDE, TOP = 0.5, 1.6
BASE = {"margin": 1.0, "absorber": 2.0, "time": 700}
PLANES = {"x": ("Ey", "Ez", "Hy", "Hz"), "z": ("Ex", "Ey", "Hx", "Hy")}
FRAMES = 160


def cases(options):
    """Return (periods, symmetry, resolution, margin, absorber, time)."""
    settings = [getattr(options, key) for key in BASE]
    return [
        (options.periods, symmetry, resolution, *settings)
        for resolution in options.resolutions
        for symmetry in options.symmetries
    ]


def name(case):
    return "_".join(map(str, case)) + ".npz"


def build(case):
    """Return the simulation of one symmetry class with random sources."""
    import meep as mp

    periods, symmetry, resolution, margin, absorber, _ = case
    mp.verbosity(0)
    centers = np.arange(periods) - (periods - 1) / 2
    hole = mp.Medium(index=HOLE)
    geometry = [
        # Why: solve_finite continues the averaged guide beyond the crystal.
        mp.Block(
            mp.Vector3(mp.inf, mp.inf, THICKNESS), material=mp.Medium(epsilon=AVERAGE)
        ),
        mp.Block(
            mp.Vector3(periods, periods, THICKNESS), material=mp.Medium(index=FILM)
        ),
        *(
            mp.Cylinder(
                RADIUS, height=THICKNESS, center=mp.Vector3(x, y), material=hole
            )
            for x in centers
            for y in centers
        ),
    ]
    random = np.random.default_rng(0)
    pulse = mp.GaussianSource(CENTER, fwidth=0.04, cutoff=8)
    sources = [
        mp.Source(pulse, component=mp.Hz, center=mp.Vector3(x, y), amplitude=a)
        for x, y, a in zip(
            *random.uniform(0, periods / 2, (2, 40)),
            random.normal(size=40),
            strict=True,
        )
    ]
    side = periods + 2 * (margin + absorber)
    height = 2 * (TOP + 0.4 + absorber)
    phases = SYMMETRIES[symmetry]
    return mp.Simulation(
        cell_size=mp.Vector3(side, side, height),
        resolution=resolution,
        geometry=geometry,
        sources=sources,
        default_material=mp.Medium(index=CLADDING),
        boundary_layers=[mp.PML(absorber)],
        symmetries=[
            mp.Mirror(mp.X, phase=phases[0]),
            mp.Mirror(mp.Y, phase=phases[1]),
            # Why: The guide is symmetric in height, which separates TE from TM.
            mp.Mirror(mp.Z, phase=1),
        ],
    )


def record(job):
    """Save the four waves at mid-height and the fields on the planes."""
    import meep as mp

    folder, case = job
    periods, _, resolution, *_, time = case
    sim = build(case)
    half = periods // 2
    edge = half + SIDE
    middle = mp.Volume(mp.Vector3(half / 2, half / 2), size=mp.Vector3(half, half))
    planes = {
        "x": mp.Volume(
            mp.Vector3(edge, edge / 2, TOP / 2), size=mp.Vector3(0, edge, TOP)
        ),
        "z": mp.Volume(
            mp.Vector3(edge / 2, edge / 2, TOP), size=mp.Vector3(edge, edge)
        ),
        "y": mp.Volume(
            mp.Vector3(edge / 2, edge, TOP / 2), size=mp.Vector3(edge, 0, TOP)
        ),
    }
    components = PLANES | {"y": ("Ex", "Ez", "Hx", "Hz")}
    sim.init_sim()
    x, y, *_ = sim.get_array_metadata(vol=middle)
    (flat_x, *waves_x), (flat_y, *waves_y) = (
        projections(np.array(v), half) for v in (x, y)
    )
    weights = {
        k: np.squeeze(sim.get_array_metadata(vol=v)[3]) for k, v in planes.items()
    }
    samples, frames = [], {key: [] for key in planes}

    def sample(sim):
        field = sim.get_array(mp.Hz, vol=middle)
        parts = [wave @ field @ flat_y.T for wave in waves_x]
        parts += [flat_x @ field @ wave.T for wave in waves_y]
        samples.append(np.array(parts))
        if len(frames["z"]) < FRAMES:
            for key, volume in planes.items():
                fields = [
                    sim.get_array(getattr(mp, c), vol=volume) for c in components[key]
                ]
                frames[key].append(np.array(fields, np.float32))

    # Why: Five samples in four periods keep the band apart from its mirror image.
    step = round(1.25 / CENTER * 2 * resolution) / (2 * resolution)
    sim.run(until_after_sources=60)
    sim.run(mp.at_every(step, sample), until=time)
    arrays = {f"plane_{k}": np.array(v) for k, v in frames.items()}
    arrays |= {f"weight_{k}": v for k, v in weights.items()}
    np.savez(Path(folder) / name(case), signal=np.array(samples), step=step, **arrays)
    return case


def balance(periods, resolution, wait):
    """Return the decay of the lasing mode from its flux and from its energy.

    After the wait only the mode with the lowest loss is left. Both are amplitude
    rates: half the power through a closed box over the energy in it, and half the
    decay of that energy.
    """
    import meep as mp

    sim = build((periods, "ee", resolution, *BASE.values()))
    side = periods + 2 * SIDE
    box = mp.Volume(mp.Vector3(), size=mp.Vector3(side, side, 2 * TOP))
    faces = [
        (mp.X, mp.Vector3(side / 2), mp.Vector3(0, side, 2 * TOP)),
        (mp.Y, mp.Vector3(0, side / 2), mp.Vector3(side, 0, 2 * TOP)),
        (mp.Z, mp.Vector3(0, 0, TOP), mp.Vector3(side, side)),
    ]
    rows = []

    def measure(sim):
        energy = sim.field_energy_in_box(box)
        flux = [2 * sim.flux_in_box(d, center=c, size=s) for d, c, s in faces]
        rows.append((sim.meep_time(), energy, *flux))

    sim.run(until=wait)
    sim.run(mp.at_every(0.2, measure), until=20 / CENTER)
    t, energy, *flux = np.array(rows).T
    total = sum(flux)
    slope = np.polyfit(t, np.log(energy), 1)[0]
    # Why: Flux and energy decay together, so the ratio of their means is the rate.
    return total.mean() / energy.mean() / 2, -slope / 2, flux[2].mean() / total.mean()


def band_edges(resolution):
    """Return the frequencies of A, B and the pair C, D, and the Q of the pair.

    The holes sit on the grid as in the finite crystal, because on a coarse grid the
    edges depend on that.
    """
    import meep as mp

    mp.verbosity(0)
    centers = [mp.Vector3(x, y) for x in (-0.5, 0.5) for y in (-0.5, 0.5)]
    found = []
    for symmetry in ("ee", "oe"):
        sim = mp.Simulation(
            cell_size=mp.Vector3(2, 2, 2 * (TOP + 0.4 + BASE["absorber"])),
            resolution=resolution,
            geometry=[
                mp.Block(
                    mp.Vector3(mp.inf, mp.inf, THICKNESS),
                    material=mp.Medium(index=FILM),
                ),
                *(
                    mp.Cylinder(
                        RADIUS,
                        height=THICKNESS,
                        center=center,
                        material=mp.Medium(index=HOLE),
                    )
                    for center in centers
                ),
            ],
            # Why: The same source in all four cells reaches only the modes at Γ.
            sources=[
                mp.Source(
                    mp.GaussianSource(CENTER, fwidth=0.05),
                    component=mp.Hz,
                    center=center + mp.Vector3(0.1, 0.3),
                )
                for center in centers
            ],
            default_material=mp.Medium(index=CLADDING),
            boundary_layers=[mp.PML(BASE["absorber"], direction=mp.Z)],
            k_point=mp.Vector3(),
            symmetries=[
                *(
                    mp.Mirror(axis, phase=phase)
                    for axis, phase in zip(
                        (mp.X, mp.Y), SYMMETRIES[symmetry], strict=True
                    )
                ),
                mp.Mirror(mp.Z, phase=1),
            ],
        )
        monitor = mp.Harminv(mp.Hz, mp.Vector3(0.7, 0.9), CENTER, 0.05)
        sim.run(mp.after_sources(monitor), until_after_sources=500)
        strongest = sorted(monitor.modes, key=lambda mode: -abs(mode.amp))
        found.append(strongest[: 2 if symmetry == "ee" else 1])
    (first, second), (pair,) = found
    return [*sorted((first.freq, second.freq)), pair.freq, pair.Q]


def guide(resolution):
    """Return the frequency of the averaged guide on the grid at β."""
    import meep as mp

    mp.verbosity(0)
    sim = mp.Simulation(
        cell_size=mp.Vector3(1, 0, 2 * (TOP + 0.4 + BASE["absorber"])),
        resolution=resolution,
        geometry=[
            mp.Block(
                mp.Vector3(mp.inf, mp.inf, THICKNESS),
                material=mp.Medium(epsilon=AVERAGE),
            )
        ],
        sources=[
            mp.Source(
                mp.GaussianSource(CENTER, fwidth=0.05),
                component=mp.Ey,
                center=mp.Vector3(),
            )
        ],
        default_material=mp.Medium(index=CLADDING),
        boundary_layers=[mp.PML(BASE["absorber"], direction=mp.Z)],
        k_point=mp.Vector3(1),
    )
    monitor = mp.Harminv(mp.Ey, mp.Vector3(0.1), CENTER, 0.05)
    sim.run(mp.after_sources(monitor), until_after_sources=1000)
    return max(monitor.modes, key=lambda mode: abs(mode.amp)).freq


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    parser.add_argument("--resolutions", type=int, nargs="+", default=[10, 15, 20])
    parser.add_argument("--periods", type=int, default=20)
    parser.add_argument("--symmetries", nargs="+", default=list(SYMMETRIES))
    for key, value in BASE.items():
        parser.add_argument(f"--{key}", type=type(value), default=value)
    parser.add_argument("--balance", type=int, nargs=2, metavar=("RESOLUTION", "WAIT"))
    parser.add_argument("--processes", type=int, default=3)
    options = parser.parse_args()
    if options.balance:
        print(
            "flux, energy, surface share", *balance(options.periods, *options.balance)
        )
        return
    options.folder.mkdir(exist_ok=True)
    for resolution in options.resolutions:
        path = options.folder / f"guide_{resolution}.npy"
        if not path.exists():
            np.save(path, [guide(resolution), *band_edges(resolution)])
    jobs = [
        (options.folder, case)
        for case in cases(options)
        if not (options.folder / name(case)).exists()
    ]
    with Pool(options.processes, maxtasksperchild=1) as pool:
        for case in pool.imap_unordered(record, jobs, chunksize=1):
            print(*case, flush=True)


if __name__ == "__main__":
    main()
