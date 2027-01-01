# Choose an example

[Install Caladan](../README.md#install). Run from the repository root. Figures need Matplotlib. Without a filename, the scripts print text only.

## Build and inspect a structure

| Command | What to look for |
|---|---|
| `python examples/bragg.py` | Start here: index, overlaps and field. |
| `python examples/contact_modes.py` | Mode choice by active overlap. |
| `python examples/circular_hole.py` | Fourier phase of a shifted hole. |
| `python examples/algaas.py` | Dispersive band edges in AlGaAs. |
| `python examples/tabulated_index.py` | Tabulated optical constants. |
| `python examples/traced_hole.py` | Polygon from a micrograph. |
| `python examples/double_lattice.py` | Displacement between two holes. |
| `python examples/mirror_angles.py` | Mirror reflection versus angle. |
| `python examples/mirror_delay.py` | Pulse delay in a stop band. |
| `python examples/draw_structure.py structure.png` | Vertical mode and unit cell. |

## Compare modes and beams

| Command | What to look for |
|---|---|
| `python examples/design.py` | Designs ranked by loss margin. Sweep with `--full --plot design.png`. |
| `python examples/near_gamma_bands.py` | Axial and diagonal bands. |
| `python examples/spectrometer.py` | Resolution of two spectral lines. |
| `python examples/mode_units.py` | Wavelength and loss conversions. |
| `python examples/band_curvature.py` | Curvature of band A at Γ. |
| `python examples/group_velocity.py` | Group velocity near Γ. |
| `python examples/track_modes.py` | Modes whose loss ranking changes. |
| `python examples/cell_field.py modes.png` | Field inside one period. |
| `python examples/far_field.py beams.png` | Beams of two hole shapes. |
| `python examples/circular_polarization.py` | Sign of S3 on both surfaces. |
| `python examples/polarization_winding.py` | Turns of the polarization axis. |
| `python examples/refraction.py` | Collection with refraction. |
| `python examples/fiber_coupling.py` | Coupling into a Gaussian mode. |

## Estimate threshold and output

| Command | What to look for |
|---|---|
| `python examples/threshold_gain.py` | Gain needed with a doped cladding. |
| `python examples/carriers.py` | Carrier density and current at threshold. |
| `python examples/pump_shapes.py` | Pump profiles of equal current. |
| `python examples/electrode.py` | Mode discrimination versus electrode diameter. |
| `python examples/length_series.py` | Edge loss inferred from cavity length. |
| `python examples/light_current.py` | Collected power versus current and aperture. |

## Longer studies

These use four processes and take several minutes. Set `OPENBLAS_NUM_THREADS=1` first.

- `python -m examples.study.report` replays a [design study](study/README.md).
- `python -m examples.fabrication.tolerances` compares [fabrication spread](fabrication/README.md).
- `python -m examples.optimization.search` compares [constrained searches](optimization/README.md).
