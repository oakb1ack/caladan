# Choose an example

Install [Caladan](../README.md#install) and run the commands from the repository root. Results print to the terminal. Figures need Matplotlib.

## Build and inspect a structure

| Command | What to look for |
|---|---|
| `python examples/bragg.py` | Start here for effective index, layer overlaps and the vertical field. |
| `python examples/circular_hole.py` | Check the Fourier harmonics of a circular hole. |
| `python examples/algaas.py` | Find dispersive band edges with AlGaAs materials. |
| `python examples/tabulated_index.py` | Use tabulated optical constants in a dispersive Bragg calculation. |
| `python examples/traced_hole.py` | Trace a synthetic micrograph into a polygon. |
| `python examples/double_lattice.py` | Vary the displacement between two holes. |
| `python examples/mirror_angles.py` | Mirror reflection versus angle. |
| `python examples/draw_structure.py structure.png` | Draw the vertical mode and unit cell. Requires Matplotlib. |

## Compare modes and beams

| Command | What to look for |
|---|---|
| `python examples/design.py` | Rank four designs by power loss margin. The longer `--full --plot design.png` sweep needs Matplotlib for the plot. |
| `python examples/near_gamma_bands.py` | Axial/diagonal bands. |
| `python examples/band_curvature.py` | Curvature tensor of band A at Γ for two hole shapes. |
| `python examples/track_modes.py` | Follow physical modes through a change in loss ranking. |
| `python examples/cell_field.py modes.png` | Field inside one period. Omit the filename for text only. |
| `python examples/far_field.py beams.png` | Compare circular and triangular holes. Omit the filename for text only. |
| `python examples/polarization_winding.py` | Count turns of the polarization axis around the beam center. |
| `python examples/group_velocity.py` | Group velocity of band A near Γ. |
| `python examples/refraction.py` | Compare collection with and without angle-dependent refraction. |

## Estimate threshold and output

| Command | What to look for |
|---|---|
| `python examples/threshold_gain.py` | Material gain required with a doped cladding. |
| `python examples/carriers.py` | Carrier density and current at threshold. |
| `python examples/electrode.py` | Effect of electrode diameter on mode discrimination. |
| `python examples/light_current.py` | Power leaving each surface as current increases. |

## Longer studies

These commands use four processes and take several minutes. Set `OPENBLAS_NUM_THREADS=1` first.

- `python -m examples.study.report` replays a [design study](study/README.md) from specifications to mask.
- `python -m examples.fabrication.tolerances` compares [fabrication spread](fabrication/README.md) for 32 and 64 devices.
- `python -m examples.optimization.search` compares [constrained searches](optimization/README.md) with a grid and rechecks the best candidates.
