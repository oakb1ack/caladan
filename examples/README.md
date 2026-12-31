# Choose an example

[Install Caladan](../README.md#install). Run from the repository root. Figures need Matplotlib.

## Build and inspect a structure

| Command | What to look for |
|---|---|
| `python examples/bragg.py` | Effective index, overlaps and field. |
| `python examples/contact_modes.py` | Select by active overlap. |
| `python examples/circular_hole.py` | Check the Fourier harmonics of a circular hole. |
| `python examples/bragg.py` | Start here for effective index, layer overlaps and the vertical field. |
| `python examples/circular_hole.py` | [Fourier phase](circular_hole.py) after a quarter-period shift. |
| `python examples/algaas.py` | Find dispersive band edges with AlGaAs materials. |
| `python examples/tabulated_index.py` | Bragg calculation with tabulated indices. |
| `python examples/traced_hole.py` | Trace a synthetic micrograph and use the polygon in a calculation. |
| `python examples/double_lattice.py` | Vary the displacement between two holes and inspect feedback. |
| `python examples/tabulated_index.py` | Use tabulated optical constants in a dispersive Bragg calculation. |
| `python examples/traced_hole.py` | Trace a synthetic micrograph into a polygon. |
| `python examples/double_lattice.py` | Vary the displacement between two holes. |
| `python examples/mirror_angles.py` | Mirror reflection versus angle. |
| `python examples/draw_structure.py structure.png` | Draw the vertical mode and unit cell. Requires Matplotlib. |

## Compare modes and beams

| Command | What to look for |
|---|---|
| `python examples/design.py` | Rank by power loss margin. Plot with `--full --plot design.png`. |
| `python examples/near_gamma_bands.py` | Axial/diagonal bands. |
| `python examples/spectrometer.py` | Resolve spectral lines. |
| `python examples/band_curvature.py` | Curvature tensor of band A at Γ for two hole shapes. |
| `python examples/track_modes.py` | Follow modes as loss ranking changes. |
| `python examples/cell_field.py modes.png` | See the field inside one period. Omit the filename for text only. |
| `python examples/far_field.py beams.png` | Compare hole shapes. Omit the filename for text. |
| `python examples/circular_polarization.py` | S3 on both surfaces. |
| `python examples/design.py` | Rank four designs by loss margin. Plot the full sweep with `--full --plot design.png`. |
| `python examples/near_gamma_bands.py` | Axial/diagonal bands. |
| `python examples/mode_units.py` | Wavelength and power loss conversions. |
| `python examples/band_curvature.py` | Curvature tensor of band A at Γ for two hole shapes. |
| `python examples/track_modes.py` | Track modes as loss rankings change. |
| `python examples/cell_field.py modes.png` | One cell’s field. Omit filename for text. |
| `python examples/far_field.py beams.png` | Circular versus triangular holes. Omit filename for text. |
| `python examples/cell_field.py modes.png` | Field inside one period. Omit the filename for text only. |
| `python examples/far_field.py beams.png` | Compare circular and triangular holes. Omit the filename for text only. |
| `python examples/polarization_winding.py` | Count turns of the polarization axis. |
| `python examples/group_velocity.py` | Group velocity of band A near Γ. |
| `python examples/refraction.py` | Collection with and without angle-dependent refraction. |

## Estimate threshold and output

| Command | What to look for |
|---|---|
| `python examples/threshold_gain.py` | Gain with doped cladding. |
| `python examples/carriers.py` | Threshold current. |
| `python examples/pump_shapes.py` | Equal-current pump profiles. |
| `python examples/electrode.py` | Mode discrimination versus electrode diameter. |
| `python examples/light_current.py` | Power leaving each surface as current increases. |
| `python examples/threshold_gain.py` | Material gain required with a doped cladding. |
| `python examples/carriers.py` | Carrier density and current at threshold. |
| `python examples/electrode.py` | Effect of electrode diameter on mode discrimination. |
| `python examples/light_current.py` | Collected power versus current and numerical aperture. |
| `python examples/carriers.py` | Carrier density and current at threshold. |
| `python examples/electrode.py` | Mode discrimination versus electrode diameter. |
| `python examples/length_series.py` | Limits of inferring edge loss from cavity length. |
| `python examples/light_current.py` | Power leaving each surface as current increases. |

## Longer studies

These commands use four processes and take several minutes. Set `OPENBLAS_NUM_THREADS=1` first.

- `python -m examples.study.report` replays a [design study](study/README.md) from specifications to mask.
- `python -m examples.fabrication.tolerances` compares [fabrication spread](fabrication/README.md) for 32 and 64 devices.
- `python -m examples.optimization.search` compares [constrained searches](optimization/README.md) with a grid and rechecks the best candidates.
