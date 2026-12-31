# Benchmarks

Each directory compares Caladan with a reference. It holds scripts, data, main result and caveats.

| Directory | Reference | External solver |
|---|---|---|
| [gehrsitz_2000](gehrsitz_2000) | AlGaAs index at 23 °C | None |
| [group_index](group_index) | Group index of a dispersive slab | None |
| [circular_pump](circular_pump) | Carriers around a round pump | None |
| [liang_2011](liang_2011) | Infinite periodic PCSELs | None |
| [liang_2012](liang_2012) | Finite square cavities and beams | None |
| [beam_steering](beam_steering) | Beam of a phase ramp | None |
| [wenzel_2025](wenzel_2025) | Coupling, thresholds, linewidth and mode limit | None |
| [cwt3d](cwt3d) | The same model in an independent solver | cwt3d |
| [yoshida_2023](yoshida_2023) | Coupling, loss and margin at 3 mm | None |
| [size_scaling](size_scaling) | Losses of wide cavities | None |
| [rcwa](rcwa) | Radiation, and validity in hole index | grcwa |
| [fan_2002](fan_2002) | Guided resonances of a slab in air | Meep |
| [gme](gme) | Bands, decay and winding in the Fan slab | Legume |
| [cell_field](cell_field) | Field inside one cell | Meep |
| [meep_2d](meep_2d) | Edge loss of finite 2D crystals | Meep |
| [finite_3d](finite_3d) | Modes of small 3D crystals | Meep |
| [liu_2012](liu_2012) | Transmission of the Fan slab | S4 |
| [cerjan_2019](cerjan_2019) | Bound states between columns | Meep |
| [mask](mask) | Modes after GDSII export and readback | gdstk |
| [crosscheck](crosscheck) | Any periodic design | Meep, S4 |
| [own_frequency](own_frequency) | Fixed Bragg frequency and guided TM modes | grcwa |
| [cost](cost) | Solver time and memory on Linux | None |

## Rerun

Recompute every benchmark that needs only Caladan and compare with the recorded data, in about six minutes. The exit code is 1 if a change exceeds its limit.

```sh
python -m benchmarks
python -m benchmarks liang_2011 wenzel_2025/linewidth.csv   # only these
```

- `--list` prints the names only.
- `--checkpoint-dir DIR` keeps completed records, to resume an interrupted run.
- `--manifest FILE` records versions, thread settings and reference hashes.
- `--json FILE` writes the comparison as JSON.

`python -m benchmarks --help` explains each option. Meep, S4, grcwa, cwt3d, Legume, gdstk and matplotlib are needed only to recompute external references or draw figures.

[`export.py`](export.py) builds S4 and Meep models from a Caladan structure.
