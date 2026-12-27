# Liang et al. (2012): finite square-lattice PCSELs

Thresholds and beams of 70 µm cavities with circular (CC) and equilateral triangular (ET) holes, against [Opt. Express 20, 15945](https://doi.org/10.1364/OE.20.015945) and Y. Liang's [dissertation](https://repository.kulib.kyoto-u.ac.jp/server/api/core/bitstreams/afc11b0d-8eba-4c24-ab85-b616c19b5d45/content).

```sh
export OPENBLAS_NUM_THREADS=1
python -m benchmarks.liang_2012.thresholds > benchmarks/liang_2012/thresholds.csv
```

The modules `refinement`, `spectrum`, `beam` and `beam_figure` write their CSV files in the same way.

| | | A | B | C | D |
|---|---|---:|---:|---:|---:|
| CC, αL | Table 2 | 0.23 | 0.52 | 2.18 | 2.18 |
| | Caladan | 0.2283 | 0.5209 | 2.2219 | 2.2219 |
| ET, αL | Table 2 | 0.43 | 0.57 | 2.08 | 2.01 |
| | Caladan | 0.4297 | 0.5649 | 1.9820 | 2.0523 |

α is an amplitude loss. Modes A and B agree within 0.01 on the paper's grid of 14 sections. The beams of mode A match the figures of the dissertation with an RMS difference of at most 0.026 of the peak. The ring of CC has a radius of 0.55°, against 0.55 to 0.57° in the figure.

- Modes C and D do not agree. For ET, the arrows of the paper point to other modes, whose fields change sign from cell to cell. Caladan marks those as [unresolved](../../src/caladan/finite.py).
- With reflections, C and D come within 0.011 of the markers that the dissertation plots for ET, and within 0.01 of Table 2 for CC. The dissertation states that it neglects reflections, so the reason is unknown.
- The angle bar of the beam figure is wrong by a factor of 1.7. The comparison takes the scale from the side lobes, which diffraction fixes at λ/L = 0.81°.
- For ET, the on-axis intensity is 0.79 of the peak against 0.84 to 0.91 in the figure.
- For an infinite ET device, the losses of A and B are 2 to 5% above the dissertation. This difference is unexplained.
