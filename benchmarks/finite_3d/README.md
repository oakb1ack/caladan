# Finite 3D crystals against Meep

Loss and mode order of small finite crystals against [Meep](https://meep.readthedocs.io) in full 3D ([#194](https://github.com/oakb1ack/caladan/issues/194)). Circular holes of index 2 lie in a film of index 3.5 between claddings of index 2.5.

```sh
export OPENBLAS_NUM_THREADS=1
python -m benchmarks.finite_3d.simulate signals              # Meep, 4 hours
python -m benchmarks.finite_3d.simulate signals --periods 30 \
    --resolutions 15 20 --symmetries ee oe --time 2000       # Meep, 10 hours
python -m benchmarks.finite_3d.compare signals               # about 20 minutes
```

## Results

Amplitude loss αL of the lasing mode, and its gap to the next mode ([gaps.csv](gaps.csv)), with the [band edges](band_edges.csv) of each Meep grid.

| Periods | Points per period | Lasing, Meep | Caladan | Gap, Meep | Caladan | Zero sides | Open sides |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 20 | 10 | 0.722 | 0.734 | 0.242 | 0.394 | 0.193 | 0.286 |
| 20 | 15 | 0.619 | 0.620 | 0.037 | 0.311 | 0.076 | 0.131 |
| 20 | 20 | 0.669 | 0.662 | 0.087 | 0.257 | 0.102 | 0.177 |
| 30 | 15 | 0.368 | 0.369 | 0.054 | 0.240 | 0.068 | 0.126 |
| 30 | 20 | 0.404 | 0.400 | 0.132 | 0.316 | 0.104 | 0.162 |

- **The lasing mode agrees.** Its loss is within 2% and its envelope overlap is at least 0.994.
- **Caladan's gap is 1.6 to 8 times too large.**
- **The main cause is sideways spreading,** a shift of q²/2β that the four-wave equations leave out. [compare.py](compare.py) adds it with nothing fitted. The envelopes are zero at the sides, or continue as light that leaves (open).
- **Open sides describe the modes best.** The mean overlap with 82 Meep modes is 0.79 in Caladan, 0.90 with zero sides and 0.95 with open sides ([modes.csv](modes.csv)). The gap is closer with zero sides.
- **`solve_lasing` misses the lasing mode of this film from 70 µm to 1 mm.** `FiniteMode.resolved` rejects it, and the mode returned has 2.3 times its loss.

## Limits

- Meep's gap has not converged with the grid. With open sides, Caladan's is still 1.2 to 3.5 times as large.
- Lasers, TM waves, several layers and asymmetric holes were not tested.
- In Meep, the power through a closed box gives αL of 0.710 at 20 periods and 10 points, the energy decay 0.721 and the fit 0.722.
