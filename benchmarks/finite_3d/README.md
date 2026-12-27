# Finite 3D crystals against Meep

Loss and mode order of small finite crystals, compared with [Meep](https://meep.readthedocs.io) in full 3D ([#194](https://github.com/oakb1ack/caladan/issues/194)). The crystals are 20 and 30 periods wide, with circular holes of index 2 in a film of index 3.5 between claddings of index 2.5.

```sh
export OPENBLAS_NUM_THREADS=1
python -m benchmarks.finite_3d.simulate signals              # Meep, 4 hours
python -m benchmarks.finite_3d.simulate signals --periods 30 \
    --resolutions 15 20 --symmetries ee oe --time 2000       # Meep, 10 hours
python -m benchmarks.finite_3d.compare signals               # 5 minutes
```

## Results

Amplitude loss αL of the lasing mode, and its gap to the next mode ([gaps.csv](gaps.csv)). Meep's grid shifts the band edges, so Caladan uses the [edges of the same grid](band_edges.csv).

| Periods | Points per period | Lasing, Meep | Caladan | Gap, Meep | Caladan | With spreading |
|---:|---:|---:|---:|---:|---:|---:|
| 20 | 10 | 0.722 | 0.734 | 0.242 | 0.394 | 0.193 |
| 20 | 15 | 0.619 | 0.620 | 0.037 | 0.311 | 0.076 |
| 20 | 20 | 0.669 | 0.662 | 0.087 | 0.257 | 0.102 |
| 30 | 15 | 0.368 | 0.369 | 0.054 | 0.240 | 0.068 |
| 30 | 20 | 0.404 | 0.400 | 0.132 | 0.316 | 0.104 |

- **The lasing mode agrees.** Its loss is within 2% and its envelope overlap is at least 0.994.
- **Caladan's gap is 1.6 to 8 times too large.**
- **The main cause is sideways spreading.** The four-wave equations leave out a shift of q²/2β. Adding it in [compare.py](compare.py), with nothing fitted, gives the last column. The mean overlap with 82 Meep modes rises from 0.79 to 0.89 ([modes.csv](modes.csv)).

## Limits

- Meep's gap has not converged with the grid.
- With spreading, fast modes still lose up to 40% too little, and the lasing mode loses 2 to 7% too much.
- The term is weaker in larger crystals, so the error for a real laser is not known.
- TM waves, several layers and asymmetric holes were not tested.

## Checks on Meep

At 20 periods and 10 points per period:

- The power leaving a closed box gives αL of 0.710 for the lasing mode, its energy decay 0.721, and the fit 0.722.
- A thicker absorber, a wider margin or a longer run changes αL of the lowest modes by at most 0.001.
