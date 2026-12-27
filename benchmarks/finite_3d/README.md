# Finite 3D cavity against Meep

Frequency, loss and mode order of small finite crystals, from Caladan and from [Meep](https://meep.readthedocs.io) in full 3D ([#194](https://github.com/oakb1ack/caladan/issues/194)). The crystals are 20 and 30 periods wide, with circular holes (index 2, filling fraction 0.16) in a film of index 3.5, 0.4 periods thick, between claddings of index 2.5. The averaged film continues beyond the crystal. The stack is symmetric in height, so TE and TM do not mix.

```sh
export OPENBLAS_NUM_THREADS=1
python -m benchmarks.finite_3d.simulate signals                                    # Meep, 4 hours
python -m benchmarks.finite_3d.simulate signals --periods 30 --resolutions 15 20 \
    --symmetries ee oe --time 2000                                                 # Meep, 10 hours
python -m benchmarks.finite_3d.compare signals                                     # 5 minutes
```

## The lasing mode is right, the gap to the next mode is not

Loss αL of the two lowest modes. Meep's grid shifts the band edges, so Caladan uses the edges of the same grid ([band_edges.csv](band_edges.csv)). The last column adds the term explained below.

| Periods | Points per period | Lasing, Meep | Caladan | Second, Meep | Caladan | Gap, Meep | Caladan | With spreading |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 20 | 10 | 0.722 | 0.734 | 0.964 | 1.129 | 0.242 | 0.394 | 0.193 |
| 20 | 15 | 0.619 | 0.620 | 0.656 | 0.931 | 0.037 | 0.311 | 0.076 |
| 20 | 20 | 0.669 | 0.662 | 0.756 | 0.918 | 0.087 | 0.257 | 0.102 |
| 30 | 15 | 0.368 | 0.369 | 0.422 | 0.609 | 0.054 | 0.240 | 0.068 |
| 30 | 20 | 0.404 | 0.400 | 0.537 | 0.715 | 0.132 | 0.316 | 0.104 |

- **The lasing mode agrees.** Its loss is within 2%, its envelope overlaps by at least 0.994, and both agree that it lases. The surfaces take 12.4% of its loss at 20 periods and 17.7% at 30. Caladan with its own coupling gives 11.6% and 17.1%.
- **Caladan's gap is too large on every grid,** by 1.6 to 8 times, and by 3.0 and 2.4 times on the finest. The mode that Meep finds second has a finer envelope. Caladan has no counterpart with a similar loss.
- **Meep's gap has not converged.** It is a small difference that follows the band edges of each grid. With 15 points the hole centers fall between grid points, so the three grids do not form one series.
- The lowest bright mode at 20 periods loses 10 to 12% more in Meep. The surfaces take 38 to 42% of its loss, against 46% in Caladan.

## Why: light also spreads sideways

The four-wave equations let a wave along x take any profile along y. A real one spreads, which shifts it by q²/2β. The term was already seen [in 2D](../meep_2d/README.md#fast-modes) and `FiniteMode.dropped_detuning` estimates it. `spectrum(..., spreading=True)` in [compare.py](compare.py) adds it, with envelopes that end at zero on the sides they run along. Nothing is fitted.

- **It removes most of the error of the gap,** as the last column shows. The mean overlap with 82 modes of Meep rises from 0.79 to 0.90 ([modes.csv](modes.csv)).
- **It is not a finished model.** The loss of fast modes stays too low, by up to 40%, and that of the lasing mode gets 2 to 7% too high. At 30 periods the second mode still overlaps by only about 0.8.
- **The condition at the sides matters a little.** With the zero half a period outside the crystal, the gaps change by up to 0.03 and the mean overlap is 0.93.
- With Caladan's own coupling, the gap falls from 0.257 to 0.098 at 20 periods and from 0.300 to 0.106 at 30 ([gaps.csv](gaps.csv)). From 20 to 34 sections, it changes by up to 0.008.

The crystals here are far smaller than a laser, where the term is weaker. Whether the gap of a laser hundreds of periods wide is too large is not known. TM waves, several layers and holes without mirror symmetry were not tested.

## Method

- Random sources excite each symmetry class with a pulse. The script records the four waves in every cell and fits all decaying modes at once. `fit_error` is the largest change among four fits, and modes above 0.03 are left out.
- Two planes beside the crystal and one above it, fitted together with the envelopes, split the loss into edge and surface. Cells stay empty where the short record of the planes cannot separate two modes.
- **Energy balances.** At 20 periods and 10 points, `--balance 10 1800` compares the power through a closed box with the decay of the energy in it. They give αL of 0.710 and 0.721 for the lasing mode, against 0.722 from the fit. The surfaces take 12.1%, against 12.2%. After a wait of 1000 both rates are 5% higher, because other modes are still present.
- An absorber of 3 periods instead of 2, a margin of 2 instead of 1, or a run time of 1000 instead of 700 changes αL of the lowest modes by at most 0.001, at 20 periods and 10 points.
- At 30 periods, a run time of 700 cannot separate the modes near the second one. Two fits gave 0.33 and 0.45.
- In the infinite crystal at 30 points per period, Meep's band edges are within 0.0007 of Caladan's in ωa/2πc. The bright pair has a Q of 125 in Meep and 122 in Caladan.
