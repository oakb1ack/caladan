# PCSEL radiation and frequency against RCWA

Caladan against rigorous coupled-wave analysis (RCWA) with [grcwa](https://github.com/weiliangjinca/grcwa). Frequencies are ωa/2πc. Q counts radiation only, so a lower Q is a higher loss.

```sh
pip install autograd && pip install --no-deps grcwa
python -m benchmarks.rcwa.band_edges > benchmarks/rcwa/band_edges.csv
```

The other modules write their CSV files in the same way. `bands` takes about 50 minutes.

## Validity range

The four modes at Γ of the Liang 2011 stack at a filling fraction of 0.16, as the index of the holes approaches that of the host, 3.57. The holes are circles (CC) and equilateral triangles (ET).

| Q, Caladan / RCWA, at a hole index of | 1 | 2 | 2.5 | 3 | 3.3 |
|---|---:|---:|---:|---:|---:|
| CC C, D | 188 / 232 | 284 / 310 | 475 / 497 | 1350 / 1380 | 5420 / 6640 |
| ET A | 1840 / 2650 | 4390 / 5940 | 8880 / 10,800 | 26,900 / 29,500 | 96,600 / 100,000 |
| ET B | 394,000 / 736,000 | 33,800 / 31,700 | 31,700 / 29,900 | 82,600 / 83,600 | 572,000 / 604,000 |
| ET C | 183 / 225 | 297 / 323 | 512 / 535 | 1490 / 1550 | 5990 / 6200 |
| ET D | 194 / 253 | 313 / 340 | 545 / 565 | 1600 / 1620 | 6450 / 7100 |

Frequencies agree within 0.0005. Circles keep A and B dark in both solvers.

- The loss of the bright modes is 23 to 30% too high for air holes, 9% at an index of 2 and at most 5% at 2.5 and 3. At 3.3 it is 3 to 23% too high.
- For `ET thin` in [band_edges.csv](band_edges.csv), a thinner stack with smaller air holes, it is 32 to 36% too high, or 26 to 31% with RCWA extrapolated. Caladan does not warn.
- The loss of ET mode B agrees within 7% from an index of 2. With `repeated=False` it is ninety times too low at 2 ([scattering.csv](scattering.csv)).
- **RCWA has not converged for ET mode A, nor for mode B with air holes.** With up to 613 orders, Q of mode A still falls by up to 3.3% in the last step ([weak.csv](weak.csv)). Do not judge accuracy by these cases.
- **Caladan leaves out guided TM modes.** Some lie within 0.0003 of a TE band edge ([polarization.csv](polarization.csv)).

## Bands near Γ

The same stack with a hole index of 2.5 and 3, along x and along the diagonal.

| Largest difference from RCWA | Hole index 2.5 | Hole index 3 |
|---|---:|---:|
| Frequency, q up to 0.01 · 2π/a | 0.0002 | 0.00007 |
| Loss, q up to 0.01 · 2π/a | 18% | 5% |
| Frequency, q up to 0.03 · 2π/a | 0.0003 | 0.00013 |
| Loss, q up to 0.03 · 2π/a | 2 times | 1.8 times |

- The four-wave model holds up to about 0.01 · 2π/a, or 2° in air. Beyond 0.015 the loss of the two upper bands is up to two times too low.
- The table leaves out losses below 4 × 10⁻⁵, which differ by up to 33%.
- From 49 to 101 RCWA orders, the largest difference near Γ falls from 26 to 18%, so it has not converged.

## Excess loss of bright modes

Caladan [solves](../own_frequency/README.md#bragg-frequency) the waves at the Bragg frequency, while bright modes lie up to 6% above it. Solving each mode at its own frequency removes most of the excess loss.

| Q of the bright mode | At the Bragg frequency | At its own frequency | Reference |
|---|---:|---:|---:|
| CC C, index 1 | 188 | 232 | 231.5 |
| CC C, index 3 | 1352 | 1349 | 1357 |
| ET D, index 1 | 194 | 267 | 259 |
| Fan slab, r/a = 0.1 | 1667 | 1668 | 1710 |
| Fan slab, r/a = 0.2 | 161 | 205 | 206 |

The reference is RCWA extrapolated in the number of orders, or Meep for the [Fan slab](../fan_2002).

- The excess grows with `mode.omega / reference.omega - 1`, without a common limit ([frequency.py](frequency.py)).
- Other guided waves, including TM, change the bright Q by at most 2.2% if each mode is solved at its own frequency.

## Distance to the surface

The bright pair of the Liang 2012 stack with circular holes, as an air surface moves away from the upper cladding.

| Cladding (nm) | infinite | 1400 | 1440 | 1480 | 1520 | 1560 |
|---|---:|---:|---:|---:|---:|---:|
| Q, RCWA | 523 | 336 | 528 | 1152 | 478 | 342 |
| Q, Caladan | 456 | 313 | 379 | 936 | 498 | 300 |

- The surface changes Q by a factor of 3.4 in RCWA and 3.1 in Caladan.
- Caladan's Q is too low at most thicknesses, by 1.1 times without the surface and at most 1.5 times with it.

## Group index

Caladan converts detuning into frequency with the group index. At low contrast, RCWA confirms this for the Liang stack and the Fan slab ([contrast.csv](contrast.csv)). For air holes in the slab, the shift of the bright pair is 28% too large.
