# Effect of the fixed Bragg frequency and of TM waves

Caladan computes the coupling at the Bragg frequency and leaves out guided TM waves. This study measures the effect of both on six cavities and one film sweep ([#364](https://github.com/oakb1ack/caladan/issues/364)).

```sh
export OPENBLAS_NUM_THREADS=1
python -m benchmarks.own_frequency.run finite      # two minutes on four cores
python -m benchmarks.own_frequency.run thickness   # seven minutes, needs grcwa
python -m benchmarks.own_frequency.run limit       # 15 minutes, needs grcwa
```

## Bragg frequency

At threshold, solving each mode at its own frequency changes the loss by at most 1.4%, the margin by at most 8% and the wavelength by at most 0.13 nm ([finite.csv](finite.csv)). It takes six to ten times as long. The solver therefore keeps the Bragg frequency.

- The effect on the radiative Q of a mode without gain is larger. See [excess loss of bright modes](../rcwa/README.md#excess-loss-of-bright-modes).
- No full-wave solver has checked these cavities.

## TM waves

Q of band C at Γ as the film thickness moves a TM mode through it, for triangles of 195 nm with index 3:

| Film (nm) | Caladan | With TM eliminated | RCWA | Caladan / RCWA |
|---:|---:|---:|---:|---:|
| 85 | 2254 | 3128 | 2918 | 0.77 |
| 105 | 1758 | 1,390,000 | 3870 | 0.45 |
| 125 | 1543 | 1818 | 1942 | 0.79 |
| 155 | 1541 | 1647 | 1694 | 0.91 |

- **The surface loss of band C is up to 2.2 times too high.** Solving at its own frequency does not change this.
- Folding the TM waves into the four-wave matrix fails near the crossing, where the TM mode acts as a fifth wave.

[thickness.csv](thickness.csv) holds every band and model.

## When Caladan warns

`solve_coupling` warns if the distance between a TM mode and a band edge is below six times their coupling. Nine other stacks tested this limit against RCWA ([limit.csv](limit.csv)):

| Bands | Number | Q wrong by more than 10% | Largest error |
|---|---:|---:|---|
| Flagged | 16 | 8 | 2.6 times too low |
| Not flagged | 20 | 9 | 24% too low |

**No warning does not mean that the loss is right.** Three bands that are not flagged are 21 to 24% off, partly because of the fixed Bragg frequency. RCWA has not converged for some weak modes.
