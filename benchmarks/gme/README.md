# Bands, decay and a bound state near Γ against Legume

The [Fan slab](../fan_2002/README.md) at r/a = 0.1, compared with the guided-mode expansion of [Legume](https://legume.readthedocs.io/).

```sh
python -m pip install legume-gme==1.0.3
OPENBLAS_NUM_THREADS=1 python -m benchmarks.gme.run > benchmarks/gme/results.csv
OPENBLAS_NUM_THREADS=1 python -m benchmarks.gme.bic
```

| Bright pair at Γ | Refinement | Frequency (2πc/a) | Q |
|---|---|---:|---:|
| Caladan | cutoff 15 | 0.354078 | 1704 |
| [Meep](../fan_2002/results.csv) | 40 pixels per period | 0.353904 | 1710 |
| Legume | gmax 9.1, five branches | 0.354201 | 1800 |
| Legume | gmax 7.1, seven branches | 0.354138 | 1784 |

At gmax 9.1 and all recorded wavevectors, frequencies differ by at most 0.000138 and the squared overlap of the four waves is at least 0.9999 ([results.csv](results.csv)). Legume has not converged in Q, and its last refinements do not close the 4 to 5% gap to Meep.

## Bound state at Γ

Mode A cannot radiate at Γ, because it is even under a half turn and both outgoing polarizations are odd. Its polarization axis turns once around Γ. A second, off-center hole breaks the symmetry ([contours.csv](contours.csv)).

| Slab | Decay at Γ (2πc/a) | Winding at radius 0.001 | At 0.003 to 0.012 |
|---|---:|---:|---:|
| Symmetric | 0 | +1 | +1 |
| Second hole | 2.47 × 10⁻⁷ | 0 | +1 |

- Winding alone does not establish a bound state. The larger contours still wind once after the state starts to radiate.
- Up to a radius of 0.012 · 2π/a, the decay agrees with the finest Legume run within 3% ([bic.csv](bic.csv)). Legume itself changes by up to 14% between gmax 5.1 and 7.1.
- Legume gives the same winding for the symmetric slab. The slab with the second hole is checked in Caladan only.
- From cutoff 10 to 15, the decay at Γ with the second hole rises from 2.15 to 2.47 × 10⁻⁷.
