# A bound state in the radiation continuum at Γ

The lowest of the four resonances of the [Fan slab](README.md) is even under a half turn, while both outgoing plane polarizations are odd. It cannot radiate at Γ, although light can propagate outside. This benchmark follows that branch around Γ and compares its decay and polarization with [Legume](README.md).

```sh
OPENBLAS_NUM_THREADS=1 python -m benchmarks.gme.bic   # Legume 1.0.3
```

For q = ka/(2π) and f = ωa/(2πc), every sample satisfies |q| < f < 1 − |q|. This excludes guided states below the light line and leaves only the zeroth order open.

The outgoing field is E(q) = `terms.waves` @ v(q) for the tracked amplitudes v. Only the propagation detunings vary with q, so this holds near Γ. The winding is the phase of |Ex|² − |Ey|² + 2i Re(Ex* Ey) summed around a counterclockwise circle, divided by 4π.

## Results

[Contours](contours.csv) use cutoffs 10 and 15 and 32 and 64 angles. All give the same windings.

| Slab | Decay at Γ, cutoff 10 and 15 | Winding at radius 0.001 | At 0.003 to 0.012 |
|---|---:|---:|---:|
| Symmetric | 0 | +1 | +1 |
| With a second hole that breaks the half turn | 2.15 and 2.47 × 10⁻⁷ | 0 | +1 |

The larger contours still wind once after the state starts to radiate, so winding alone cannot establish a bound state.

[Legume samples](bic.csv) cover one octant of the symmetric slab. Its decay at Γ is below 10⁻²⁹. |TM/TE| stays below 1, so the field follows the tangent of the circle and winds once too. The table gives the largest differences, with gmax 7.1, seven guided branches and Caladan cutoff 15 in the last two columns.

| Radius | Legume, gmax 5.1 → 7.1 | Legume, five → seven branches | Caladan decay error | Legume TM/TE |
|---|---:|---:|---:|---:|
| 0.001 | 2.34% | 1.38% | 1.04% | 0.003 |
| 0.003 | 7.79% | 1.40% | 1.10% | 0.025 |
| 0.006 | 14.37% | 1.42% | 2.91% | 0.088 |
| 0.012 | 6.64% | 1.35% | 2.04% | 0.237 |

## Limits

- Legume's own cutoff sensitivity exceeds the difference from Caladan, so the decay is not established to a percent.
- Ten samples at gmax 3.1 have no Legume mode with a squared overlap above 0.9 and are left blank.
- The slab with the second hole is checked in Caladan only.
- Structure between samples, higher diffraction orders and finite beams are not tested.
