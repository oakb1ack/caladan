# A bound state in the radiation continuum at Γ

Run from the repository root with the [Legume setup](README.md). The recorded run used Python 3.13.18 and Legume 1.0.3.

```sh
OPENBLAS_NUM_THREADS=1 python -m benchmarks.gme.bic
```

The [Fan slab](README.md) is lossless, mirror symmetric through its midplane and invariant under a half turn about z. At Γ the lowest of the four resonances has amplitudes proportional to (−1, 1, 1, −1). A half turn swaps the counterpropagating waves and reverses their electric fields, leaving this mode even. Both outgoing plane polarizations are odd. Their overlap with the mode must vanish.

For q = ka/(2π) and f = ωa/(2πc), require |q| < f < 1 − |q| in air. The first inequality excludes ordinary guided states and grazing incidence. The second keeps every nonzero order closed by the triangle inequality. Thus zero outgoing amplitude on both faces leaves no channel for energy loss even though light can propagate outside.

## From four waves to a winding

Follow branch A by field overlap from Γ along +x, then around a counterclockwise circle and back to its first point. For each unit input wave j, scattering into order zero gives a complex column Wⱼ = (Ex, Ey) just above the stack. Linearity gives the emitted Jones vector E(q) = Σⱼ Wⱼ vⱼ(q) for tracked amplitudes v in Rx, Sx, Ry, Sy order. These columns are `terms.waves`. The lower face uses `terms.lower_waves` and gives the same field by midplane symmetry here. Only the four propagation detunings vary with q. The guide, scattering matrices and outgoing basis stay at normal incidence. Treat 0.012 as a stress test beyond the usual near-Γ range of about 0.01.

The power decay in units of 2πc/a is a v†(U + D)v / (2π n_g), since the two flux matrices give power attenuation per metre and the group velocity is c/n_g. Keep signed roundoff at Γ in the tables.

The major axis angle ψ satisfies 2ψ = arg Z with Z = |Ex|² − |Ey|² + 2i Re(Ex* Ey), where * denotes conjugation. Each product cancels the arbitrary common phase at that point. Sum principal arguments of Z_next Z* around the closed ring and divide by 4π. A circular or dark sample has no axis. Reversing the contour reverses the sign. The [tests](../../tests/test_bic.py) also change phase independently at every sample.

## Breaking the protection

[Contours](contours.csv) give extrema over each circle. At both cutoffs and both 32 and 64 angles, the symmetric mode winds +1. At cutoff 15 the decay grows from about 5.0 × 10⁻⁸ at radius 0.001 to 4.5–4.8 × 10⁻⁷ at 0.003, consistent with a field linear in q near the zero.

Add a second air hole of radius 0.03a at (0.24a, 0.13a). This breaks the half turn while keeping the midplane mirror. The Γ decay rises to 2.15 and 2.47 × 10⁻⁷ at cutoffs 10 and 15 respectively. Its magnitude is still cutoff sensitive. Winding drops to zero at radius 0.001 but stays +1 on the larger contours. A winding alone cannot establish a bound state. In particular an ellipse axis can be singular at nonzero intensity.

## Independent guided-mode expansion

[Legume samples](bic.csv) cover Γ and nine angles from 0 to π/4 per radius. Reflections and quarter turns fill the circle for the unperturbed slab. Use the [midplane projection](README.md#matching) to select the largest squared overlap with the tracked vector. Leave decay and polarization blank for overlaps below 0.9. This excludes ten points at gmax 3.1 and none at finer settings. The polarization ratio is undefined at Γ, where the largest Legume power decay is below 10⁻²⁹.

Legume resolves the upper outgoing wave into TE (tangent to the circle) and TM (in the incidence plane). If |TM/TE| < 1, the radial electric component is smaller than the tangential one even before its projection factor cos θ. The major axis then stays within 45° of the tangent, so it winds once with the tangent if this inequality holds continuously. This tests the winding independently of the relative phase convention. The samples support that inference but cannot rule out structure between them.

Each entry below is the maximum over the sampled octant. Percentages are absolute differences divided by the finer Legume decay in that comparison. The last two columns use gmax 7.1 with seven guided branches and Caladan cutoff 15.

| Radius | gmax 5.1 → 7.1, five branches | Five → seven branches at 7.1 | Caladan decay error | Legume absolute TM/TE |
|---|---:|---:|---:|---:|
| 0.001 | 2.34% | 1.38% | 1.04% | 0.003 |
| 0.003 | 7.79% | 1.40% | 1.10% | 0.025 |
| 0.006 | 14.37% | 1.42% | 2.91% | 0.088 |
| 0.012 | 6.64% | 1.35% | 2.04% | 0.237 |

The largest decay discrepancy occurs at 0.006, where reciprocal cutoff sensitivity is larger still. These calculations identify the protected zero and winding but cannot establish percent-level accuracy for the decay or a sharp breakdown radius. They do not validate the perturbed slab independently, higher diffraction orders, or finite beams.
