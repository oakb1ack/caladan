# Caladan and Legume near Γ

See also [the protected bound state at Γ](bic.md) for polarization winding and symmetry breaking.

The [Fan slab](../fan_2002/README.md) has permittivity 12, thickness 0.5a, radius 0.1a and air on both sides. This comparison uses the fundamental TE guide in Caladan, repeated scattering at cutoff 15 and the even in-plane electric field sector of the symmetric slab in [Legume](https://legume.readthedocs.io/).

```sh
python -m pip install legume-gme==1.0.3
OPENBLAS_NUM_THREADS=1 python -m benchmarks.gme.run > benchmarks/gme/results.csv
```

[Recorded data](results.csv) used Python 3.12, NumPy 2.5.5 and SciPy 1.18.1. The wavevector components are in 2π/a. Frequencies and power decay rates are in 2πc/a. Divide frequency by decay rate for radiative Q. Legume reports the magnitude of the imaginary frequency, so the power decay rate is twice that value. At Γ, A and B are dark by half-turn symmetry. Both decay rates vanish in Caladan and are below 10⁻²⁸ for the five-mode expansion at gmax 7.1.

## Matching

At the slab midplane, project Legume's electric field onto Ey at (±1,0) and Ex at (0,±1) in Rx, Sx, Ry, Sy order. Maximize summed squared overlap of normalized complex vectors. For this slab the upper two modes at Γ form a degenerate bright pair. Compare their mean frequency and decay and report the squared cosine of the largest principal angle between the subspaces. Overlaps describe just the four harmonics.

At gmax 9.1 with five guided branches the minimum squared overlap is 0.9999. The largest absolute frequency difference is 0.000138. Along the diagonal the two solvers reverse the frequency order of the bright branches. The labels in the table follow Caladan's frequency order at each point.

## Refinement

Legume takes the first entries of [0, 3, 4, 7, 8, 11, 12], alternating even-order TE and odd-order TM guided branches where each exists. At Γ the bright pair gives:

| Solver | Refinement | Frequency | Q |
|---|---|---:|---:|
| Caladan | cutoff 15 | 0.354078 | 1704 |
| [Meep 1.36.0](../fan_2002/results.csv) | 40 pixels per period | 0.353904 | 1710 |
| Legume | gmax 7.1, five branches | 0.354175 | 1803 |
| Legume | gmax 9.1, five branches | 0.354201 | 1800 |
| Legume | gmax 7.1, seven branches | 0.354138 | 1784 |

Holding five branches fixed and raising gmax from 3.1 to 5.1, 7.1 and 9.1 changes Q from 2601 to 1899, 1803 and 1800. Holding gmax at 7.1 and including one, three, five and seven branches gives 2694, 1879, 1803 and 1784. The last basis change is larger than the last reciprocal-cutoff change. Neither resolves the remaining 4–5% gap from the recorded Meep result. The data do not establish a converged reference away from Γ.
