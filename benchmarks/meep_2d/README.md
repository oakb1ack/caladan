# Edge loss against Meep in 2D

Edge loss of finite square crystals of circular holes, from `solve_finite` and from [Meep](https://meep.readthedocs.io). In two dimensions no light leaves through a surface. The filling fraction is 0.16, and the holes differ from the host by Δε.

```sh
export OPENBLAS_NUM_THREADS=1
python -m benchmarks.meep_2d.simulate signals   # Meep, about 45 minutes on four cores
python -m benchmarks.meep_2d.compare signals    # about one minute
```

![Power of mode A in Meep and in the four-wave model](figure.svg)

| Δε | Periods | αL of A, Caladan | Meep | αL of B, Caladan | Meep | αL of C and D, Caladan | Meep |
|---:|---:|---:|---:|---:|---:|---:|---:|
| −5 | 30 | 0.599 | 0.612 | 0.836 | 0.938 | 0.599 | 0.714 |
| −5 | 50 | 0.287 | 0.296 | 0.438 | 0.460 | 0.287 | 0.351 |
| −5 | 70 | 0.163 | 0.169 | 0.262 | 0.242 | 0.163 | 0.202 |
| −2.5 | 30 | 1.496 | 1.505 | 1.689 | 1.727 | 1.496 | 1.627 |
| −2.5 | 50 | 0.946 | 0.960 | 1.113 | 1.151 | 0.946 | 1.037 |
| −2.5 | 70 | 0.646 | 0.657 | 0.786 | 0.802 | 0.646 | 0.714 |

The edge loss of mode A is 0.6 to 3.5% too low, and its envelope overlaps with Meep by at least 0.96. The columns for C and D show the member of the pair with the envelope of A. [results.csv](results.csv) holds the other member, the detunings and the overlaps.

- The edge loss of C and D is 8 to 19% too low. Half the contrast halves the error at every size, so it comes from the coupled-wave approximation.
- Mode B lies among modes that vary fast across the cavity. Its loss in Meep is uncertain by 0.03 at 70 periods.
- The fast modes of `solve_finite` crowd at one detuning, but those in Meep do not. The term q²/2β that the finite solver leaves out accounts for the spacing ([dispersion.csv](dispersion.csv)).
- Caladan uses the exact band edges here. With Fourier coefficients instead, αL changes by at most 5%.
- The 2D matrix includes the field along G in the four Bragg orders, which Caladan leaves out. Without it, the detuning of C and D falls by a fifth at Δε = −5.
