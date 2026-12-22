# Liu and Fan (2012): slab transmission

V. Liu and S. Fan,
[S4: A free electromagnetic solver for layered periodic structures](https://web.stanford.edu/group/fan/publication/Liu_ComputerPhysicsCommunications_183_2233_2012.pdf),
*Comput. Phys. Commun.* **183**, 2233. Figs. 7 and 8 show the transmission of an
air-clad square-lattice slab (ε = 12, thickness 0.5a) with circular air holes
of radius 0.2a at normal incidence. It is the r/a = 0.2 slab of the
[Fan and Joannopoulos comparison](../fan_2002/README.md).

![S4 spectrum and Fig. 7 window](figure.svg)

**Result.** S4 has all three unity-transmission peaks. The paper's script
settings, polarization decomposition, do **not** reproduce the first peak of
Figs. 7 and 8: it lands 0.0053 high with 100 requested orders. S4's closed-form
formulation reproduces the "Closed" markers of Fig. 8 within 0.00005.

## Run it

```sh
python -m benchmarks.liu_2012.run --output out
```

This reuses the recorded S4 rows, recomputes Caladan, reads the recorded Meep
row and writes the CSVs, plus `figure.svg` if matplotlib is installed. Add
`--s4` to rerun S4 in an environment with S4 (the Python extension), Caladan,
SciPy and matplotlib. S4 is not a Caladan dependency. `--processes` sets the
pool size; set `OMP_NUM_THREADS=1` and `OPENBLAS_NUM_THREADS=1`. Expect about an
hour on a 10-core desktop.

The recorded run used [phoebe-p/S4](https://github.com/phoebe-p/S4) at commit
`9569f5e`, built from source. The `S4` package on PyPI is unrelated.

The recorded files were assembled from an interrupted run: peak and fit rows
come from its log, at the printed precision, and the last peak (closed form,
400 orders), the spectrum and the window were computed afterwards with the same
functions. `--s4` has not completed end to end in one process.

## Files

| File | Contents |
|---|---|
| [spectrum](spectrum.csv) | T and R, a/λ from 0.25 to 0.60 in steps of 0.001, 100 orders |
| [window](window.csv) | T for both formulations, 0.50 to 0.55 in steps of 0.00005 |
| [peaks](peaks.csv) | Refined peaks, actual basis counts, shifts and sampling error |
| [resonance](resonance.csv) | Fits of the lowest bright resonance, with Caladan and Meep |
| [Fig. 7](fig7.csv), [Fig. 8](fig8.csv) | Readings from the PDF's vector paths |

max |1−R−T| over the spectrum is below 1e-9. The test tolerance is 1e-8.

## Peaks

Frequencies are a/λ. "Basis" is the number of Fourier orders S4 actually used.
Shift is S4 minus the Fig. 8 marker.

| Formulation | Basis | Peak 1 | Peak 2 | Peak 3 |
|---|---:|---:|---:|---:|
| Polarization decomposition | 97 | 0.511171 (+0.00525) | 0.526280 (+0.00011) | 0.543497 (+0.00072) |
| | 197 | 0.509333 (+0.00350) | 0.526053 (+0.00013) | 0.542828 (+0.00035) |
| | 293 | 0.508557 (+0.00274) | 0.526068 (+0.00010) | 0.542645 (+0.00026) |
| | 385 | 0.508361 (+0.00256) | 0.526071 (+0.00010) | 0.542583 (+0.00025) |
| Closed form | 97 | 0.505737 (+0.00000) | 0.524149 (+0.00003) | 0.541725 (−0.00002) |
| | 197 | 0.505740 (+0.00000) | 0.524690 (−0.00002) | 0.541824 (−0.00002) |
| | 293 | 0.505747 (+0.00000) | 0.524945 (+0.00004) | 0.541904 (+0.00001) |
| | 385 | 0.505752 (+0.00000) | 0.525145 (+0.00005) | 0.541975 (−0.00002) |

- **Digitization.** The readings' uncertainty is 0.0000015 for peak 1, 0.00003
  for peak 2 and 0.00002 for peak 3. The tolerance, fixed before comparing, was
  0.0001. The closed form meets it everywhere. Polarization decomposition
  misses it for peaks 1 and 3, and for peak 2 up to 197 orders.
- **Frequency sampling.** On the 0.001 grid the highest sample is within 0.0007
  of the refined peak. It can exceed half a step because the lines are
  asymmetric.
- **Fourier truncation.** From 97 to 385 orders, polarization decomposition
  moves peak 1 by −0.0028. The closed form moves peak 2 by +0.0010, and it is
  still moving at 385.

### Peak 1

With polarization decomposition and 97 orders, T at 0.5059 is 0.365, not 1. The
same happens with the authors' original
[S4](https://github.com/victorliu/S4) (commit `7fd00a2`) running the paper's
Fig. 4 script unchanged. Changing S4's discretization resolution from 8 to 64,
or using its normal or Jones vector bases, does not remove the difference. The
2011 release could be compiled but crashed, so whether the figures came from an
earlier behavior of the code is untested.

The paper's two figures agree with each other. The Fig. 7 maxima, 0.50592,
0.52618 and 0.54277, match the 100-order polarization-decomposition markers of
Fig. 8 within 0.00002. The recorded S4 run with the same settings matches Fig. 7
only near peak 2, and is 0.0053 high at peak 1 and 0.0007 high at peak 3. The
closed form is closer at peak 1, 0.0002 low, but is 0.0020 and 0.0010 low at
peaks 2 and 3.

## Lowest bright resonance

The fit is the lossless Fano line T = (x + q)²/((1 + q²)(x² + 1)), with
x = (f − f₀)/γ, q linear in f and Q = f₀/(2γ), over 0.374 to 0.389.

| Solver | Setting | Pole f₀ | Q | Transmission maximum |
|---|---|---:|---:|---:|
| S4 | 97 orders | 0.38205 | 202.1 | 0.38120 |
| S4 | 385 orders | 0.38178 | 204.6 | 0.38094 |
| Meep | 40 pixels per a | 0.38128 | 206.1 | |
| Caladan | D = 15 | 0.38043 | 59.8 | |

The maximum sits 0.0008 below the pole because the line is asymmetric. S4's Q is
4% below the paper's approximate 213, within the 10% tolerance. Caladan's
frequency is 0.0014 below S4's, but its Q is 3.4 times too low. The four-wave
model keeps only the first-order waves and treats the holes perturbatively,
which is not adequate for radiative loss at this index contrast. Caladan has no
driven transmission solver, so it is compared only at this resonance.
