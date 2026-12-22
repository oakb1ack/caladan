# Fan and Joannopoulos (2002): slab resonances

S. Fan and J. D. Joannopoulos,
[Analysis of guided resonances in photonic crystal slabs](https://web.stanford.edu/group/fan/publication/Fan_PRB_65_235112_2002.pdf),
*Phys. Rev. B* **65**, 235112. Fig. 4 follows the Γ-point resonances of an
air-clad square-lattice slab (ε = 12, thickness 0.5a) with circular air
holes. This comparison covers its lowest group, the four folded TE modes,
with Caladan and an independent Meep FDTD calculation.

![Figure readings, Meep and Caladan](figure.svg)

**Result.** Both solvers reproduce the ordering, two singlets and one doublet,
and the two gaps. Neither reproduces the figure's absolute frequencies. The
figure is about 1–2% high, including against the analytic uniform slab.
Caladan's radiative Q is up to 3.4 times too low.

## Run it

```sh
python -m benchmarks.fan_2002.run --output out
```

This recomputes Caladan, reuses the recorded Meep rows and writes
`results.csv`, plus `figure.svg` if matplotlib is installed. To rerun the
FDTD too, use an environment with Meep, Caladan and matplotlib and add
`--meep`. Meep is not a Caladan dependency.

```sh
micromamba create -n caladan-meep -c conda-forge "pymeep=*=nompi_*" matplotlib-base pip
micromamba run -n caladan-meep python -m pip install .
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 \
  micromamba run -n caladan-meep python -m benchmarks.fan_2002.run --meep --output benchmarks/fan_2002
```

The recorded run used Meep 1.36.0, SciPy 1.18.1 and four processes, and took
about two minutes on a 10-core desktop. The `version` column records solver
versions. `frequency` is ωa/(2πc) = a/λ and `radius` is r/a. `setting` is
pixels per a for Meep and the harmonic cutoff D for Caladan.

## Method

- **Figure.** The plot in the PDF is a 1-bit image. The
  [readings](digitized.csv) keep the pixel coordinates. The axis
  calibration is f = 0.3 + (496.8 − y)/1788. Lines are about three pixels wide,
  giving ±0.0017. The two singlets are not resolved for r/a ≤ 0.1.
- **Meep.** One unit cell, periodic in x and y, with 1.5a of air and 1.5a of
  PML above and below. The z-mirror selects TE-like modes. x and y mirrors
  select the two doublet partners (−1, +1) and (+1, −1) and the singlet class
  (−1, −1). Opposite signs of two sources related by the diagonal mirror
  separate the singlets. These are symmetry-adapted sources, so the dark
  modes are excited. Harminv reads a 200 a/c ring-down.
- **Tracking.** `singlet −` and `singlet +` are the odd and even classes under
  the x ↔ y mirror, in both solvers. The `overlap` column compares the midplane
  Ex, Ey field with the previous radius. The smallest value is 0.977.
- **Caladan.** `solve_coupling` and `solve_periodic` with quadrature order 16.
  Singlets are the two eigenvectors with the smallest radiative coupling,
  classified by the sign of Rx/Ry. Q = β₀/(2α).

## Tolerances

Fixed before any simulation, in units of ωa/(2πc): figure reading 0.0017,
solver against figure 0.004, change between the two finest Meep resolutions
0.001, and uniform limit against analytic slab dispersion 0.001. The planned
assertions that Meep would match the figure within 0.004, and that every
Caladan branch would miss by more than 0.004 at r/a = 0.2, both failed. The
tolerances are unchanged and the tests now record what was observed.

## Frequencies

Meep at 40 pixels per a, Caladan at D = 15.

| r/a | Branch | Figure | Meep | Caladan | Meep − figure | Caladan − figure | Caladan − Meep |
|---:|---|---:|---:|---:|---:|---:|---:|
| 0.00 | singlet − | 0.3441 | 0.3404 | 0.3406 | -0.0037 | -0.0035 | +0.0002 |
| 0.00 | singlet + | 0.3441 | 0.3404 | 0.3406 | -0.0037 | -0.0035 | +0.0002 |
| 0.00 | doublet | 0.3441 | 0.3404 | 0.3406 | -0.0037 | -0.0035 | +0.0002 |
| 0.05 | singlet − | 0.3441 | 0.3404 | 0.3404 | -0.0037 | -0.0037 | -0.0001 |
| 0.05 | singlet + | 0.3441 | 0.3405 | 0.3404 | -0.0036 | -0.0037 | -0.0001 |
| 0.05 | doublet | 0.3491 | 0.3442 | 0.3442 | -0.0049 | -0.0049 | -0.0000 |
| 0.10 | singlet − | 0.3455 | 0.3412 | 0.3403 | -0.0043 | -0.0052 | -0.0008 |
| 0.10 | singlet + | 0.3455 | 0.3420 | 0.3409 | -0.0035 | -0.0046 | -0.0011 |
| 0.10 | doublet | 0.3580 | 0.3539 | 0.3537 | -0.0041 | -0.0043 | -0.0002 |
| 0.15 | singlet − | 0.3488 | 0.3439 | 0.3417 | -0.0049 | -0.0071 | -0.0022 |
| 0.15 | singlet + | 0.3530 | 0.3473 | 0.3450 | -0.0057 | -0.0080 | -0.0023 |
| 0.15 | doublet | 0.3720 | 0.3667 | 0.3662 | -0.0053 | -0.0058 | -0.0005 |
| 0.20 | singlet − | 0.3555 | 0.3497 | 0.3444 | -0.0058 | -0.0111 | -0.0053 |
| 0.20 | singlet + | 0.3673 | 0.3596 | 0.3569 | -0.0077 | -0.0104 | -0.0026 |
| 0.20 | doublet | 0.3880 | 0.3813 | 0.3804 | -0.0067 | -0.0076 | -0.0008 |

## Gaps

The lower gap is between the singlets. The upper gap is from the upper singlet
to the doublet.

| r/a | Gap | Figure | Meep | Caladan | Meep − figure | Caladan − figure | Caladan − Meep |
|---:|---|---:|---:|---:|---:|---:|---:|
| 0.00 | lower | 0.0000 | 0.0000 | 0.0000 | +0.0000 | +0.0000 | +0.0000 |
| 0.00 | upper | 0.0000 | 0.0000 | 0.0000 | +0.0000 | +0.0000 | +0.0000 |
| 0.05 | lower | 0.0000 | 0.0001 | 0.0000 | +0.0001 | +0.0000 | -0.0001 |
| 0.05 | upper | 0.0050 | 0.0037 | 0.0039 | -0.0013 | -0.0011 | +0.0001 |
| 0.10 | lower | 0.0000 | 0.0008 | 0.0005 | +0.0008 | +0.0005 | -0.0003 |
| 0.10 | upper | 0.0125 | 0.0119 | 0.0128 | -0.0006 | +0.0003 | +0.0009 |
| 0.15 | lower | 0.0042 | 0.0034 | 0.0033 | -0.0008 | -0.0009 | -0.0001 |
| 0.15 | upper | 0.0190 | 0.0193 | 0.0212 | +0.0003 | +0.0022 | +0.0018 |
| 0.20 | lower | 0.0118 | 0.0099 | 0.0126 | -0.0019 | +0.0008 | +0.0027 |
| 0.20 | upper | 0.0207 | 0.0217 | 0.0235 | +0.0010 | +0.0028 | +0.0018 |

The doublet splitting is at most 2.1e-06 in either solver at every setting.
The two partners are solved in orientations that the square grid and lattice
make equivalent, so this checks the implementation rather than independently
measuring degeneracy.

## Refinement

| Solver | Step | Largest frequency change |
|---|---|---:|
| Meep | resolution 20 → 30 | 0.00095 |
| Meep | resolution 30 → 40 | 0.00065 |
| Caladan | cutoff 5 → 10 | 0.00086 |
| Caladan | cutoff 10 → 15 | 0.00030 |

| Solver | Setting | Lower gap at 0.2 | Upper gap at 0.2 |
|---|---:|---:|---:|
| Meep | 20 | 0.01087 | 0.02024 |
| Meep | 30 | 0.01015 | 0.02145 |
| Meep | 40 | 0.00991 | 0.02172 |
| Caladan | 5 | 0.01167 | 0.02320 |
| Caladan | 10 | 0.01233 | 0.02344 |
| Caladan | 15 | 0.01256 | 0.02351 |

Meep meets the 0.001 criterion. Its changes shrink slowly, so read the fourth
decimal as uncertain. Caladan's cutoff changes are far smaller than its
disagreement with Meep at large radius, which is therefore a model error.

## Why the figure is high

At r = 0 the exact TE slab mode is 0.34058. Caladan gives 0.34058, Meep
0.34040 and the figure reads 0.3441. The other two groups in Fig. 4 also sit
above analytic slab modes on the same axis: TM at |G| = 2π/a reads 0.4073
against 0.3973, and TE at |G| = 2√2π/a reads 0.4587 against 0.4549. The paper
computes band diagrams with a plane-wave expansion and does not give its
resolution. That is a likely cause, but it has not been tested. The paper's
text quotes 0.35 for the lowest singlet at r = 0.2a, and Meep gives 0.3497.

## Where four waves break down

- **Frequency.** Caladan stays within 0.004 of Meep through r/a = 0.15. At
  0.2 the lower singlet is 0.0053 low. The doublet stays within 0.001.
- **Radiative Q breaks down much earlier.** Caladan is low by a factor that
  grows with radius, reaching more than three at r/a = 0.2. The paper's
  FDTD value there is 213. The radiation Green function neglects reflections
  at the slab faces, which are strong for ε = 12 in air. This is the likely
  cause.

| r/a | Meep Q | Caladan Q |
|---:|---:|---:|
| 0.05 | 20390 | 13080 |
| 0.10 | 1710 | 844 |
| 0.15 | 469 | 176 |
| 0.20 | 206 | 60 |

The frequency conversion ω = ω₀ + cδ/n_eff also ignores waveguide dispersion,
which is strong in this slab. These errors have not been separated, so the good
doublet agreement may partly be cancellation.
