# Yoshida et al. (2023): coupling design of a 3 mm, 50 W PCSEL

[Yoshida et al.](https://doi.org/10.1038/s41586-023-06059-8) describe their devices by R, I and μ in cm⁻¹: 24, 14 and 44 for the continuous-wave device, and 15, 25 and 38 for the pulsed one. [Inoue et al.](https://doi.org/10.1038/s41467-022-30910-7) derive the loss and margin from these numbers (Eqs. 17 and 18).

```sh
python -m benchmarks.yoshida_2023.run   # about a minute
```

| 3 mm square cavity | Continuous-wave | Pulsed |
|---|---:|---:|
| Loss of band A at Γ (cm⁻¹) | 3.44 | 14.69 |
| Lowest loss of the other bands (cm⁻¹) | 78.1 | 67.8 |
| Loss of the lasing mode, Caladan / Eq. 17 (cm⁻¹) | 4.81 / 4.39 | 16.25 / 15.48 |
| Margin, Caladan / Eq. 18 (cm⁻¹) | 1.70 / 2.88 | 1.49 / 3.75 |
| Width of the beam at 1/e², Caladan / measured | 0.036° / 0.05° | 0.033° / 0.045° |

A double lattice of an ellipse and a circle reaches both sets of coefficients. The hole separation sets R, the size balance sets I and the cladding above the mirror sets μ.

- The margin is 40 to 60% below Eq. 18, which holds only for envelopes that vary along the line y = x. Across that line the loss of band A rises half as fast or less. The ratio stays near 0.6 up to 24 mm ([sizes.csv](sizes.csv)).
- R, I and μ do not fix the design. The papers do not state κ1D − κ2D₋ and κ2D₊, which decide how much the other bands lose.
- The papers do not state the lattice constant, layers, indices or hole sizes either. [run.py](run.py) lists the assumed values.
- The papers scatter light once. With repeated scattering, the same holes give band A a loss of 49 cm⁻¹ and a margin of 0.24 cm⁻¹ ([devices.csv](devices.csv)).
- The measured beams are above threshold and from a round device. The calculation is for a square cavity at threshold.

[margin.csv](margin.csv) maps the margin against R, I and μ.
