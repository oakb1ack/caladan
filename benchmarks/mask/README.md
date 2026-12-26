# What changes on the mask?

Export a double lattice and an asymmetric polygon with `write_gds`, read the polygons back with the independent reader gdstk 1.0.3, and solve the unit cell again with the original stack.

```sh
pip install gdstk==1.0.3
python -m benchmarks.mask.run   # about two minutes, writes geometry.csv and modes.csv
```

Largest change of the four modes against the intended design, at the default cutoff:

| Database unit | Segments | Double lattice | | Polygon | |
|---:|---:|---:|---:|---:|---:|
| 1 nm | 64 | 60 pm | 1.73 cm⁻¹ | 22 pm | 1.96 cm⁻¹ |
| 0.5 nm | 64 | 52 pm | 1.72 cm⁻¹ | 29 pm | 0.99 cm⁻¹ |
| 0.1 nm | 64 | 1.4 pm | 0.05 cm⁻¹ | 0 | 0 |
| 0.001 nm | 16 | 0.9 pm | 0.05 cm⁻¹ | | |
| 0.001 nm | 32 | 0.1 pm | 0.005 cm⁻¹ | | |

- **Rounding matters more than the number of segments.** Even 16 segments change less than a 0.5 nm grid, because the polygons keep the area of the circle. The polygon's vertices lie on the 0.1 nm grid.
- **A finer grid is not always better.** From 1 to 0.5 nm the double lattice changes by about as much, with the opposite sign, and band B of the polygon shifts further.
- **Fill fraction alone misses this.** At 1 nm that of the polygon changes by 0.005%, but the imaginary part of its (1, 0) harmonic by 6%.
- **The lowest-loss band stays the same** in every case. Bands A and C of the double lattice stay dark.
- **Numerical uncertainty:** between cutoffs of 10, 20 and the default, the changes at 1 and 0.5 nm move by at most 4.4 pm and 0.24 cm⁻¹. The absolute values move more, by up to 0.5 nm and 22 cm⁻¹, so only the changes are meaningful here.

[geometry.csv](geometry.csv) holds the fill fraction and complex permittivity harmonics, [modes.csv](modes.csv) the wavelength and power loss. Unit 0 is the intended design. Modes are matched to it by field overlap and keep its labels.

The reader accepts only a centered 3 × 3 array of these square cells, with one hole material on layer 1/0, and rejects anything else. The check covers an infinite periodic crystal. It leaves out cavity edges, etch bias, lithography and material variation, which can be larger in a fabricated device.
