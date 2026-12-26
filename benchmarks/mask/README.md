# Unit cell read back from a GDSII mask

A double lattice and an asymmetric polygon, exported with `write_gds`, read back with the independent reader gdstk and solved again with the original stack.

```sh
pip install gdstk==1.0.3
python -m benchmarks.mask.run   # about two minutes, writes geometry.csv and modes.csv
```

Largest change of wavelength and power loss among the four modes, against the intended design:

| Database unit | Segments | Double lattice | | Polygon | |
|---:|---:|---:|---:|---:|---:|
| 1 nm | 64 | 60 pm | 1.73 cm⁻¹ | 22 pm | 1.96 cm⁻¹ |
| 0.5 nm | 64 | 52 pm | 1.72 cm⁻¹ | 29 pm | 0.99 cm⁻¹ |
| 0.1 nm | 64 | 1.4 pm | 0.05 cm⁻¹ | 0 | 0 |
| 0.001 nm | 16 | 0.9 pm | 0.05 cm⁻¹ | | |
| 0.001 nm | 32 | 0.1 pm | 0.005 cm⁻¹ | | |

Use a database unit of 0.1 nm. The band with the lowest loss stays the same in every case.

- Rounding matters more than the number of segments, because the polygons keep the area of the circle.
- The error does not fall steadily with the unit. From 1 to 0.5 nm that of the double lattice barely changes.
- Fill fraction does not reveal the error. At 1 nm that of the polygon changes by 0.005%, but the imaginary part of its (1, 0) harmonic changes by 6%.
- With cutoffs of 10 and 20 and the default, the changes at 1 and 0.5 nm vary by at most 4.4 pm and 0.24 cm⁻¹. The absolute values vary by up to 0.5 nm and 22 cm⁻¹.
- The check covers an infinite crystal. It leaves out cavity edges, etch bias, lithography and material variation.

[geometry.csv](geometry.csv) holds the fill fractions and harmonics, and [modes.csv](modes.csv) holds the modes.
