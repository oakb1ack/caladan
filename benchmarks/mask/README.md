# What changes on the mask?

Run from the repository root with the optional reader gdstk 1.0.3.

```sh
OPENBLAS_NUM_THREADS=1 python -m benchmarks.mask.run > benchmarks/mask/results.csv
```

The [records](results.csv) compare a double lattice and an asymmetric polygon on the same vertical stack. Unit zero denotes the intended design. For every other row, export nine cells and read the polygons back in metres. Require layer 1, datatype 0, one hole material, a centered 295 nm square lattice and identical complete motifs strictly inside each cell. This reader is specific to these exports. It cannot reconstruct a general process stack from arbitrary GDSII.

Rebuild the patterned film from the center cell. Compare fill fraction, the real and imaginary parts of the (1,0) permittivity harmonic, vacuum wavelength and power loss. Match each mask to the intended periodic modes by field overlap at the same cutoff. The band label belongs to the intended mode. Values around 10⁻¹² cm⁻¹ in dark modes are numerical noise.

## Rounding and polygon approximation

- For the polygon at 1 nm, the fill fraction changes by only −0.00000551 but the imaginary part of the harmonic changes from 0.08543 to 0.09079. At 0.1 nm the original vertices survive exactly.
- For the double lattice at cutoff 10 with 64 segments, the change in D's power loss is +1.67, −1.76 and −0.06 cm⁻¹ at 1, 0.5 and 0.1 nm. At 0.1 nm with 16, 32 and 64 segments the shifts are +0.23, +0.50 and −0.06 cm⁻¹. Rounding can change direction under refinement.
- For the same 1 nm double lattice, the shift is +1.62 cm⁻¹ at cutoff 5 and +1.67 cm⁻¹ at 10. The intended absolute loss changes by 12.01 cm⁻¹ between cutoffs. The difference between the two shifts is a sensitivity check, not an error bound.

These are changes in a simulated periodic cell. Finite edges, etch bias, lithography and measured material variation require separate checks.
