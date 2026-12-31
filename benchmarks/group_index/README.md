# Group index of a dispersive slab

This compares `solve_dispersive_bragg` with the TE phase condition of a three-layer guide with a different cladding on each side. Each permittivity follows a smooth one-pole law in [run.py](run.py). The core is 600 nm thick and the lattice period is 295 nm. The reference shares no code with Caladan. It differentiates the phase condition by hand and checks the result with central differences.

```sh
python -m benchmarks.group_index.run
python -m benchmarks group_index
```

Values at the Bragg wavelength, from [results.csv](results.csv). In the frozen case the indices keep their values at that wavelength.

| Mode | Wavelength (nm) | Phase index | Group index, dispersive | Group index, frozen |
|---|---:|---:|---:|---:|
| TE 0 | 1024.178 | 3.471790 | 4.027425 | 3.548451 |
| TE 1 | 988.793 | 3.351840 | 4.054683 | 3.567991 |

- Caladan agrees with the reference within 1e-14 in phase index, 1e-10 in dispersive group index and 1e-14 in frozen group index.
- The remaining 6e-11 has the size of rounding errors in the small wavelength step that Caladan uses for material dispersion. Truncation at that step would give about 4e-12.
- The central differences approach the reference as the square of the step. A step of 1e-4 in relative frequency leaves an error below 1e-8.
- The laws are illustrative and lossless. The guide has no holes and only TE modes are compared.
