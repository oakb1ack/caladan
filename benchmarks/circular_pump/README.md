# Carrier diffusion around a round pump

This compares `solve_carriers` with the radial solution for a uniform disk of current in an unbounded plane. The disk has a radius of 20 µm and carriers recombine at a rate proportional to their density. The solution uses the Bessel functions I0 and K0, with density and flux continuous at the pump edge.

```sh
python -m benchmarks.circular_pump.run
python -m benchmarks circular_pump
```

Errors for a 240 µm box, from [results.csv](results.csv). Center and profile errors are relative to the density under a wide pump. The profile error is the largest within 60 µm of the center. The current error is relative to the ideal disk.

| Diffusion length (µm) | Cell (µm) | Pump map | Center | Profile | Injected current |
|---:|---:|---|---:|---:|---:|
| 5 | 1.98 | center | 0.0011 | 0.0428 | 1.7% |
| 5 | 1.98 | area | -0.0008 | 0.0023 | 0 |
| 5 | 0.50 | center | 0.0000 | 0.0047 | 0.03% |
| 5 | 0.50 | area | 0.0000 | 0.0004 | 0 |
| 20 | 1.98 | center | 0.0039 | 0.0065 | 1.7% |
| 20 | 1.98 | area | -0.0001 | 0.0002 | 0 |

The center map pumps each cell whose center lies in the disk. The area map scales the current by the covered fraction of the cell.

- Errors of the center map change sign as cells shrink, because the pumped area jumps with the number of cells. Use the area map for a round contact.
- With the area map and a diffusion length of 5 µm, the center error falls about fourfold each time the cell width halves. For 20 µm it levels off at 3e-6, where the sides of the box dominate. The profile error falls more slowly because the current jumps at the edge.
- Sides that carriers cannot pass raise the density. For a diffusion length of 20 µm and 1 µm cells, the center error is 0.028 in an 81 µm box and 0.0003 in a 161 µm box.
- Recombination over the whole box always equals the injected current, so it checks the pump map and not diffusion. `inside_error` compares recombination within the disk.
