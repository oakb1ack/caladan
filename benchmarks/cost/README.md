# Solver cost

Median wall time and peak process memory for the [Liang 2012](../liang_2012/device.py) triangular holes, on one thread of an Intel Core Ultra 5 225F.

```sh
python -m benchmarks.cost.run > cost.csv   # Linux only
```

| Step | Setting | Time (ms) | Memory (MiB) | Power loss (/m) |
|---|---|---:|---:|---:|
| Coupling | cutoff 5 | 253 | 100 | 3139 |
| | cutoff 10 | 780 | 135 | 4076 |
| | cutoff 15 | 1839 | 193 | 4449 |
| One mode of a 70 µm cavity | 16 sections | 6 | 133 | 15156 |
| | 32 sections | 22 | 133 | 15071 |
| | 48 sections | 50 | 133 | 15055 |

- Refine the cutoff first. From 10 to 15 the loss still changes by 9%.
- Use 32 sections for this cavity and check with 48.
- Reuse the coupling matrix across cavity sizes.
- Four modes at 32 sections take 1122 ms, because the solver also searches for repeated eigenvalues.

[pr189.csv](pr189.csv) holds these rows, from commit e24e1c1. [main.csv](main.csv) holds commit a09ea18, which scatters light once. Both use Python 3.14.4, NumPy 2.5.5 and SciPy 1.18.1.
