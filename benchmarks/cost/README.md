# Solver cost

Median wall time and peak process memory for the [Liang 2012](../liang_2012/device.py) triangular holes, on one thread of an AMD Ryzen 5 PRO 6650H.

```sh
python -m benchmarks.cost.run > cost.csv   # Linux only
```

| Step | Setting | Time (ms) | Memory (MiB) | Power loss (/m) |
|---|---|---:|---:|---:|
| Coupling | cutoff 5 | 136 | 98 | 3139 |
| | cutoff 10 | 613 | 131 | 4076 |
| | cutoff 15 | 1386 | 182 | 4449 |
| One mode of a 70 µm cavity | 16 sections | 9 | 128 | 15156 |
| | 32 sections | 26 | 128 | 15071 |
| | 48 sections | 62 | 128 | 15055 |

- Refine the cutoff first. From 10 to 15 the loss still changes by 9%.
- Use 32 sections for this cavity. Check with 48.
- Reuse the coupling matrix across cavity sizes.
- Four modes at 32 sections take 1238 ms, because the solver also searches for repeated eigenvalues.

[cost.csv](cost.csv) holds these rows, from commit fcee4d2. [main.csv](main.csv) holds commit a09ea18, which scatters light once, on an Intel Core Ultra 5 225F. Both use Python 3.14.4, NumPy 2.5.5 and SciPy 1.18.1.
