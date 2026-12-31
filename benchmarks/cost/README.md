# Solver cost

Median wall time and peak process memory for the [Liang 2012](../liang_2012/device.py) triangular holes, on one thread of an AMD Ryzen 5 PRO 6650H.

```sh
python -m benchmarks.cost.run > cost.csv   # Linux only
python -m benchmarks.cost.tolerance > tolerance.csv
```

| Step | Setting | Time (ms) | Memory (MiB) | Power loss (/m) |
|---|---|---:|---:|---:|
| Coupling | cutoff 5 | 106 | 95 | 3139 |
| | cutoff 10 | 428 | 123 | 4076 |
| | cutoff 15 | 956 | 164 | 4449 |
| One mode of a 70 µm cavity | 16 sections | 9 | 120 | 15156 |
| | 32 sections | 26 | 121 | 15071 |
| | 48 sections | 63 | 121 | 15055 |

- From cutoff 10 to 15 the loss changes by 9%.
- Use 32 sections for this cavity. Check with 48.
- `solve_coupling` stops at a relative residual of 1e-9. In [tolerance.csv](tolerance.csv), the lowest loss changes by less than one part per million for the three devices tested against a residual of 1e-13. At 1e-6 the change reaches 1%.
- Reuse the coupling matrix across cavity sizes.
- Four modes at 32 sections take 1228 ms, because the solver also searches for repeated eigenvalues.

The default call took 1314 ms before [#397](https://github.com/oakb1ack/caladan/pull/397), 717 ms before [#398](https://github.com/oakb1ack/caladan/pull/398) and 480 ms after it.

[cost.csv](cost.csv) holds these rows, from commit f722ab9. [main.csv](main.csv) holds commit a09ea18, which scatters light once, on an Intel Core Ultra 5 225F. Both use Python 3.14.4, NumPy 2.5.5 and SciPy 1.18.1.

## Report a slowdown

Run this single 32-section case on Linux at both the last fast commit and the suspect commit. Use the same idle machine and dependency versions. Activate the editable install for each checkout.

```sh
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
git rev-parse HEAD
grep -m1 'model name' /proc/cpuinfo
python -c 'import platform, numpy, scipy, caladan; print(platform.python_version(), numpy.__version__, scipy.__version__, caladan.__version__, caladan.__file__)'
python -m benchmarks.cost.run 10 16 32 1 1
```

Include both outputs and any changes to the thread settings. Check that the module path points to each checkout. After the six case fields, the row gives three times in ms after one warmup, peak process memory in MiB, overlap and power loss (/m). Compare median times. Memory includes coupling assembly, which the timer excludes.

Each run checks that the mode is resolved and its overlap with the 48-section reference exceeds 0.99. Compare power loss across revisions too. If it changes appreciably, check the fields before attributing the timing difference to a slowdown.
