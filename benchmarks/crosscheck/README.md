# Check a design with Meep and S4

One command finds the same bright mode of a periodic design in Caladan, Meep and S4, and compares its frequency and radiative Q.

```sh
python -m benchmarks.crosscheck.run fan --output out        # new calculation
python -m benchmarks.crosscheck.run design.npz --output out --band C
python -m benchmarks.crosscheck.run --replay benchmarks/crosscheck/fan   # no solver
```

The design is `fan`, `triangle` or a file from `save_results`. It needs a square lattice, one patterned layer, both claddings and no absorption. Name other environments with `--meep-python` and `--s4-python`, and install Caladan in each. Use [phoebe-p/S4](https://github.com/phoebe-p/S4) at commit `9569f5e`, not the package on PyPI. `--help` lists the other options.

| Verdict | Meaning |
|---|---|
| agrees, disagrees | The remaining error of the solver cannot reverse the result |
| unresolved | No resonance, a bad fit or too little convergence |
| different mode | The resonance has another field |
| missing, failed | The solver is not installed or stopped with an error |

## Recorded results

| Design | Solver | ωa/2πc | Q | Verdict on Caladan |
|---|---|---:|---:|---|
| Slab with circles, r/a = 0.2 | Caladan | 0.38370 | 161 | |
| | Meep, 32 pixels | 0.38117 | 211 | disagrees |
| | S4, 200 orders | 0.38118 | 209 | disagrees |
| Slab with triangles of index 2 | Caladan | 0.36546 | 434 | |
| | Meep, 32 pixels | 0.36558 | 447 | agrees |
| | S4, 400 orders | 0.36468 | 467 | unresolved |

The tolerances are 0.001 in ωa/2πc and 5% in Q.

- Caladan disagrees for the [Fan slab](../fan_2002) because it solves at the Bragg frequency, which is far from the mode at such large air holes ([#364](https://github.com/oakb1ack/caladan/issues/364)).
- S4 converges slowly for the triangle. From 50 to 400 orders its Q falls from 523 to 467, toward Meep.
- The remaining error is an estimate from the last refinements, not a bound.

`report.json` in each folder holds the settings and versions. [fit.py](fit.py) describes the method.
