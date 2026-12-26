# Check a design with Meep and S4

One command finds the same bright mode of a periodic design in Caladan, Meep and S4, and compares frequency and radiative Q.

```sh
python -m benchmarks.crosscheck.run fan --output out        # new calculation
python -m benchmarks.crosscheck.run design.npz --output out --band C
python -m benchmarks.crosscheck.run --replay benchmarks/crosscheck/fan   # no solver
```

The design is `fan`, `triangle` or a file of `save_results`. It needs a square lattice, one patterned layer, both claddings and no absorption. If the solvers live in other environments, name them with `--meep-python` and `--s4-python`. Caladan must be installed there too. Set the refinements with `--resolutions` and `--orders`, and see `--help` for the rest. S4 is [phoebe-p/S4](https://github.com/phoebe-p/S4), not the package on PyPI. Commit `9569f5e` was used.

| Verdict | Meaning |
|---|---|
| agrees, disagrees | The solver found the mode, and its remaining error cannot reverse the result |
| unresolved | No resonance, a bad fit, or not converged well enough to tell |
| different mode | The resonance has another field |
| missing, failed | The solver is not installed, or it stopped with the error shown |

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

- **The [Fan slab](../fan_2002) disagreement is known.** Caladan solves at the fixed Bragg frequency, which is far from the mode at such large air holes ([#364](https://github.com/oakb1ack/caladan/issues/364)).
- **S4 converges slowly at the corners of the triangle.** From 50 to 400 orders its Q falls from 523 to 496, 479 and 467, towards Meep. It neither confirms nor contradicts Caladan yet.

## Method

- Light polarized as the mode emits drives the crystal at Γ. S4 records the field in the middle of the patterned film over frequency, Meep over time after a pulse.
- Both store the same six channels ([fit.py](fit.py)). Poles f are fitted to them, with Q = f/(2|Im f|) as in [quality.py](../quality.py).
- The overlap is the share of the four first-order waves that lies in Caladan's mode, or in the span of a degenerate pair. Below 0.5 it counts as another mode.
- The remaining error is the last change times r/(1 − r), where r is the ratio of the last two changes, and one to three times the last change. This is an estimate for refinements by equal factors and not a bound.

Each folder holds the design, the raw data, the settings and the versions in `report.json`. A replay fits the raw data again and keeps Caladan's recorded values.
