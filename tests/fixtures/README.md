# Results format v1

Run this from an editable checkout of 30e630f595e49b0d6dc656d1a834214cf08d1a8f to reproduce the inputs to [v1.npz](v1.npz). The archive used Python 3.13.18, NumPy 2.6.0 and SciPy 1.18.1.

```sh
python - <<'PY'
from examples.bragg import cal, guide, ref

bands = cal.solve_periodic(cal.solve_coupling(guide, cutoff=2), ref)
cal.save_results("v1.npz", {"bands": bands, "selected": bands[-1]}, structure=guide, settings={"cutoff": 2})
PY
```

The test checks the stored band D and its power loss. The bright pair is degenerate, so a new solve may choose different eigenvectors.

For a new format, keep this archive and add a separate fixture and test for the new version. If support for v1 ends, change its test to check the documented version error.
