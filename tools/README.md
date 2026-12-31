# Branch coverage

From the repository root with the editable environment active, run

```sh
python -m pip install coverage==7.18.1
bash tools/coverage.sh test_materials.py test_storage.py
```

Open `htmlcov/index.html`. Omit the filenames for the full suite. The weekly Branch coverage workflow publishes that report as an artifact.

The parent runner imports no solver code, so it can warn that it collected no data. The combined report should show executed branches in both `materials.py` and `storage.py`. The two-file example leaves the unknown value error in the storage decoder untested. Select the highlighted condition to see which path is missing.
