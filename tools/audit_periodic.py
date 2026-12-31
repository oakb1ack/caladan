"""Run python tools/audit_periodic.py > audit.csv in an editable installation.

Each row changes one expression in a temporary copy of periodic.py. The baseline
must pass. A failed assertion catches a mutation. A survivor passed this file
alone. For example, test_tracking.py separately checks the parity sign. A stale
or ambiguous edit, import error or broken test run is invalid. Each child gets
30 seconds. Inspect invalid and timed out runs before interpreting the audit.
"""

import csv
import os
import shutil
import subprocess
import sys
import tempfile
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
TEST = "test_periodic.py"
MUTATIONS = (
    ("-value.imag", "value.imag"),
    ("2 * self.amplitude_loss", "self.amplitude_loss"),
    ("reference.omega + c", "reference.omega - c"),
    ("return float(np.vdot", "return -float(np.vdot"),
)


def trial(folder, source, before, after, timeout=30):
    if before and source.count(before) != 1:
        return "invalid"
    module = folder / "caladan" / "periodic.py"
    module.write_text(source.replace(before, after, 1), encoding="utf-8")
    try:
        # Why: Same-size edits in quick succession can reuse stale bytecode.
        result = subprocess.run(
            [sys.executable, "-B", "-m", "unittest", "discover", "-p", TEST],
            cwd=folder,
            env=os.environ | {"PYTHONPATH": str(folder), "OPENBLAS_NUM_THREADS": "1"},
            capture_output=True,
            text=True,
            timeout=timeout,
        )
    except subprocess.TimeoutExpired:
        return "timeout"
    if result.returncode == 0 and "Ran 0 tests" not in result.stderr:
        return "survived" if before else "passed"
    if (
        before
        and "FAILED (failures=" in result.stderr
        and "errors=" not in result.stderr
    ):
        return "caught"
    print(result.stderr, file=sys.stderr)
    return "invalid"


def main():
    writer = csv.writer(sys.stdout)
    writer.writerow(["module", "before", "after", "tests", "seconds", "outcome"])
    with tempfile.TemporaryDirectory() as directory:
        folder = Path(directory)
        shutil.copytree(
            ROOT / "src/caladan",
            folder / "caladan",
            ignore=shutil.ignore_patterns("__pycache__"),
        )
        for name in (TEST, "stacks.py"):
            shutil.copy(ROOT / "tests" / name, folder)
        source = (folder / "caladan/periodic.py").read_text(encoding="utf-8")
        for before, after in (("", ""), *MUTATIONS):
            start = time.perf_counter()
            outcome = trial(folder, source, before, after)
            elapsed = time.perf_counter() - start
            writer.writerow(
                ["periodic.py", before, after, TEST, f"{elapsed:.3f}", outcome]
            )
            if not before and outcome != "passed":
                return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
