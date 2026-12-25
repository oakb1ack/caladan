"""Capture reproducibility metadata for one benchmark selection."""

import hashlib
import json
import os
import platform
import subprocess
from pathlib import Path

import numpy as np
import scipy

import caladan

THREADS = (
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "OMP_NUM_THREADS",
    "BLIS_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
)


def revision(root):
    """Avoid reporting an unrelated parent checkout for an installed package."""
    if not (root / ".git").exists():
        return None
    try:
        return subprocess.check_output(
            ["git", "rev-parse", "HEAD"], cwd=root, text=True, stderr=subprocess.DEVNULL
        ).strip()
    except (OSError, subprocess.CalledProcessError):
        return None


def blas():
    try:
        info = np.show_config(mode="dicts")["Build Dependencies"]["blas"]
    except (TypeError, KeyError):
        return (
            {"libraries": np.__config__.get_info("blas_opt_info").get("libraries", [])}
            if hasattr(np.__config__, "get_info")
            else None
        )
    return {k: info.get(k) for k in ("name", "version", "openblas configuration")}


def write_manifest(path, directory, records):
    """Write a new JSON file. Preserve any existing file at the requested path."""
    data = {
        "caladan": caladan.__version__,
        "caladan_revision": revision(Path(caladan.__file__).resolve().parents[2]),
        "benchmark_revision": revision(directory.parent),
        "python": platform.python_version(),
        "numpy": np.__version__,
        "scipy": scipy.__version__,
        "blas": blas(),
        "threads": {key: os.getenv(key) for key in THREADS},
        "records": {
            record.path: hashlib.sha256(
                (directory / record.path).read_bytes()
            ).hexdigest()
            for record in records
        },
    }
    with path.open("x", encoding="utf-8") as output:
        json.dump(data, output, indent=2, sort_keys=True)
        output.write("\n")
