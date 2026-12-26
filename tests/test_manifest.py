import hashlib
import json
import os
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from benchmarks.__main__ import HERE, main
from benchmarks.manifest import revision


class ManifestTests(unittest.TestCase):
    def test_selection_and_environment(self):
        name = "liang_2011/results.csv"
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder) / "run.json"
            with patch.dict(
                os.environ,
                OPENBLAS_NUM_THREADS="1",
                UNRELATED_VARIABLE="excluded-value",
            ):
                self.assertEqual(main([name, "--manifest", str(path)]), 0)
            content = path.read_text()
            data = json.loads(content)
            self.assertNotIn("excluded-value", content)
            self.assertEqual(data["threads"]["OPENBLAS_NUM_THREADS"], "1")
            self.assertEqual(
                data["records"],
                {name: hashlib.sha256((HERE / name).read_bytes()).hexdigest()},
            )
            self.assertIn("blas", data)
            self.assertIsNone(revision(Path(folder)))
            with self.assertRaises(SystemExit):
                main([name, "--manifest", str(path)])
            self.assertEqual(path.read_text(), content)

    def test_checkout(self):
        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder)
            (root / ".git").touch()
            with patch("subprocess.check_output", return_value="abc123\n"):
                self.assertEqual(revision(root), "abc123")
            with patch("subprocess.check_output", side_effect=FileNotFoundError):
                self.assertIsNone(revision(root))
