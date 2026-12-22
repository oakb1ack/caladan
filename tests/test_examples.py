"""Run the public examples and README quick start as users do."""

import math
import re
import subprocess
import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
EXAMPLES = ROOT / "examples"


def run_python(source, *args, timeout=120):
    return subprocess.run(
        [sys.executable, str(source), *args],
        cwd=ROOT,
        check=True,
        capture_output=True,
        text=True,
        timeout=timeout,
    )


class ExampleTests(unittest.TestCase):
    def test_readme_quick_start(self):
        readme = (ROOT / "README.md").read_text(encoding="utf-8")
        code = readme.split("```python", 1)[1].split("```", 1)[0]
        result = subprocess.run(
            [sys.executable, "-c", code],
            cwd=ROOT,
            check=True,
            capture_output=True,
            text=True,
            timeout=120,
        )
        match = re.search(r"threshold (?:power )?loss ([\d.]+) /cm", result.stdout)
        self.assertIsNotNone(match, result.stdout)
        threshold_loss = float(match.group(1))
        self.assertTrue(math.isfinite(threshold_loss), result.stdout)
        self.assertGreater(threshold_loss, 0.0, result.stdout)

    def test_every_example_script(self):
        scripts = sorted(EXAMPLES.glob("*.py"))
        self.assertTrue(scripts, "No example scripts were found")
        outputs = {script.name: run_python(script).stdout for script in scripts}
        self.assertIn("bragg.py", outputs)
        self.assertIn("far_field.py", outputs)
        self.assertIn("circular_hole.py", outputs)

        far_field = outputs["far_field.py"]
        circular = re.search(
            r"circular:.*?on-axis intensity / peak ([\d.]+)", far_field, re.S
        )
        triangular = re.search(
            r"triangular:.*?on-axis intensity / peak ([\d.]+)", far_field, re.S
        )
        self.assertIsNotNone(circular, far_field)
        self.assertIsNotNone(triangular, far_field)
        self.assertLessEqual(float(circular.group(1)), 0.01)
        self.assertGreaterEqual(float(triangular.group(1)), 0.90)

    def test_far_field_plot_is_saved_when_matplotlib_is_available(self):
        try:
            import matplotlib  # noqa: F401
        except ImportError:
            self.skipTest("Matplotlib is not installed")

        import tempfile

        with tempfile.TemporaryDirectory() as directory:
            image = Path(directory) / "far-field.png"
            run_python(EXAMPLES / "far_field.py", str(image))
            self.assertTrue(image.is_file())
            self.assertGreater(image.stat().st_size, 0)

    def test_far_field_plot_is_optional_without_matplotlib(self):
        script = EXAMPLES / "far_field.py"
        blocker = (
            "import builtins, runpy, sys\n"
            "original_import = builtins.__import__\n"
            "def blocked_import(name, *args, **kwargs):\n"
            "    if name == 'matplotlib' or name.startswith('matplotlib.'):\n"
            "        raise ImportError('blocked for optional-dependency test')\n"
            "    return original_import(name, *args, **kwargs)\n"
            "builtins.__import__ = blocked_import\n"
            f"sys.argv = [{str(script)!r}, 'unused.png']\n"
            f"runpy.run_path({str(script)!r}, run_name='__main__')\n"
        )
        result = subprocess.run(
            [sys.executable, "-c", blocker],
            cwd=ROOT,
            check=True,
            capture_output=True,
            text=True,
            timeout=30,
        )
        self.assertIn("matplotlib is not installed; skipping plot.", result.stdout)


if __name__ == "__main__":
    unittest.main()
