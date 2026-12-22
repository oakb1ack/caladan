"""Run the public examples and README quick start as users do."""

import re
import subprocess
import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
EXAMPLES = ROOT / "examples"


def run_python(source, *args):
    return subprocess.run(
        [sys.executable, str(source), *args],
        cwd=ROOT,
        check=True,
        capture_output=True,
        text=True,
        timeout=30,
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
            timeout=30,
        )
        match = re.search(r"threshold loss ([\d.]+) /cm", result.stdout)
        self.assertIsNotNone(match, result.stdout)
        self.assertAlmostEqual(float(match.group(1)), 47.5, delta=0.1)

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

    def test_far_field_plot_is_optional(self):
        try:
            import matplotlib  # noqa: F401
        except ImportError:
            result = run_python(EXAMPLES / "far_field.py", "unused.png")
            self.assertIn("matplotlib is not installed", result.stdout)


if __name__ == "__main__":
    unittest.main()
