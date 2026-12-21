import unittest
from pathlib import Path
from tempfile import TemporaryDirectory

from tools.lint import project_errors, violations


class LintTests(unittest.TestCase):
    def test_project_rules(self):
        self.assertEqual(project_errors(), [])

    def test_only_comment_tokens_require_justification(self):
        with TemporaryDirectory() as directory:
            path = Path(directory) / "example.py"
            path.write_text(
                '"""# API documentation"""\n'
                "# Why: Preserve precision near cutoff.\n"
                "# Reference: Liang Eq. 12.\n"
                'label = "#1"  # assign label\n'
                "# TODO: fix later\n"
            )
            errors = list(violations(path))
            self.assertEqual(len(errors), 2)
            self.assertIn(":4:", errors[0])
            self.assertIn(":5:", errors[1])
