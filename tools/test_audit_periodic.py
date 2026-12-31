import io
import tempfile
import unittest
from contextlib import redirect_stderr
from pathlib import Path

from tools.audit_periodic import TEST, trial


class AuditTests(unittest.TestCase):
    def test_trial_outcomes(self):
        with tempfile.TemporaryDirectory() as directory:
            folder = Path(directory)
            package = folder / "caladan"
            package.mkdir()
            (package / "__init__.py").touch()
            (folder / TEST).write_text(
                "import unittest\n"
                "from caladan.periodic import loss\n"
                "class Example(unittest.TestCase):\n"
                "    def test_loss(self):\n"
                "        self.assertEqual(loss, 2)\n"
            )
            source = "loss = 2"
            self.assertEqual(trial(folder, source, "", ""), "passed")
            self.assertEqual(trial(folder, source, "2", "3"), "caught")
            self.assertEqual(trial(folder, source, "2", "1+1"), "survived")
            self.assertEqual(trial(folder, source, "absent", "3"), "invalid")
            with redirect_stderr(io.StringIO()):
                self.assertEqual(trial(folder, source, "2", "("), "invalid")
            slow = "import time\ntime.sleep(10)\nloss = 2"
            self.assertEqual(trial(folder, source, source, slow, timeout=1), "timeout")
