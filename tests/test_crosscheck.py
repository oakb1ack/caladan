import contextlib
import io
import json
import tempfile
import unittest
import warnings
from pathlib import Path
from unittest import mock

import numpy as np

import caladan as cal
from benchmarks.crosscheck import run
from benchmarks.crosscheck.fit import fit_ringdown, fit_scan, match, project, waves

HERE = Path(run.__file__).parent
LIMITS = 0.001, 0.05


def rows(frequencies, qs, **changes):
    result = [
        {"setting": i, "misfit": 1e-6, "overlap": 1.0, "frequency": f, "q": q}
        for i, (f, q) in enumerate(zip(frequencies, qs, strict=True))
    ]
    result[-1] |= changes
    return result


class FitTests(unittest.TestCase):
    poles = np.array([0.38 - 9e-4j, 0.3815 - 1e-4j])
    fields = np.array([[1, 0.2j, 2, 1j, 0.5, 0.1], [0.1, 1, -1, 0.3, 2j, 1]])

    def test_scan_separates_close_poles(self):
        f = np.linspace(0.376, 0.384, 21)
        data = (1 / (f[:, None] - self.poles)) @ self.fields + 40 + 100 * f[:, None]
        poles, amplitudes, misfit = fit_scan(f, data)
        order = np.argsort(poles.real)
        np.testing.assert_allclose(poles[order], self.poles, atol=1e-9)
        ratio = amplitudes[order] / self.fields[:, :1]
        np.testing.assert_allclose(
            ratio / ratio[:, :1] * self.fields[:, :1], self.fields, atol=1e-5
        )
        self.assertLess(misfit, 1e-9)

    def test_ringdown_has_the_same_sign_convention(self):
        time = 0.5 * np.arange(400)
        phases = np.exp(-2j * np.pi * time[:, None] * self.poles)
        poles, amplitudes, misfit = fit_ringdown(time, (phases @ self.fields).real)
        order = np.argsort(poles.real)
        np.testing.assert_allclose(poles[order], self.poles, atol=1e-9)
        np.testing.assert_allclose(amplitudes[order], self.fields / 2, atol=1e-5)
        self.assertLess(misfit, 1e-6)

    def test_channels_of_travelling_waves(self):
        x = np.arange(16) / 16
        right = np.exp(2j * np.pi * x) * np.ones((16, 1))
        down = np.exp(-2j * np.pi * x)[:, None] * np.ones(16)
        found = waves(project(3 * down, 2 * right, x, x))
        np.testing.assert_allclose(found, [2, 0, 0, 3], atol=1e-12)

    def test_match_prefers_the_field_over_the_nearest_frequency(self):
        channels = np.array([[0, 0, 1, 0, 0, 0], [0, 0, 0, 0, 1, 0]], complex)
        expected = np.array([[0], [0], [1], [1]]) / np.sqrt(2)
        pole, overlap = match(self.poles, channels, expected, 0.38, 0.01)
        self.assertEqual(pole, self.poles[1])
        self.assertAlmostEqual(overlap, 1)
        self.assertIsNone(match(self.poles, channels, expected, 0.3, 0.01))


class VerdictTests(unittest.TestCase):
    def verdict(self, found, frequency=0.38, q=200.0):
        return run.judge(found, {"frequency": frequency, "q": q}, LIMITS)[0]

    def test_verdicts(self):
        steady = rows([0.3802, 0.3801, 0.3801], [203, 201, 201])
        self.assertEqual(self.verdict(steady), "agrees")
        self.assertEqual(self.verdict(steady, q=160), "disagrees")
        self.assertEqual(self.verdict(steady, frequency=0.383), "disagrees")
        bad = rows([0.38, 0.38], [200, 200], misfit=0.1)
        self.assertEqual(self.verdict(bad), "unresolved")
        other = rows([0.38, 0.38], [200, 200], overlap=0.1)
        self.assertEqual(self.verdict(other), "different mode")
        self.assertEqual(self.verdict([{"setting": 1, "misfit": 0}]), "unresolved")
        self.assertEqual(self.verdict(rows([0.38], [200])), "unresolved")

    def test_slow_convergence_is_not_a_disagreement(self):
        # Why: These Q head for 160 although the last one is 14% above it.
        slow = rows([0.38, 0.38, 0.38], [251, 213, 187])
        self.assertEqual(self.verdict(slow, q=160), "unresolved")

    def test_remaining_error(self):
        self.assertAlmostEqual(run.remaining([8, 4, 2]), 2)
        self.assertAlmostEqual(run.remaining([9, 3, 1]), 2)
        self.assertAlmostEqual(run.remaining([1, 2, 3]), 3)
        self.assertAlmostEqual(run.remaining([1, 3, 2]), 1)


class CommandTests(unittest.TestCase):
    def call(self, *args):
        output = io.StringIO()
        with (
            mock.patch("sys.argv", ["run", *map(str, args)]),
            contextlib.redirect_stdout(output),
            warnings.catch_warnings(),
        ):
            warnings.simplefilter("ignore")
            run.main()
        return output.getvalue()

    def test_replay_fits_the_raw_data_without_a_solver(self):
        verdicts = {
            "fan": ("meep: disagrees", "s4: disagrees"),
            "triangle": ("meep: agrees", "s4: unresolved"),
        }
        with (
            mock.patch.object(run, "launch", side_effect=AssertionError),
            mock.patch.object(run, "target", side_effect=AssertionError),
        ):
            for name, lines in verdicts.items():
                text = self.call("--replay", HERE / name)
                self.assertIn("No solver runs", text)
                self.assertNotIn("New calculation", text)
                for line in lines:
                    self.assertIn(line, text)

    def test_recorded_fan_slab_matches_the_older_benchmarks(self):
        report = json.loads((HERE / "fan" / "report.json").read_text())
        for name in ("meep", "s4"):
            last = run.fits(name, report, HERE / "fan")[-1]
            self.assertAlmostEqual(last["q"], 206, delta=6)

    def test_another_field_is_a_different_mode(self):
        report = json.loads((HERE / "triangle" / "report.json").read_text())
        wanted = report["target"]
        # Why: Exchanging x and y gives the field of the crystal turned by 90 degrees.
        for key in ("waves_real", "waves_imag"):
            wanted[key] = wanted[key][2:] + wanted[key][:2]
        found = run.fits("s4", report, HERE / "triangle")
        self.assertEqual(run.judge(found, wanted, LIMITS)[0], "different mode")

    def test_missing_solver_and_fresh_folder(self):
        with tempfile.TemporaryDirectory() as folder:
            output = Path(folder) / "out"
            args = "triangle", "--output", output, "--solvers", "s4"
            text = self.call(*args)
            if "s4: missing" not in text:
                self.skipTest("S4 is installed")
            self.assertIn("New calculation", text)
            self.assertIn("No module named 'S4'", text)
            with self.assertRaises(FileExistsError):
                self.call(*args)

    def test_unsupported_designs(self):
        air, host = cal.Material("air", 1), cal.Material("host", 3)
        film = cal.Layer(host, 1e-7, pattern=cal.Circle(1e-7, air))
        square = cal.Lattice.square(1e-6)
        lossy = cal.Layer(cal.Material("lossy", 3 + 0.01j), 1e-7)
        for structure in (
            cal.Structure(cal.Lattice.triangular(1e-6), [film], lower=air, upper=air),
            cal.Structure(square, [film, film], lower=air, upper=air),
            cal.Structure(square, [film, lossy], lower=air, upper=air),
            cal.Structure(square, [film], lower=air),
        ):
            with self.assertRaises(ValueError):
                run.check(structure)

    def test_target_emits_along_a_mirror_axis(self):
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            found = run.target(run.design("triangle"))
            recorded = json.loads((HERE / "triangle" / "report.json").read_text())
            with self.assertRaises(ValueError):
                run.target(run.design("fan"), "A")
        self.assertEqual(found["band"], recorded["target"]["band"])
        np.testing.assert_allclose(np.abs(found["polarization"]), [0, 1], atol=1e-6)


if __name__ == "__main__":
    unittest.main()
