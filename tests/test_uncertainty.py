import json
import os
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from triage import uncertainty as u
from triage.io import ROOT, read


class Repeatability(unittest.TestCase):
    def test_recovery(self):
        pts = [
            (x, (2.5 + x) / (2.5 / 3 + x / 5) + e)
            for x in (0.01, 0.1, 1, 3, 10, 100)
            for e in (-0.02, 0, 0.02)
        ]
        a = u.fit(pts, 100, np.random.default_rng(37))
        self.assertAlmostEqual(a[0], 2.5, delta=0.03)
        self.assertGreater(np.std(a), 0)
        np.testing.assert_allclose(
            a[0], u.fit(pts + [(0, 3)], 100, np.random.default_rng(37))[0], atol=0.001
        )

    def test_invalid(self):
        for pts in (
            [(1, 1)] * 5,
            [(x, 1) for x in range(1, 9)],
            [(x, -x) for x in range(1, 9)],
            [(x, float("nan")) for x in range(1, 9)],
        ):
            with self.assertRaises(ValueError):
                u.fit(pts, 10, np.random.default_rng(37))

    @unittest.skipUnless(os.getenv("TRIAGE_RAW"), "full snapshot")
    def test_replay(self):
        raw = Path(os.environ["TRIAGE_RAW"])
        rows = read(raw / "assays.csv")
        with TemporaryDirectory() as d:
            report = u.run(raw, Path(d), rows, draws=2000)
            self.assertEqual(report["curves"], 42)
            expected = json.loads((ROOT / "docs/repeatability.json").read_text())
            self.assertEqual(report["within_half_unit"], 40)
            self.assertLess(report["max_abs_error_nM"], 0.068)
            for mode in ("absolute", "relative"):
                self.assertEqual(report[mode], expected[mode])
            self.assertEqual(rows, read(raw / "assays.csv"))
            for mode in ("absolute", "relative"):
                self.assertEqual(sum(report[mode]["sets"].values()), 2000)
                self.assertFalse(any("CHC-CLC-HER2" in k for k in report[mode]["sets"]))
