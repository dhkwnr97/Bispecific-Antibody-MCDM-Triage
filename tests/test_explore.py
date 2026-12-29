import os
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory

from triage import decision, explore
from triage.io import read


class Explorer(unittest.TestCase):
    def test_agreement(self):
        panel = decision.demo()
        data = explore.scenarios(panel)
        self.assertEqual(len(data), 810)
        for key, record in data.items():
            mode, cap, sec, ce, yld, w = key.split("/")
            ref = decision.evaluate(
                panel,
                mode,
                float(cap),
                int(sec),
                int(ce),
                int(yld),
                explore.PREFS[int(w)],
            )
            self.assertEqual(record[0], ref["selected"])
            self.assertEqual(record[1], ref["eligible"])

    def test_exclusive(self):
        with TemporaryDirectory() as t:
            f = Path(t) / "demo.html"
            explore.build(f)
            self.assertIn("Synthetic", f.read_text(encoding="utf8"))
            with self.assertRaises(FileExistsError):
                explore.build(f)
            source = Path(t) / "assays.csv"
            source.write_text("bad")
            with self.assertRaises(ValueError):
                explore.build(Path(t) / "other.html", source)

    @unittest.skipUnless(os.getenv("TRIAGE_RAW"), "full snapshot")
    def test_reversal(self):
        data = explore.scenarios(read(Path(os.environ["TRIAGE_RAW"]) / "assays.csv"))
        self.assertEqual(data["absolute/4/2/95/40/0"][0], ["CHC-HER2"])
        self.assertEqual(data["absolute/5/1/95/40/0"][0], ["NHC-HER2"])
        self.assertEqual(data["absolute/4/1/95/40/0"][0], [])
