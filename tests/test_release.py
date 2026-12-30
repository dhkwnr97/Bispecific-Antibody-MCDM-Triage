import json
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory

from triage import pipeline


class Release(unittest.TestCase):
    def test_demo(self):
        with TemporaryDirectory() as tmp:
            out = Path(tmp) / "result"
            m = pipeline.run(out)
            self.assertEqual(m["source"], "synthetic")
            self.assertFalse(m["decision"]["legacy_checked"])
            self.assertEqual(
                m["replay"]["selected"], m["decision"]["absolute"]["selected"]
            )
            self.assertIn("Synthetic", (out / "report.html").read_text(encoding="utf8"))
            self.assertTrue((out / "COMPLETE.json").exists())
            self.assertEqual(
                json.loads((out / "metrics.json").read_text())["version"], "0.12.0"
            )
            with self.assertRaises(FileExistsError):
                pipeline.run(out)

    def test_protected_roots(self):
        with TemporaryDirectory() as tmp:
            p = Path(tmp)
            with self.assertRaises(ValueError):
                pipeline.run(p / "data/out", p / "data", p / "shared")
            with self.assertRaises(ValueError):
                pipeline.run(p / "shared/out", p / "data", p / "shared")
            with self.assertRaises(ValueError):
                pipeline.run(p / "out", None, p / "shared")
            self.assertFalse((p / "shared").exists())
