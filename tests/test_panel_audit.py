import json
import os
import unittest
from pathlib import Path

from triage import panel, panel_audit
from triage.io import ROOT, read


class Transfer(unittest.TestCase):
    def test_snapshot_directories(self):
        from tempfile import TemporaryDirectory

        from triage.io import snapshot_path

        with TemporaryDirectory() as tmp:
            root = Path(tmp)
            old = "Madsen.et.al..2023.mAbs"
            new = "Madsen.et.al.2023.mAbs"
            path = old + "/Raw_data/a.xlsx"
            self.assertEqual(snapshot_path(root, "assays.csv"), root / "assays.csv")
            for folder in (old, new):
                (root / folder).mkdir()
                if folder == old:
                    self.assertEqual(snapshot_path(root, path), root / path)
            with self.assertRaises(ValueError):
                snapshot_path(root, path)

    def test_examples(self):
        folder = ROOT / "examples"
        args = json.loads((folder / "quality.json").read_text())
        r = panel.evaluate(read(folder / "quality.csv"), "custom", config=args)
        self.assertEqual(r["counts"], {"pass": 2, "fail": 1, "unknown": 1})
        self.assertEqual(r["complete"], 2)
        self.assertEqual(r["evaluable"], 3)
        self.assertEqual(r["selected"], ["A", "D"])
        rows = read(folder / "full.csv")
        for objective, expected in [
            ("absolute", {"Demo1", "Demo2"}),
            ("relative", {"Demo1", "Demo4"}),
        ]:
            self.assertEqual(
                set(panel.evaluate(rows, "full", objective)["selected"]), expected
            )

    def test_distinct_reference_types(self):
        self.assertEqual(panel_audit.benschop(), {"precursor": 5, "LY3090106": 7})

    @unittest.skipUnless(os.getenv("TRIAGE_PANEL_RAW"), "optional workbooks")
    def test_workbooks(self):
        checks = panel_audit.workbooks(Path(os.environ["TRIAGE_PANEL_RAW"]))
        self.assertEqual(checks["jain"]["complete"], 137)
        self.assertEqual(checks["condado"]["complete"], 66)
        self.assertEqual(checks["condado"]["biAb_total"], 8)
        self.assertEqual(checks["condado"]["monomer_40C_available"], 67)
