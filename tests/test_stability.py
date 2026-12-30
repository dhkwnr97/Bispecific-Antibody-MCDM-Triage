import json
import os
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory

from triage import codv
from triage import stability as s
from triage.io import read


class EvidenceTests(unittest.TestCase):
    def setUp(self):
        self.early = read(s.DATA / "early.csv")
        self.late = read(s.DATA / "later.csv")

    def test_primary_and_controls(self):
        panels = s.select(self.early[::-1])
        primary = panels[s.PRIMARY]
        self.assertEqual(primary["selected"], ["Var27"])
        self.assertEqual(primary["counts"], {"pass": 1, "fail": 4, "unknown": 0})
        self.assertEqual(primary["unused"], 1)
        self.assertEqual(panels[s.MIXED]["selected"], ["Var22", "Var27"])
        self.assertEqual(panels["scFv"]["counts"]["unknown"], 5)
        self.assertEqual(
            sum(p["complete"] for k, p in panels.items() if k != s.PRIMARY), 66
        )
        with self.assertRaises(ValueError):
            s.select([dict(r, endpoint="80") for r in self.early])

    def test_outcomes(self):
        outcomes = s.outcomes(self.late)
        self.assertEqual(round(float(outcomes[40]["Var27"]), 3), 73.129)
        self.assertIsNone(outcomes[40]["Var61"])
        self.assertEqual(sum(y is not None for y in outcomes[40].values()), 67)
        for bad in [
            self.late[:-1],
            self.late[:-1] + self.late[:1],
            [dict(r, nonmonomer_40="101") for r in self.late],
        ]:
            with self.assertRaises(ValueError):
                s.outcomes(bad)
        with self.assertRaises(ValueError):
            s.select(self.early[1:] + self.early[1:2])

    def test_replay(self):
        with TemporaryDirectory() as t:
            s.replay(Path(t))
            for name in ["decisions.csv", "stability.csv", "manifest.json"]:
                self.assertEqual(
                    (Path(t) / name).read_text(), (s.DATA / name).read_text()
                )
        rows = read(s.DATA / "stability.csv")
        self.assertEqual(
            rows[0]["mean_40"], str(round(float(s.outcomes(self.late)[40]["Var27"]), 6))
        )
        self.assertEqual(next(r for r in rows if r["panel"] == "diAb")["mean_40"], "")

    @unittest.skipUnless(os.getenv("TRIAGE_PANEL_RAW"), "Optional workbook")
    def test_workbook(self):
        with TemporaryDirectory() as t:
            s.extract(Path(os.environ["TRIAGE_PANEL_RAW"]), Path(t))
            for name in ["early.csv", "later.csv"]:
                self.assertEqual(read(Path(t) / name), read(s.DATA / name))

    def test_supplement(self):
        a = json.loads((s.DATA / "codv.json").read_text())
        self.assertEqual(a["table1"]["page_rows"], [47, 50, 48])
        self.assertEqual(a["table1"]["joint_zero_kd"], 21)
        self.assertEqual(a["table1"]["positive_pairs"], 124)
        self.assertEqual(a["table1"]["high_yield_low_aggregate"], 0)
        self.assertEqual(a["table2"]["positive_pairs"], 3)
        self.assertEqual(a["table2"]["rows"], 15)
        self.assertEqual(a["table1"]["format_conflicts"], ["T1-04", "T1-05"])

    @unittest.skipUnless(os.getenv("TRIAGE_STEINMETZ"), "Optional DOCX")
    def test_image_calibration(self):
        with TemporaryDirectory() as t:
            codv.extract(Path(os.environ["TRIAGE_STEINMETZ"]), Path(t))
            self.assertEqual(
                (Path(t) / "codv.json").read_text(), (s.DATA / "codv.json").read_text()
            )
            a = read(Path(t) / "table1.csv")
            self.assertEqual(len(a), 145)
            self.assertEqual(a[-1]["aggregate"], "")
            self.assertEqual(a[-6]["format"], "Fab")
            self.assertEqual(a[0]["il4"], "2.8")
            self.assertEqual(read(Path(t) / "table2.csv")[0]["tnf_ic50"], "139")
