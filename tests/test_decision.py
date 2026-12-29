import unittest
from pathlib import Path
from tempfile import TemporaryDirectory

from triage import decision as d
from triage import replay as r
from triage.io import read


class Decision(unittest.TestCase):
    def test_gates(self):
        panel = d.demo()
        a = d.evaluate(panel)
        self.assertEqual(set(a["selected"]), {"NHC-HER2", "CHC-HER2"})
        self.assertEqual(len(d.evaluate(panel, cap=4)["selected"]), 1)
        self.assertEqual(
            set(d.evaluate(panel, mode="relative")["selected"]),
            {"NHC-PDL1", "CHC-PDL1"},
        )
        self.assertFalse(d.evaluate(panel[:4])["selected"])
        self.assertFalse(d.evaluate(panel, mode="relative", cap=0.1)["selected"])
        self.assertEqual(a, d.evaluate(panel[::-1]))
        self.assertEqual(len(a["details"]), 10)
        self.assertLessEqual(len(d.evaluate(panel, cap=100)["selected"]), 2)

    def test_missing_is_not_zero(self):
        panel = d.demo()
        for row in panel:
            if row["id"] == "NHC-HER2":
                row["her_alone_nM"] = ""
        self.assertNotIn("NHC-HER2", d.evaluate(panel)["selected"])
        with self.assertRaises(ValueError):
            d.evaluate(panel + panel[:1])
        for v in ("NaN", "-1", "inf", "0"):
            with self.assertRaises(ValueError):
                d.evaluate([{**panel[0], "pd_alone_nM": v}])

    def test_pareto(self):
        self.assertTrue(d.dominates([1, 2], [1, 1]))
        self.assertFalse(d.dominates([1, 2], [1, 2]))
        self.assertFalse(d.dominates([0, 2], [1, 1]))
        with self.assertRaises(ValueError):
            d.evaluate(d.demo(), weights=[1, -1, 1, 0])

    def test_frozen_grid(self):
        import os

        if not os.getenv("TRIAGE_RAW"):
            self.skipTest("full snapshot")
        panel = read(Path(os.environ["TRIAGE_RAW"]) / "assays.csv")
        with TemporaryDirectory() as tmp:
            obj = d.analyze(panel, Path(tmp), frozen=True)
            self.assertEqual(obj["legacy_checked"], 87)
            self.assertEqual(obj["grid"], 162)
            self.assertEqual(obj["both"], [])
            self.assertEqual(obj["absolute"]["eligible"], ["CHC-HER2", "NHC-HER2"])


class Replay(unittest.TestCase):
    def test_replay(self):
        with TemporaryDirectory() as t:
            root = Path(t)
            r.prepare(root, d.demo())
            first = r.advance(root)
            self.assertEqual(first["active"], 4)
            self.assertFalse(first["selected"])
            self.assertEqual(r.ingest(root, 1), first)
            summary = r.finish(root)
            self.assertEqual(
                summary["counts"], {"accepted": 4, "quarantined": 1, "duplicate": 1}
            )
            self.assertEqual(summary["active"], 14)
            self.assertEqual(summary["selected"], d.evaluate(d.demo())["selected"])
            self.assertEqual(r.finish(root), summary)
            self.assertIsNone(r.advance(root))
            self.assertEqual(r.history(root)[2]["active"], 9)
            self.assertEqual(r.history(root)[4]["active"], 11)

    def test_future_and_tamper(self):
        with TemporaryDirectory() as t:
            root = Path(t)
            r.prepare(root, d.demo())
            with self.assertRaises(ValueError):
                r.ingest(root, 2)
            r.advance(root)
            (root / "inbox/01.csv").write_bytes(b"changed")
            with self.assertRaises(ValueError):
                r.ingest(root, 1)
            self.assertEqual(len(r.history(root)), 1)

    def test_conflict_rolls_back_whole_delivery(self):
        with TemporaryDirectory() as t:
            root = Path(t)
            r.prepare(root, d.demo())
            r.advance(root)
            from triage.io import save

            path = root / "inbox/02.csv"
            save(path, read(path) + [{**d.demo()[0], "yield_mg_L": "1"}])
            event = r.advance(root)
            self.assertEqual(event["status"], "quarantined")
            self.assertEqual(event["active"], 4)
            with self.assertRaises(ValueError):
                r.finish(root)
