import unittest

from triage.auto import evaluate
from triage.io import ROOT, read


class PublishedPanel(unittest.TestCase):
    def test_shortlist_before_followup(self):
        rows = read(ROOT / "examples" / "mAb-scFvbiAb.csv")
        self.assertEqual(len(rows), 7)
        self.assertEqual(
            set(rows[0]), {"candidate_id", "sec_monomer_pct", "tagg_C", "tm1_C"}
        )
        result = evaluate(rows, 2)
        self.assertEqual(result["reference"], ["Var31", "Var30"])
        self.assertEqual(result["selected"], ["Var34", "Var33"])
        later = {
            r["id"]: 100 - float(r["nonmonomer_40"])
            for r in read(ROOT / "docs/stability/later.csv")
            if r["nonmonomer_40"]
        }
        gain = sum(later[i] for i in result["selected"]) - sum(
            later[i] for i in result["reference"]
        )
        self.assertAlmostEqual(gain / 2, 31.44, places=2)
