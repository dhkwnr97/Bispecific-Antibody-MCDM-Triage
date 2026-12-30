import unittest
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from triage import decision, study
from triage.io import read


class StudyTests(unittest.TestCase):
    def test_unknown_and_failure(self):
        p = decision.parse(decision.demo())
        n = "NHC-HER2"
        p[n]["pd_alone_nM"] = None
        self.assertEqual(study.admit(p, n)["absolute"], "unknown")
        p[n]["yield_mg_L"] = 10
        row = study.admit(p, n)
        self.assertEqual(row["absolute"], "fail")
        self.assertEqual(row["binding"], "unknown")
        p = decision.parse(decision.demo())
        p.pop("PDL1-sdFc")
        p["HER2"]["her_alone_nM"] = 3
        self.assertEqual(study.admit(p, n)["relative"], "unknown")
        self.assertEqual(study.admit(p, n)["absolute"], "pass")

    def test_boundary(self):
        p = decision.parse(decision.demo())
        n = "NHC-HER2"
        p[n].update(yield_mg_L=40, ce_monomer_pct=95, sec_agg_pct=2, her_alone_nM=5)
        self.assertEqual(study.admit(p, n)["absolute"], "pass")
        p[n]["her_alone_nM"] = np.nextafter(5.0, 6.0)
        self.assertEqual(study.admit(p, n)["absolute"], "fail")

    def test_interaction(self):
        y = np.array([[[0, 1]], [[1, 0]]])
        r = study.decompose(y, "test", "xor")[0]
        self.assertAlmostEqual(r["technical+weights"], 0.5)
        self.assertAlmostEqual(r["technical"], 0)
        self.assertAlmostEqual(study.decompose(y * 0, "", "")[0]["disagreement"], 0)

    def test_regret(self):
        u = np.array([[1, 1, 1, 1], [1, 0, 0, 0], [0, 1, 0, 0], [0, 0, 0, 0]])
        r = list(study.exact(u, range(4), "test", "linear", 0.1))
        self.assertEqual([x["pair"] for x in r if x["possible"]], ["AB", "AC"])
        self.assertAlmostEqual(r[0]["max_regret"], 0.6)
        self.assertFalse(any(x["necessary"] for x in r))
        self.assertTrue(
            all(
                x["necessary"]
                for x in study.exact(u * 0, range(4), "test", "linear", 0)
            )
        )
        with self.assertRaises(ValueError):
            list(study.exact(u, range(4), "", "", 0.3))

    def test_public(self):
        with TemporaryDirectory() as tmp:
            out = Path(tmp) / "run"
            study.run(out)
            with self.assertRaises(FileExistsError):
                study.run(out)
            table = read(out / "eligibility.csv")
            for col, num in [
                ("quality", 4),
                ("absolute", 2),
                ("relative", 2),
                ("joint", 0),
            ]:
                self.assertEqual(sum(r[col] == "pass" for r in table), num)
            pairs = read(out / "pairs.csv")
            group = [
                r
                for r in pairs
                if r["policy"] == "absolute"
                and r["min_weight"] == "0.1"
                and r["shape"] == "linear"
            ]
            self.assertEqual([r["pair"] for r in group if r["minimax"] == "1"], ["AC"])
            self.assertEqual(
                [int(r["grid84_wins_at_floor_0p1"]) for r in group],
                [43, 41, 0, 0, 0, 0],
            )
            self.assertTrue((out / "COMPLETE.json").exists())

    def test_attainable_ranks_and_ties(self):
        u = np.array([[1, 1, 1, 1], [1, 0, 0, 0], [0, 1, 0, 0], [0, 0, 0, 0]])
        self.assertEqual(study.rank_range(u, 0, 0.1), (1, 1))
        self.assertEqual(study.rank_range(u, 1, 0.1), (2, 3))
        self.assertEqual(study.rank_range(u * 0, 0, 0.1), (1, 4))

    def test_reference_reuse(self):
        from triage.measurement import metrics

        d = {(n, k): np.ones(3) for n in decision.IDS for k in decision.KD}
        d["PDL1-sdFc", "pd_alone_nM"] = np.array([0.5, 0.25, 0.125])
        a, b = metrics(d)
        np.testing.assert_array_equal(b[:, :2], [[2, 2], [4, 4], [8, 8]])
        np.testing.assert_array_equal(a, np.ones((3, 4)))

    def test_technical_only(self):
        y = np.broadcast_to(np.array([0, 0, 0, 1])[:, None, None], (4, 3, 7))
        r = study.decompose(y, "test", "fixed")[0]
        self.assertAlmostEqual(r["technical"], 0.375)
        self.assertAlmostEqual(r["disagreement"], 0.375)

    def test_external_units(self):
        from triage.transfer_checks import scalar_nm

        self.assertEqual(scalar_nm([dict(KD="5.53", unit="uM")]), 5530)
        with self.assertRaises(ValueError):
            scalar_nm([{}, {}])
        with self.assertRaises(ValueError):
            scalar_nm([dict(KD="1", unit="M")])

    def test_counterfactual_and_reversal(self):
        with TemporaryDirectory() as tmp:
            out = Path(tmp) / "run"
            study.run(out)
            r = read(out / "thresholds.csv")[2:4]
            self.assertEqual([v["legacy"] for v in r], ["AB", "AC"])
            self.assertEqual([v["fixed"] for v in r], ["AC", "AC"])
            a, b = read(out / "counterfactuals.csv")[4:6]
            self.assertAlmostEqual(float(a["cap_increase"]), 0.5)
            self.assertAlmostEqual(float(b["sec_increase_pp"]), 0.8)
            self.assertEqual(a["selected_after_relaxation"], "True")
