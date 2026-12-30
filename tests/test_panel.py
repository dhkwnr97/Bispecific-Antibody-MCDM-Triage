import json
import os
import subprocess
import sys
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory

from triage import panel
from triage.io import ROOT, read

DEMO = ROOT / "examples/codv.csv"


def sample(name="one"):
    return dict(
        candidate_id=name,
        target_a="X",
        target_b="Y",
        assay="SPR",
        yield_mg_L="40",
        ce_monomer_pct="95",
        sec_agg_pct="2",
        kd_a_nM="5",
        kd_b_nM="1",
        kd_a_with_b_nM="4",
        kd_b_with_a_nM="2",
        parent_a_id="p",
        parent_b_id="q",
        parent_a_kd_nM="2.5",
        parent_b_kd_nM="1",
    )


class Panels(unittest.TestCase):
    def test_units_cannot_be_relabelled(self):
        r = dict(sample(), **{"A (mM)": "1"})
        del r["kd_a_nM"]
        for alias in ["A (mM)", "kd_a_mM"]:
            row = dict(r)
            row[alias] = row.pop("A (mM)")
            with self.assertRaises(ValueError):
                panel.evaluate(
                    [row], "full", "absolute", config={"columns": {"kd_a_nM": alias}}
                )

    def test_audit_of_missing_binding_and_metadata(self):
        rows = [sample("a"), dict(sample("b"), kd_a_with_b_nM="", kd_b_with_a_nM="")]
        for r in rows:
            r["unrecognized_note"] = "A"
        result = panel.evaluate(rows, "full", "relative", budget=3)
        self.assertEqual(result["unused"], 2)
        self.assertEqual(result["missing_counts"], {"kd_a_with_b": 1, "kd_b_with_a": 1})
        self.assertEqual(result["observed_unit"], "fold")
        self.assertEqual(result["ignored"], ["unrecognized_note"])
        self.assertIsNone(result["rows"][1]["rank"])
        self.assertEqual(result["selected"], ["a"])

    def test_custom_preserves_decimals(self):
        with TemporaryDirectory() as tmp:
            root = Path(tmp)
            path = root / "in.csv"
            path.write_text("candidate_id,tm1_C\nA,60\n")
            cfg = root / "policy.json"
            cfg.write_text('{"rules":{"tm1_C":[60.000000000000000001,80,1]}}')
            result = panel.run(path, root / "decision", "custom", config_path=cfg)
            self.assertEqual(result["counts"]["fail"], 1)
            cfg.write_text('{"rules":{}, "rules":{"tm1_C":[60,80,1]}}')
            with self.assertRaises(ValueError):
                panel.run(path, root / "bad", "custom", config_path=cfg)

    def test_renaming_and_target_swap(self):
        a = sample("a")
        b = dict(sample("b"), yield_mg_L="60")
        first = panel.evaluate([a, b], "full", "relative", budget=1)
        for r in [a, b]:
            r["candidate_id"] = "renamed-" + r["candidate_id"]
            for x, y in [
                ("target_a", "target_b"),
                ("kd_a_nM", "kd_b_nM"),
                ("kd_a_with_b_nM", "kd_b_with_a_nM"),
                ("parent_a_id", "parent_b_id"),
                ("parent_a_kd_nM", "parent_b_kd_nM"),
            ]:
                r[x], r[y] = r[y], r[x]
        second = panel.evaluate([b, a], "full", "relative", budget=1)
        self.assertEqual(second["selected"], ["renamed-" + first["selected"][0]])
        self.assertEqual(
            [r["score"] for r in second["rows"]], [r["score"] for r in first["rows"]]
        )

    def test_two_objectives(self):
        for objective in ["absolute", "relative"]:
            self.assertEqual(
                panel.evaluate([sample()], "full", objective)["selected"], ["one"]
            )
        r = dict(sample(), kd_a_nM="5.000000000000001", kd_b_with_a_nM="")
        self.assertEqual(panel.evaluate([r], "full", "absolute")["counts"]["fail"], 1)
        r["kd_a_nM"] = "5"
        self.assertEqual(
            panel.evaluate([r], "full", "absolute")["counts"]["unknown"], 1
        )
        self.assertEqual(
            panel.evaluate([r], "binding", "relative")["selected"], ["one"]
        )
        r["parent_a_kd_nM"] = ""
        self.assertEqual(panel.evaluate([r], "binding", "relative")["selected"], [])
        self.assertEqual(
            panel.evaluate([r], "binding", "absolute")["selected"], ["one"]
        )

    def test_conflicts(self):
        for patch in [
            dict(assay="BLI"),
            dict(target_b="Z"),
            dict(parent_b_kd_nM="9"),
            dict(kd_a_nM="nan"),
            dict(ce_monomer_pct="101"),
            dict(kd_b_nM="0"),
            dict(candidate_id="one"),
            dict(candidate_id="=A1"),
            dict(sec_agg_pct="-2"),
        ]:
            with self.subTest(patch=patch), self.assertRaises(ValueError):
                panel.evaluate(
                    [sample(), dict(sample("two"), **patch)], "full", "relative"
                )

    def test_units(self):
        row = sample()
        for k in list(row):
            if k.endswith("_nM"):
                row[k[:-2] + "pM"] = str(int(float(row.pop(k)) * 1000))
        self.assertEqual(panel.evaluate([row], "full", "relative")["selected"], ["one"])
        row["kd_a_uM"] = "0.005"
        with self.assertRaises(ValueError):
            panel.evaluate([row], "full", "absolute")
        del row["kd_a_pM"]
        self.assertEqual(panel.evaluate([row], "full", "absolute")["selected"], ["one"])
        row["kd_a_mM"] = row.pop("kd_a_uM")
        with self.assertRaises(ValueError):
            panel.evaluate([row], "full", "absolute")

    def test_eligibility_budget_and_ties(self):
        rows = [sample("b"), sample("a"), dict(sample("c"), yield_mg_L="50")]
        result = panel.evaluate(rows, "developability", budget=2)
        self.assertEqual(result["selected"], ["c", "a"])
        self.assertTrue(result["boundary_tie"])
        self.assertEqual(panel.evaluate(rows[::-1], "developability", budget=2), result)
        for budget in [False, 0, -1, 1.5]:
            with self.assertRaises(ValueError):
                panel.evaluate(rows, "developability", budget=budget)

    def test_custom(self):
        r = [{"clone": "test", "Melting": "65", "purity": "99", "outcome": "0"}]
        config = dict(
            columns={
                "candidate_id": "clone",
                "tm1_C": "Melting",
                "sec_monomer_pct": "purity",
            },
            rules={"tm1_C": [60, 70, 2], "sec_monomer_pct": [95, 100, 1]},
        )
        res = panel.evaluate(r, "custom", config=config)
        self.assertAlmostEqual(res["rows"][0]["score"], 0.6)
        self.assertEqual(res["ignored"], ["outcome"])
        r[0]["outcome"] = "400"
        self.assertEqual(panel.evaluate(r, "custom", config=config), res)
        for name, rule in [
            ("outcome", [4, 5, 3]),
            ("tm1_C", [60, 40, 2]),
            ("tm1_C", [60, 70, 0]),
            ("sec_monomer_pct", [95, 103, 1]),
        ]:
            with self.assertRaises(ValueError):
                panel.evaluate(r, "custom", config=dict(config, rules={name: rule}))
        with self.assertRaises(ValueError):
            panel.evaluate(
                r,
                "custom",
                config=dict(config, columns=dict(config["columns"], tm1_C="typo")),
            )
        with self.assertRaises(ValueError):
            panel.evaluate(r, "full", "absolute", config=config)

    def test_codv(self):
        rows = read(DEMO)
        for obj, score in [("absolute", 0.4964666481), ("relative", 0.4050071099)]:
            full = panel.evaluate(rows, "full", obj)
            self.assertEqual(full["counts"], {"pass": 0, "fail": 8, "unknown": 3})
            self.assertEqual(full["selected"], [])
            brief = panel.evaluate(rows, "reduced", obj)
            self.assertEqual(brief["selected"], ["T1-12", "T1-14"])
            self.assertAlmostEqual(
                next(x for x in brief["rows"] if x["candidate_id"] == "T1-12")["score"],
                score,
            )
            self.assertEqual(brief["counts"]["pass"], 3)

    def test_cli(self):
        with TemporaryDirectory() as tmp:
            out = Path(tmp) / "result"
            args = [
                sys.executable,
                "-S",
                "-m",
                "triage.panel",
                str(DEMO),
                "--profile",
                "reduced",
                "--objective",
                "relative",
                "--out",
                str(out),
            ]
            run = subprocess.run(args, capture_output=True, text=True, cwd=ROOT)
            self.assertEqual(run.returncode, 0, run.stderr)
            result = json.loads((out / "COMPLETE.json").read_text(encoding="utf8"))
            self.assertEqual(result["selected"], ["T1-12", "T1-14"])
            self.assertEqual(len(read(out / "decisions.csv")), 11)
            self.assertNotEqual(
                subprocess.run(args, capture_output=True, cwd=ROOT).returncode, 0
            )
            with self.assertRaises(ValueError):
                panel.run(DEMO, Path(tmp) / "data/raw/out", "reduced", "relative")

    def test_input_errors(self):
        with TemporaryDirectory() as tmp:
            base = Path(tmp)
            for csv in [
                "",
                "candidate_id,candidate_id\nX,Y\n",
                "candidate_id,yield_mg_L\nA\n",
                "candidate_id,yield_mg_L\nA,9,1\n",
                "candidate_id,yield_mg_L\n",
            ]:
                f = base / "in.csv"
                f.write_text(csv)
                with self.assertRaises(ValueError):
                    panel.run(f, base / "out", "developability")
                self.assertFalse((base / "out").exists())

    @unittest.skipUnless(os.getenv("TRIAGE_RAW"), "local historical measurements")
    def test_original_source(self):
        from triage.panel_audit import historical

        results = historical(Path(os.environ["TRIAGE_RAW"]))
        self.assertEqual(set(results["absolute"]["selected"]), {"NHC-HER2", "CHC-HER2"})
        self.assertEqual(set(results["relative"]["selected"]), {"NHC-PDL1", "CHC-PDL1"})
