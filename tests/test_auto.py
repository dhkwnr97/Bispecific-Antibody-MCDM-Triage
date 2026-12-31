import json
import tempfile
import unittest
from itertools import product
from pathlib import Path

from triage import auto
from triage.io import ROOT, read, sha


def table(*items):
    return [
        dict(candidate_id=i, sec_monomer_pct=str(s), tagg_C=str(t), tm1_C=str(m))
        for i, s, t, m in items
    ]


class Automatic(unittest.TestCase):
    def setUp(self):
        self.rows = table(
            ("A", 100, 70, 54), ("B", 99, 67, 65), ("C", 97, 65, 62), ("D", 91, 69, "")
        )

    def test_route(self):
        r = auto.evaluate(self.rows)
        self.assertEqual(r["selected"], ["B", "C"])
        self.assertEqual(r["reference"], ["A", "B"])
        self.assertEqual(r["route"], "thermal")
        for item in ("", "59|61"):
            self.rows[2]["tm1_C"] = item
            r = auto.evaluate(self.rows)
            self.assertEqual(r["route"], "reference")
            self.assertEqual(r["selected"], ["A", "B"])
            self.assertTrue(r["reason"])

    def test_threshold(self):
        d = table(
            ("a", 95, 60, 60),
            ("b", "96.123", "59.999", 65),
            ("c", "", 80, 66),
            ("d", 94, "", 60),
        )
        r = auto.evaluate(d)
        self.assertEqual(r["selected"], ["a"])
        self.assertEqual(r["unused"], 1)
        self.assertEqual(r["counts"], dict(pass_count=1, fail_count=2, unknown_count=1))
        self.assertEqual(r["rows"][2]["membership"], "unknown")
        self.assertEqual(auto.evaluate(d[1:])["selected"], [])

    def test_median_and_cutoff(self):
        a = table(("c", "94|96", 62, 65), ("b", 96, 62, 65), ("a", 96, 62, 65))
        v = auto.evaluate(a, 1)
        self.assertEqual(v["selected"], ["a"])
        self.assertEqual(v["selected"], auto.evaluate(a[::-1], 1)["selected"])
        self.assertEqual(v["tie"], True)
        self.assertEqual([r["membership"] for r in v["rows"]], ["possible"] * 3)
        self.assertEqual(v["rows"][-1]["sec_monomer_pct"], 95)

    def test_all_corners(self):
        self.rows[0]["sec_monomer_pct"] = "92|100"
        self.rows[2]["tagg_C"] = "59|65"
        self.rows[3]["sec_monomer_pct"] = "91|98"
        self.rows[3]["tm1_C"] = "64"
        self.rows[1]["tagg_C"] = "60|70"
        record = auto.evaluate(self.rows)
        self.assertEqual(record["route"], "thermal")
        options = []
        for a, b, c, d in product((0, 1), repeat=4):
            data = [dict(r) for r in self.rows]
            for row, key, bit in zip(
                data,
                ["sec_monomer_pct", "tagg_C", "tagg_C", "sec_monomer_pct"],
                [a, b, c, d],
            ):
                row[key] = row[key].split("|")[bit]
            r = auto.evaluate(data)
            self.assertFalse(r["tie"])
            options.append(set(r["selected"]))
        for r in record["rows"]:
            i = r["candidate_id"]
            self.assertEqual(
                r["membership"],
                "necessary"
                if all(i in v for v in options)
                else "possible"
                if any(i in v for v in options)
                else "excluded",
            )

    def test_unknown_units_and_alias(self):
        q = auto.evaluate(read(ROOT / "examples/quality.csv"))
        self.assertEqual(q["selected"], ["A", "D"])
        self.assertEqual(q["route"], "reference")
        for col, value in [
            ("candidate_id", "=1"),
            ("sec_monomer_pct", "101"),
            ("tm1_C", "nan"),
            ("tagg_C", "61||62"),
        ]:
            with self.assertRaises(ValueError):
                auto.evaluate([dict(self.rows[0], **{col: value})])
        with self.assertRaises(ValueError):
            auto.evaluate([dict(self.rows[0], Clone="other")])
        with self.assertRaises(ValueError):
            auto.evaluate(self.rows * 2)
        with self.assertRaises(ValueError):
            auto.evaluate([dict(candidate_id="a", sec_monomer_pct="100", tagg_F="121")])
        with self.assertRaises(ValueError):
            auto.evaluate([dict(r, assay=r["candidate_id"]) for r in self.rows])
        with self.assertRaises(ValueError):
            auto.evaluate(self.rows, 0)

    def test_io(self):
        with tempfile.TemporaryDirectory() as d:
            p = Path(d) / "in.csv"
            p.write_text(
                "candidate_id,sec_monomer_pct,tagg_C,tm1_C,note\n<b>x,99,65,63,h\n",
                encoding="utf8",
            )
            out = Path(d) / "output"
            auto.run(p, out)
            j = json.loads((out / "COMPLETE.json").read_text(encoding="utf8"))
            self.assertEqual(j["input_sha256"], sha(p))
            self.assertEqual(j["ignored"], ["note"])
            html = (out / "report.html").read_text(encoding="utf8")
            self.assertIn("&lt;b&gt;x", html)
            self.assertIn("Slot 1", html)
            self.assertIn("single reading", html)
            self.assertNotIn("<b>x", html)
            self.assertEqual(len(read(out / "decisions.csv")), 1)
            with self.assertRaises(FileExistsError):
                auto.run(p, out)
            with self.assertRaises(ValueError):
                auto.run(p, Path(d) / "data/raw/output")

    def test_replicates_and_partially_missing_thermal(self):
        self.rows[3]["sec_monomer_pct"] = "90|90|96"
        r = auto.evaluate(self.rows)
        self.assertEqual(r["route"], "reference")
        self.assertEqual(r["unresolved"], ["D"])
        self.assertEqual(r["rows"][3]["status"], "fail")
        for row in self.rows:
            del row["tm1_C"]
        self.assertEqual(auto.evaluate(self.rows)["selected"], ["A", "B"])

    def test_condado(self):
        from research.v014.audit import eligible, shortlists, tier
        from research.v014.transfer import panels

        for x, _ in panels().values():
            data = table(
                *[
                    (i, *["" if j is None else float(j) for j in v])
                    for i, v in x.items()
                ]
            )
            r = auto.evaluate(data)
            g = eligible(x)
            opts = tier(g, 60) or shortlists(g, "score") or [()]
            self.assertIn(tuple(r["selected"]), opts)
