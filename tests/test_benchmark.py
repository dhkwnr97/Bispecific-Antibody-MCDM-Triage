import os
import unittest
from fractions import Fraction as F
from itertools import combinations, product
from pathlib import Path
from statistics import mean
from tempfile import TemporaryDirectory

from triage import benchmark as b
from triage.io import read
from triage.stability import DATA, MIXED, PRIMARY, outcomes


class BudgetTests(unittest.TestCase):
    def test_paired_bounds(self):
        values = {"a": None, "b": 20, "c": None, "d": 60}
        self.assertEqual(b.bounds(("a", "b"), ("a", "d"), values), (-20, -20))
        self.assertEqual(b.bounds(("a", "b"), ("a", "c"), values), (-40, 10))
        for left in combinations(values, 2):
            for right in [*combinations(values, 2), tuple(values)]:
                contrasts = []
                for a, c in product((0, 100), repeat=2):
                    y = dict(values, a=a, c=c)
                    contrasts.append(
                        sum(y[i] for i in left) / len(left)
                        - sum(y[i] for i in right) / len(right)
                    )
                self.assertEqual(
                    b.bounds(left, right, values), (min(contrasts), max(contrasts))
                )

    def test_all_boundary_ties(self):
        scores = {"a": 1, "d": 0, "c": 0, "b": 0, "e": -1}
        self.assertEqual(b.choices(scores, 2), [("a", "b"), ("a", "c"), ("a", "d")])
        self.assertEqual(len(b.choices(dict.fromkeys(scores, 3), 2)), 10)
        for bad in (0, 6):
            with self.assertRaises(ValueError):
                b.choices(scores, bad)

    def test_fixed_panel(self):
        rows = b.compare(read(DATA / "early.csv"), read(DATA / "later.csv"))[0]

        def row(label, pool, temp=40):
            return next(
                r
                for r in rows
                if r["panel"] == label and r["pool"] == pool and r["temp"] == temp
            )

        primary = row(PRIMARY, "complete")
        self.assertEqual(primary["k"], 1)
        self.assertEqual(primary["subsets"], 5)
        self.assertEqual(primary["match_or_beat"], 1)
        self.assertEqual(primary["mcdm"], primary["sec"])
        self.assertEqual(primary["tagg"], "Var26")
        self.assertEqual(primary["vs_sec_lo"], 0)
        self.assertEqual(primary["vs_tagg_lo"], 1.157332)
        self.assertEqual(row(PRIMARY, "eligible")["vs_uniform_hi"], 0)
        self.assertEqual(row(MIXED, "complete")["subsets"], 28)
        self.assertLess(row("mAb-scFvbiAb", "eligible")["vs_uniform_hi"], 0)
        self.assertIsNone(row("diAb", "complete")["match_or_beat"])
        self.assertEqual(row("diAb", "eligible")["vs_uniform_hi"], 0)
        self.assertFalse(any(r["panel"] == "scFv" for r in rows))

    def test_enumeration_and_invariance(self):
        x = read(DATA / "early.csv")
        y = read(DATA / "later.csv")
        rows, sets = b.compare(x, y)
        self.assertEqual((rows, sets), b.compare(x[::-1], y[::-1]))
        swapped = b.compare(
            x, [dict(r, nonmonomer_40="0", nonmonomer_30="0") for r in y]
        )[0]
        for r, s in zip(rows, swapped, strict=True):
            for key in ("panel", "temp", "pool", "k", "mcdm", "sec", "tagg", "subsets"):
                self.assertEqual(r[key], s[key])
            subset = [
                t
                for t in sets
                if all(r[k] == t[k] for k in ("panel", "temp", "pool", "k"))
            ]
            self.assertEqual(len(subset), r["subsets"])
            for side in ["lo", "hi"]:
                self.assertAlmostEqual(
                    sum(t[side] for t in subset) / len(subset),
                    r[f"uniform_{side}"],
                    places=5,
                )
        cap = next(
            r
            for r in rows
            if r["panel"] == PRIMARY and r["pool"] == "capacity" and r["temp"] == 40
        )
        self.assertEqual(cap["subsets"], 10)
        self.assertIsNone(cap["mcdm"])
        self.assertIsNone(cap["vs_sec_lo"])
        self.assertEqual(cap["tagg"], "Var26|Var27")
        self.assertEqual(cap["sec"], "Var27|Var28")

    def test_exact_primary_reference(self):
        y = outcomes(read(DATA / "later.csv"))[40]
        pool = tuple(f"Var{i}" for i in range(24, 29))
        self.assertEqual(
            b.bounds(("Var27",), pool, y)[0], y["Var27"] - sum(y[i] for i in pool) / 5
        )
        self.assertEqual(b.bounds(("Var27",), ("Var27",), y), (F(0), F(0)))

    def test_gate_perturbations(self):
        x = read(DATA / "early.csv")
        primary = {r["id"]: r for r in x if r["id"] in b.TARGET}

        def states(ds, dt):
            return {r["id"]: r["status"] for r in b.envelope(primary, ds, dt)}

        self.assertEqual(states("1.09", "1")["Var28"], "never")
        self.assertEqual(states("1.10", "1")["Var28"], "possible")
        self.assertEqual(states("4.6", "6.1")["Var27"], "always")
        self.assertEqual(states("4.61", "0")["Var27"], "possible")
        self.assertEqual(states("0", "6.11")["Var27"], "possible")
        with self.assertRaises(ValueError):
            states("-1", "0")

    def test_corner_exhaustion(self):
        # Independent check of all 4^5 endpoint assignments in a wide stress test.
        primary = {r["id"]: r for r in read(DATA / "early.csv") if r["id"] in b.TARGET}
        possible = set()
        certain = set(primary)
        for signs in product((-1, 1), repeat=10):
            scores = {}
            for index, (name, r) in enumerate(primary.items()):
                sec = min(
                    5, round(10 * float(r["sec_margin"])) / 10 + 12 * signs[2 * index]
                )
                tagg = (
                    round(10 * float(r["tagg_margin"])) / 10 + 7 * signs[2 * index + 1]
                )
                if sec >= 0 and tagg >= 0:
                    scores[name] = round(sec / 5 + tagg / 20, 8)
            chosen = sorted(scores, key=lambda name: (-scores[name], name))[:2]
            certain.intersection_update(chosen)
            possible.update(chosen)
        rows = b.envelope(primary, "12", "7")
        self.assertEqual(certain, {r["id"] for r in rows if r["status"] == "always"})
        self.assertEqual(possible, {r["id"] for r in rows if r["status"] != "never"})

    @unittest.skipUnless(os.getenv("TRIAGE_PANEL_RAW"), "Optional S2 workbook")
    def test_subsets_against_direct_monomer_column(self):
        from triage.panel_audit import workbook
        from triage.stability import DIGEST

        source = workbook(
            Path(os.environ["TRIAGE_PANEL_RAW"]),
            "Dataset_S2_Assay_Results.xlsx",
            DIGEST,
            3,
            75,
        )
        index = {f"Var{r[1]}": r for r in source}
        audited = read(DATA / "subsets.csv")
        self.assertEqual(len(audited), 796)
        for row in audited:
            values = [
                index[i][{"40": 21, "30": 20}[row["temp"]]]
                for i in row["ids"].split("|")
            ]
            for key, fill in (("lo", 0), ("hi", 100)):
                expected = mean(fill if x is None else x for x in values)
                # Six-place rounding occurs twice, before and after averaging.
                self.assertAlmostEqual(expected, float(row[key]), delta=1.01e-6)

    def test_snapshot(self):
        with TemporaryDirectory() as d:
            b.replay(Path(d))
            for file in [
                "benchmark.csv",
                "subsets.csv",
                "envelope.csv",
                "benchmark.json",
            ]:
                self.assertEqual(
                    (Path(d) / file).read_text(), (DATA / file).read_text()
                )
