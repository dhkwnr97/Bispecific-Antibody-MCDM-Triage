import os
import unittest
from fractions import Fraction as F
from itertools import combinations, product
from pathlib import Path

from . import audit as a


class Diagnostics(unittest.TestCase):
    def test_dominance(self):
        x = {"a": (99, 70, 50), "b": (98, 69, 50), "c": (97, 65, 66), "d": (95, 61, 65)}
        self.assertEqual(a.possible(x), {("a", "b")})
        self.assertEqual(a.tier(x, 60), [("c", "d")])
        x["b"] = (98, 69, None)
        self.assertIsNone(a.tier(x, 60))
        self.assertEqual(a.possible(x), {("a", "b")})

    def test_crossings_and_ties(self):
        x = {"a": (100, 60, 50), "b": (95, 80, 60), "c": (100, 80, 65)}
        self.assertEqual(a.possible(x), {("a", "c"), ("b", "c")})
        self.assertEqual(a.shortlists(x, "score"), [("c", "a"), ("c", "b")])
        x["d"] = (F("97.5"), 70, 68)
        self.assertIn(("c", "d"), a.possible(x))
        self.assertEqual(
            a.envelope(a.shortlists(x, "score"), dict(a=20, b=30, c=50, d=80)), (35, 65)
        )

    def test_interval_gate(self):
        x = {"a": (100, 61, 62), "b": (99, 65, 68), "c": (95, 59, 60)}
        self.assertEqual(
            a.uncertain(x, {"a": 1, "b": 0, "c": 2}), (["a", "b"], ["a", "b"])
        )
        self.assertEqual(
            a.uncertain(x, {"a": 2, "b": 0, "c": 2}), (["b"], ["a", "b", "c"])
        )

    def test_tie_neutral(self):
        x = {k: (99, 65, 62) for k in "abcd"}
        y = dict(a=0, b=40, c=50, d=90)
        self.assertEqual(len(a.possible(x)), 6)
        self.assertEqual(a.avg(a.shortlists(x, "score"), y), 45)
        self.assertEqual(a.avg(a.shortlists(x, "score"), dict(y, d=None)), None)

    def test_corner_membership_exhaustive(self):
        x = {
            "a": (100, 62, 61),
            "b": (99, 64, 62),
            "c": (98, 67, 63),
            "d": (95, 59, 67),
        }
        z = {"a": 1, "b": 1, "c": 2, "d": 3}
        sets = []
        for delta in product((-1, 0, 1), repeat=2 * len(x)):
            changed = {
                i: (min(100, s + delta[2 * j]), t + z[i] * delta[2 * j + 1], tm)
                for j, (i, (s, t, tm)) in enumerate(x.items())
            }
            sets.extend(map(set, a.shortlists(a.eligible(changed), "score")))
        self.assertEqual(
            a.uncertain(x, z, 1),
            (sorted(set.intersection(*sets)), sorted(set.union(*sets))),
        )

    def test_tied_first_slot(self):
        x = {"a": (100, 66, 61), "b": (100, 66, 62), "c": (98, 60, 63)}
        r = a.diagnostics(x, dict(a=80, b=40, c=30))
        self.assertEqual(r["free_second"], 52.5)
        self.assertEqual(r["second_contribution"], 7.5)

    def test_gate_and_ranking_separate(self):
        x = {"a": (99, 70, 50), "b": (98, 69, 50), "c": (97, 65, 66), "d": (92, 61, 65)}
        y = dict(a=20, b=30, c=50, d=None)
        row = a.diagnostics(x, y)
        self.assertEqual(row["gate_range"], [-16.666667, 8.333333])
        self.assertEqual(row["budgets"]["2"]["worse"], 0)
        self.assertEqual(row["budgets"]["2"]["better"], 2)
        self.assertEqual(row["budgets"]["2"]["total"], 3)
        self.assertEqual(row["pair_order"]["tm1"], [2, 0, 1])
        self.assertEqual(
            a.uncertain(x, dict.fromkeys(x, 0), 1), (["a"], ["a", "b", "c"])
        )
        with self.assertRaises(ValueError):
            a.uncertain(x, dict.fromkeys(x, -1))

    @unittest.skipUnless(os.environ.get("AB_RAW"), "Optional source check")
    def test_replay(self):
        root = Path(os.environ["AB_RAW"])
        panels, meta = a.condado(root)
        self.assertEqual(len(panels), 10)
        self.assertEqual(meta["paired_tagg"], 11)
        x, y = panels["mAb-scFvbiAb"]
        g = a.eligible(x)
        self.assertEqual(a.possible(g), {("Var30", "Var31")})
        self.assertEqual(len(a.eligible(x, strict=True)), 3)
        self.assertEqual(
            a.uncertain(x, dict.fromkeys(x, 0), F("0.49"))[0], ["Var30", "Var31"]
        )
        self.assertEqual(
            a.uncertain(x, dict.fromkeys(x, 0), F("0.5"))[1],
            ["Var30", "Var31", "Var34"],
        )
        self.assertEqual(
            a.uncertain(x, dict.fromkeys(x, 2))[1], ["Var30", "Var31", "Var34"]
        )
        info = a.diagnostics(x, y[40])
        self.assertTrue(all(v < 0 for v in info["drop_one"].values()))
        self.assertEqual(info["pair_order"]["score"], [1, 5, 0])
        self.assertEqual(info["pair_order"]["tm1"], [5, 1, 0])
        self.assertEqual(info["budgets"]["2"]["better"], 5)
        self.assertAlmostEqual(info["second_contribution"], -16.245033)
        self.assertEqual(a.analyze(x, y[40], True)["tier60_ids"], ["Var34", "Var31"])
        alt, ys = panels["biscFv"]
        self.assertEqual(len(a.shortlists(a.eligible(alt), "score", F(12, 55))), 2)
        self.assertAlmostEqual(
            a.diagnostics(alt, ys[40])["second_contribution"], -7.49853
        )
        self.assertLess(info["best_of_two_minus_uniform"], 0)
        self.assertAlmostEqual(
            info["free_second"],
            (y[40]["Var31"] + sum(y[40][i] for i in g if i != "Var31") / 3) / 2,
            places=5,
        )
        self.assertAlmostEqual(
            info["second_contribution"] + info["free_second"], 46.429602, places=5
        )
        self.assertEqual(meta["thermal"]["mAb-scFvbiAb"]["40"]["lmw"], -0.8)
        self.assertEqual(meta["thermal"]["biAb_TNF"]["40"]["n"], 5)
        self.assertEqual(meta["thermal"]["diAb"]["30"]["n"], 0)
        self.assertEqual(len(a.eligible(panels["biAb_TNF"][0])), 1)
        for temp in [30, 40]:
            row = a.analyze(x, y[temp])
            self.assertAlmostEqual(
                row["score_mean"], 46.429602 if temp == 40 else 88.065848, places=5
            )
            self.assertLess(row["vs_uniform"], 0)
        for label, (early, ys) in panels.items():
            g = a.eligible(early)
            if len(g) < 3:
                continue
            for i in range(101):
                names = a.shortlists(g, "score", F(i, 100))
                self.assertTrue(all(tuple(sorted(s)) in a.possible(g) for s in names))
            for y in ys.values():
                if all(y[k] is not None for k in g):
                    means = [sum(y[j] for j in s) / 2 for s in combinations(g, 2)]
                    self.assertAlmostEqual(
                        float(sum(means) / len(means)),
                        a.analyze(early, y)["uniform"],
                        places=5,
                    )
