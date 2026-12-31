import os
import unittest
from pathlib import Path

from . import sources as s
from .audit import analyze, eligible


@unittest.skipUnless(os.getenv("AB_RAW"), "Source files required")
class Checks(unittest.TestCase):
    root = Path(os.getenv("AB_RAW", "."))

    def test_tam(self):
        p = s.tam(self.root)
        self.assertEqual(len(p["R"]["x"]), 8)
        self.assertEqual(p["R"]["analysis"]["sec_options"], 10)
        self.assertEqual(p["R"]["analysis"]["pairs"], 28)
        self.assertEqual(len(p["R"]["necessary"]), 2)
        self.assertEqual(len(p["Week 0"]["necessary"]), 1)
        self.assertEqual(len(p["Week 0"]["possible"]), 4)
        self.assertEqual(p["R"]["analysis"]["score_minus_sec"], [-0.4, 0.2])

    def test_johansson(self):
        rs = s.johansson(self.root)
        self.assertEqual([r["eligible"] for r in rs], [3, 1])
        self.assertEqual([r["n"] for r in rs], [12, 12])
        self.assertEqual(rs[0]["peg_mean"], -5.5)
        self.assertEqual(rs[0]["chemical_mean"], -5.5)
        self.assertEqual(set(rs[0]["peg_ids"]), {"5", "11"})
        self.assertNotIn("peg_mean", rs[1])

    def test_wilkinson(self):
        x, y = s.wilkinson(self.root)
        self.assertEqual(len(x), 10)
        self.assertEqual(len(eligible(x)), 9)
        self.assertEqual(sum(r[1] < 60 for r in x.values()), 1)
        self.assertEqual(y[14]["2-1"], s.q("93.9"))
        for day in (7, 14):
            self.assertEqual(set(x), set(y[day]))
            result = analyze(
                {k: v for k, v in x.items() if k != "2-1"}, y[day], locked=True
            )
            self.assertEqual(result["sec_options"], 2)
            self.assertEqual(result["vs_uniform"], {7: 0.0625, 14: -0.4625}[day])
            self.assertEqual(result["score_ids"], ["2-19", "2-60"])
            self.assertFalse(
                any(k.startswith(("weight", "tier", "tm1")) for k in result)
            )

    def test_kaur(self):
        r = s.kaur(self.root)
        self.assertEqual(r["n"], 5)
        self.assertEqual(r["pass"], ["CD28_073"])
        self.assertNotIn("score_mean", r)

    def test_aux(self):
        r = s.auxiliary(self.root)
        self.assertEqual(r["triples"], 160)
        self.assertEqual(r["sec_single"], 160)
        self.assertEqual(r["jain_n"], 137)
        self.assertEqual(r["one_plate"], 160)
        self.assertEqual(r["crosses_60"], 2)
