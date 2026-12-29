import unittest
from legacy import review as r
import os
from pathlib import Path


@unittest.skipUnless(os.getenv("TRIAGE_RAW"), "full snapshot")
class Review(unittest.TestCase):
    def setUp(self):
        r.DATA = Path(os.environ["TRIAGE_RAW"])

    def test_absolute_scenario(self):
        self.assertEqual(r.absolute(5), ["NHC-HER2", "CHC-HER2"])
        self.assertEqual(r.absolute(4), ["CHC-HER2"])

    def test_scenarios(self):
        self.assertEqual(set(r.passed(2)), {"NHC-PDL1", "CHC-PDL1"})
        self.assertEqual(set(r.passed(3)), set(r.passed(2)) | {"NHC-HER2"})
        self.assertEqual(r.passed(2, sec=1), ["NHC-PDL1"])

    def test_parents_and_missingness(self):
        x = r.screen()
        self.assertEqual(len(x), 10)
        self.assertAlmostEqual(x["NHC-HER2"]["worst_fold"], 0.7 / 0.3, places=5)
        self.assertIsNone(x["CHC-CLC-HER2"]["worst_fold"])
        self.assertIn("incomplete", x["CHC-CLC-HER2"]["flags"])

    def test_contact_sensitivity(self):
        z = r.interfaces()
        self.assertTrue(z["5X8L_Atezo"][4.5] & z["5JDS_KN035"][4.5])
        for tag in z:
            self.assertTrue(z[tag][4] and z[tag][4] <= z[tag][4.5] <= z[tag][5])
        self.assertTrue(z["6OGE_T"][5].isdisjoint(z["6OGE_P"][5]))
        self.assertTrue(z["1N8Z_T"][5] & z["6OGE_T"][5])
        self.assertTrue(z["1S78_P1"][5] & z["6OGE_P"][5])

    def test_paired(self):
        out = r.paired({"x": 0.23, "y": 0.6}, {"y": 0.1, "x": 0.9}, 0.23)
        self.assertEqual((out["both"], out["af_only"], out["pt_only"]), (0, 1, 1))
        with self.assertRaises(ValueError):
            r.paired({"x": 0.1}, {"z": 0.2}, 0.23)


if __name__ == "__main__":
    unittest.main()
