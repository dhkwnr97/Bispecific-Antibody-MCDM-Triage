import unittest

import numpy as np

from triage import binding, develop, structure


class Models(unittest.TestCase):
    def test_frame(self):
        p = np.array([[0.0, 1, 1], [0.0, 0, 0], [1.0, 1, 1], [2.0, 0, 0]])
        np.testing.assert_allclose(structure.frame(p + 7), structure.frame(p))
        self.assertEqual(structure.frame(p).shape, (1, 3))
        self.assertEqual(structure.rms(p, p), 0)

    def test_holdout(self):
        self.assertFalse(structure.distant("A" * 13, ["A" * 12 + "G"]))
        self.assertTrue(structure.distant("V" * 13, ["A" * 13]))

    def test_kinetics(self):
        self.assertEqual(binding.kinetics(1e5, 1e-4, 1e-9)["kd_nM"], 1.0)
        self.assertIsNone(binding.kinetics("N/A", "I.C.", "I.C.")["kd_nM"])
        self.assertFalse(binding.kinetics(1e5, 1e-4, 1e-7)["consistent"])

    def test_gdp(self):
        self.assertEqual(
            develop.features("ASDF", "EQKR").shape,
            develop.features("PA", "YTYTT").shape,
        )
        with self.assertRaises(ValueError):
            develop.features("AX", "QR")
        self.assertEqual(
            develop.clean_pairs([("AC", "AG", 1), ("AC", "AG", 3)]), {("AC", "AG"): 2.0}
        )
