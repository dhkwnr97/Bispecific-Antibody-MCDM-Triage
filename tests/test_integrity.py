import unittest

import numpy as np

from triage import binding, develop, structure


class Integrity(unittest.TestCase):
    def test_no_shift(self):
        with self.assertRaises(ValueError):
            binding.encode(["A" * 9, "V" * 11])

    def test_wt_source(self):
        self.assertEqual(
            binding.control([{"Label": "Positive Control", "H3": "V" * 10}]), "V" * 10
        )
        with self.assertRaises(ValueError):
            binding.control([])

    def test_anchor(self):
        with self.assertRaises(ValueError):
            structure.frame(np.zeros((16, 3)))

    def test_groups(self):
        labels = develop.groups([("a", "c"), ("b", "d"), ("a", "d"), ("z", "y")])
        self.assertEqual(len(set(labels[:3])), 1)
        self.assertNotEqual(labels[0], labels[-1])

    def test_ties(self):
        y = np.array([1] * 100 + [0] * 100)
        self.assertEqual(binding.measure(y, np.ones(200))["hits100"], 50)
