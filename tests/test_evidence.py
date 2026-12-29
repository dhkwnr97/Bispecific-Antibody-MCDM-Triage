import os
import unittest
from pathlib import Path

from triage import evidence


class Evidence(unittest.TestCase):
    def test_bad_values(self):
        for v in (float("nan"), -0.25, 101):
            with self.assertRaises(ValueError):
                evidence.validate("ce_monomer_pct", v)
        with self.assertRaises(ValueError):
            evidence.validate("pd_alone_nM", 0)

    @unittest.skipUnless(os.getenv("TRIAGE_RAW"), "full snapshot")
    def test_structures(self):
        import tempfile

        with tempfile.TemporaryDirectory() as t:
            e = evidence.run(Path(os.environ["TRIAGE_RAW"]), Path(t))
            self.assertEqual(e["pairs"], 7)
            self.assertEqual(e["loops"], 39)
            self.assertEqual(e["fida_files"], 4)
            self.assertEqual(e["assays"], 14)
