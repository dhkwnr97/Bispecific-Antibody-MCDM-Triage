import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

from triage import decision, pipeline, replay
from triage.io import read, save


class Guardrails(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)

    def test_protected_demo(self):
        for name in ("ADCLens/data", "ADCLens_data", "data/raw"):
            with self.subTest(path=name), self.assertRaises(ValueError):
                pipeline.run(self.root / name / "out")
            self.assertFalse((self.root / name).exists())

    def test_existing_fixture(self):
        p = self.root / "sentinel.csv"
        p.write_bytes(b"keep")
        result = subprocess.run(
            [sys.executable, "-m", "triage.flow", "fixture", str(p)],
            capture_output=True,
        )
        self.assertEqual(p.read_bytes(), b"keep")
        self.assertNotEqual(result.returncode, 0)

    def test_modified_inbox(self):
        replay.prepare(self.root, decision.demo())
        for i in range(1, 6):
            replay.ingest(self.root, i)
        p = self.root / "inbox/06.csv"
        rows = read(p)
        rows[0].update(
            yield_mg_L="99",
            ce_monomer_pct="100",
            sec_agg_pct="0",
            **{key: "0.1" for key in decision.KD},
        )
        save(p, rows)
        self.assertEqual(replay.advance(self.root)["status"], "quarantined")
        self.assertEqual(replay.history(self.root)[-1]["active"], 11)
        with self.assertRaises(ValueError):
            replay.finish(self.root)

    def test_duplicate_column(self):
        p = self.root / "dup.csv"
        p.write_text("id,her_alone_nM,her_alone_nM\ntest,1,90\n")
        with self.assertRaises(ValueError):
            read(p)
