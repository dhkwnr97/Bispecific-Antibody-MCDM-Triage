import importlib.util
import json
import tempfile
import unittest
from pathlib import Path

from triage import decision as d
from triage import flow
from triage import operations as ops


class Ops(unittest.TestCase):
    def setUp(self):
        t = tempfile.TemporaryDirectory()
        self.addCleanup(t.cleanup)
        self.root = Path(t.name)

    def test_archive(self):
        class Store:
            def __init__(self):
                self.store = {}

            def put_object(self, Bucket, Key, Body, IfNoneMatch):
                self.store[Key] = Body

            def get_object(self, Bucket, Key):
                import io

                return {"Body": io.BytesIO(self.store[Key])}

        f = self.root / "sample.json"
        f.write_text("{}")
        s = Store()
        self.assertEqual(ops.archive(s, "test", f), ops.archive(s, "test", f))
        self.assertEqual(len(s.store), 1)
        s.get_object = lambda **kwargs: {"Body": __import__("io").BytesIO(b"bad")}
        with self.assertRaises(ValueError):
            ops.archive(s, "test", f)

    def test_timeline(self):
        out = self.root
        summary = flow.simulate(d.demo(), out)
        self.assertEqual(summary["active"], 14)
        self.assertEqual(ops.columnar(out)["batches"], 6)
        self.assertEqual(ops.columnar(out)["accepted"], 4)
        if importlib.util.find_spec("polars"):
            self.assertEqual(ops.columnar(out)["engine"], "polars")

    @unittest.skipUnless(importlib.util.find_spec("mlflow"), "tracking extra")
    def test_tracking(self):
        f = self.root / "metrics.json"
        f.write_text('{"smoke":true}')
        # A subprocess releases the MLflow SQLite pool before Windows cleans up the temp file.
        import subprocess
        import sys

        code = """from triage.operations import track
import sys,json
from pathlib import Path
p=Path(sys.argv[1])
r=track(p.parent,{'data':'synthetic'},{'active':14},[p])
from mlflow.environment_variables import MLFLOW_DISABLE_TELEMETRY
assert MLFLOW_DISABLE_TELEMETRY.get()
print(json.dumps(r))
"""
        result = subprocess.run(
            [sys.executable, "-c", code, str(f)], capture_output=True, text=True
        )
        self.assertEqual(result.returncode, 0, result.stderr)
        run = json.loads(result.stdout.splitlines()[-1])
        self.assertEqual(run["status"], "FINISHED")
        self.assertEqual(run["metrics"]["active"], 14)

    def test_flow_parity(self):
        p = self.root
        flow.policy(d.demo(), p, "absolute")
        flow.policy(d.demo(), p, "relative")
        flow.combine(d.demo(), p, p / "absolute.json", p / "relative.json")
        self.assertTrue(json.loads((p / "verified.json").read_text())["matched"])
        with self.assertRaises(ValueError):
            flow.combine(d.demo(), p, p / "relative.json", p / "absolute.json")
