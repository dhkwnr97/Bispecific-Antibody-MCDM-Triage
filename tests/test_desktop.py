import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path
from zipfile import ZipFile

from triage import auto, desktop, package
from triage.io import ROOT, sha


class Desktop(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name) / "Test 경로"
        self.root.mkdir()
        self.dest = self.root / "build"
        package.build(self.dest)

    def unpack(self, kind):
        d = self.root / kind
        with ZipFile(self.dest / kind) as z:
            z.extractall(d)
        return d

    def launch(self, cli, *args, data=""):
        p = subprocess.run(
            [
                sys.executable,
                "-I",
                "-S",
                str(cli),
                "--reports",
                str(self.root / "output"),
                *args,
            ],
            input=data,
            capture_output=True,
            encoding="utf8",
            timeout=15,
            cwd=self.root,
        )
        self.assertEqual(p.returncode, 0, p.stderr)
        return [json.loads(line) for line in p.stdout.splitlines()]

    def test_identical_packages(self):
        package.build(self.root / "second")
        for p in self.dest.iterdir():
            self.assertEqual(sha(p), sha(self.root / "second" / p.name))
        d = self.unpack("antibody-triage.zip")
        for f in [
            "plugin.json",
            ".codex-plugin/plugin.json",
            ".claude-plugin/plugin.json",
        ]:
            self.assertEqual(
                json.loads((d / f).read_text())["version"], desktop.VERSION
            )
        self.assertTrue((d / "skills/antibody-triage/SKILL.md").is_file())
        a, b = self.launch(
            self.dest / "triage.pyz",
            str(ROOT / "examples/thermal.csv"),
            str(ROOT / "examples/quality.csv"),
        )
        self.assertEqual(b["selected"], ["A", "D"])
        (c,) = self.launch(d / "skills/antibody-triage/scripts/run.py", "--demo")
        self.assertEqual(c["selected"], ["Lead-B", "Lead-C"])
        self.assertEqual(c["alternatives"], ["Lead-D"])
        self.assertEqual(a["selected"], c["selected"])
        self.assertEqual(
            self.launch(self.dest / "triage.pyz", "--demo", "--budget", "1")[0][
                "selected"
            ],
            ["Lead-B"],
        )
        source = auto.run(ROOT / "examples/thermal.csv", self.root / "original")
        for k in ["report", "decisions", "audit"]:
            self.assertEqual(sha(source / Path(a[k]).name), sha(a[k]))
            self.assertTrue(Path(c[k]).is_file())
            self.assertEqual(sha(c[k]), sha(a[k]))

    def test_stdio(self):
        folder = self.unpack("antibody-triage.mcpb")
        m = json.loads((folder / "manifest.json").read_text())
        cli = folder / m["server"]["entry_point"]
        self.assertTrue(cli.is_file())
        box = self.root / "inbox"
        box.mkdir()
        (box / "데이터.csv").write_bytes((ROOT / "examples/quality.csv").read_bytes())

        def ask(method, params):
            return dict(jsonrpc="2.0", method=method, params=params)

        calls = [
            ask("initialize", {"protocolVersion": "2025-11-25"}),
            ask("notifications/initialized", {}),
            ask("tools/list", {}),
            ask("ping", {}),
        ]
        for a in [
            {"demo": True},
            {"filename": "데이터.csv"},
            {"filename": "../bad.csv"},
            {"csv_text": desktop.DEMO},
            {"demo": True, "budget": False},
            {"demo": True, "filename": "x.csv"},
        ]:
            calls.append(ask("tools/call", dict(name="triage_antibodies", arguments=a)))
        for j, v in enumerate(calls):
            if j != 1:
                v["id"] = j
        data = "\n".join(map(json.dumps, calls)) + "\n"
        out = self.launch(
            cli,
            "--mcp",
            "--inbox",
            str(box),
            "--reports",
            str(self.root / "results"),
            data=data,
        )
        self.assertEqual([r["id"] for r in out], [0, 2, 3, 4, 5, 6, 7, 8, 9])
        self.assertEqual(out[0]["result"]["protocolVersion"], "2025-11-25")
        self.assertEqual(out[1]["result"]["tools"][0]["name"], "triage_antibodies")
        for i in [5, 7, 8]:
            self.assertTrue(out[i]["result"]["isError"])
        for i, expected in [
            (3, ["Lead-B", "Lead-C"]),
            (4, ["A", "D"]),
            (6, ["Lead-B", "Lead-C"]),
        ]:
            r = json.loads(out[i]["result"]["content"][0]["text"])
            self.assertEqual(r["selected"], expected)
            self.assertTrue(Path(r["report"]).is_file())

    def test_partial_batch(self):
        bad = self.root / "bad.csv"
        bad.write_text("candidate_id,tagg_C\nA,61\n")
        p = subprocess.run(
            [
                sys.executable,
                "-I",
                "-S",
                str(self.dest / "triage.pyz"),
                "--reports",
                str(self.root / "output"),
                str(bad),
                str(self.dest / "example.csv"),
            ],
            capture_output=True,
            encoding="utf8",
            timeout=15,
        )
        self.assertEqual(p.returncode, 1)
        self.assertIn("sec_monomer_pct", json.loads(p.stderr)["error"])
        self.assertEqual(json.loads(p.stdout)["selected"], ["Lead-B", "Lead-C"])

    def test_guard(self):
        for name in [
            "/tmp/test.csv",
            "..\\a.csv",
            "C:abc.csv",
            "a.txt",
            "a.csv:foo.csv",
            "CON.csv",
        ]:
            with self.assertRaises(ValueError):
                desktop.payload({"filename": name}, self.root)
        with self.assertRaises(ValueError):
            desktop.payload({"csv_text": "a" * 1100000}, self.root)
