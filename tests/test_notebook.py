"""Run the public walkthrough and check both its outputs and historical decisions."""

import io
import json
import os
import unittest
from contextlib import redirect_stdout
from itertools import product
from pathlib import Path

from triage import decision
from triage.io import ROOT, read


class Walkthrough(unittest.TestCase):
    def test_cells(self):
        notebook = json.loads(
            (ROOT / "notebooks/shortlist.ipynb").read_text(encoding="utf8")
        )
        scope = {}
        for cell in notebook["cells"]:
            if cell["cell_type"] == "code":
                with redirect_stdout(io.StringIO()) as log:
                    exec("".join(cell["source"]), scope)
                expected = "".join("".join(out["text"]) for out in cell["outputs"])
                self.assertEqual(log.getvalue(), expected)
        pick = scope["pick"]
        self.assertEqual(pick("absolute", 5)[1], ["NHC-HER2", "CHC-HER2"])
        self.assertEqual(pick("relative", 2)[1], ["NHC-PDL1", "CHC-PDL1"])
        self.assertEqual(pick("absolute", 4, 1)[1], [])
        self.assertEqual(len(pick("relative", 3)[0]), 3)
        if os.getenv("TRIAGE_RAW"):
            rows = read(Path(os.environ["TRIAGE_RAW"]) / "assays.csv")
            for mode, caps in [("relative", (1.5, 2, 3)), ("absolute", (4, 5, 25))]:
                for args in product(caps, (1, 2, 3), (90, 95, 97), (30, 40, 60)):
                    ref = decision.evaluate(rows, mode, *args)
                    self.assertEqual(
                        pick(mode, *args), (ref["eligible"], ref["selected"])
                    )
