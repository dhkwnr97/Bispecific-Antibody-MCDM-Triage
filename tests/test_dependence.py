import os
import unittest
from itertools import permutations, product
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from scipy.optimize import linear_sum_assignment

from triage import dependence as dep
from triage.io import ROOT, read


class CouplingTests(unittest.TestCase):
    def test_exhaustive_couplings_and_product(self):
        rng = np.random.default_rng(94)
        for n in range(1, 6):
            for _ in range(10):
                x, y, t = rng.integers(1, 6, size=(3, n))
                matches = [
                    sum((a <= t) & (b <= t))
                    for a, b in product(permutations(x), permutations(y))
                ]
                lo, independent, hi = dep.bounds(dep.counts(x, y, t))
                self.assertEqual((lo, hi), (min(matches), max(matches)))
                self.assertAlmostEqual(independent, np.mean(matches) / n)

    def test_rectangular_assignment(self):
        rng = np.random.default_rng(37)
        for n in (2, 8, 35, 87):
            for _ in range(20):
                x, y, t = rng.integers(1, 12, size=(3, n))

                def maximum(mat):
                    return mat[linear_sum_assignment(mat, maximize=True)].sum()

                failures = np.r_[x, y][:, None] > t
                a = maximum(x[:, None] <= t)
                b = maximum(y[:, None] <= t)
                lo, _, hi = dep.bounds(dep.counts(x, y, t))
                self.assertEqual(lo, n - maximum(failures))
                self.assertEqual(hi, min(a, b))

    def test_repeated_threshold_is_inclusive(self):
        self.assertEqual(dep.bounds(dep.counts([2, 3], [3, 2], [2, 2])), (0, 0.25, 1))
        self.assertEqual(dep.bounds(dep.counts([2], [2], [2])), (1, 1, 1))
        self.assertEqual(dep.bounds(dep.counts([2], [2], [1])), (0, 0, 0))

    def test_shared_denominator(self):
        # Both conditions can only pass in the one high-parent slot.
        self.assertEqual(dep.bounds(dep.counts([3, 3], [3, 3], [2, 4])), (1, 0.5, 1))

    def test_bad_measurements(self):
        for bad in ([], [1, 2], [np.inf], [np.nan], [0], [-1], [[1]]):
            with self.assertRaises(ValueError):
                dep.counts(bad, [1], [1])
        for bad in (
            [],
            [(1, 2, 1)],
            [(2, 1, 1), (0, 1, 1)],
            [(0, 0, -1)],
            [(1.1, 0, 2)],
        ):
            with self.assertRaises(ValueError):
                dep.bounds(bad)

    def test_two_independent_arm_blocks_can_be_reordered(self):
        self.assertEqual(dep.joint((3, 0.8, 4), (2, 0.5, 3), 4), (1, 0.4, 3))

    def test_loss_ties_and_regret(self):
        self.assertEqual(dep.loss(9, 10, 10, 9), ("pass", 0, 1))
        self.assertEqual(dep.loss(4, 5, 10, 1), ("unresolved", 0.2, 0))
        self.assertEqual(dep.loss(4, 4, 10, 1), ("fail", 0.2, 0))
        with self.assertRaises(ValueError):
            dep.loss(5, 4, 10, 1)

    @unittest.skipUnless(os.getenv("TRIAGE_RAW"), "historical snapshot")
    def test_greedy_matching_on_all_historical_arms(self):
        # Check the closed form directly on unit slots without using its extrema.
        records, _ = dep.historical(Path(os.environ["TRIAGE_RAW"]))
        from itertools import groupby

        blocks = 0
        for _, items in groupby(
            records, lambda r: (r["rule"], r["cap"], r["id"], r["arm"])
        ):
            runs = [(int(v["single"]), int(v["dual"]), int(v["slots"])) for v in items]
            slots = [(a, b) for a, b, m in runs for _ in range(m)]
            matched = [0, 0]
            for pair in slots:
                for k in (0, 1):
                    if pair[k] > matched[k]:
                        matched[k] += 1
            covered = 0
            for a, b in reversed(slots):
                if 2 * len(slots) - a - b > covered:
                    covered += 1
            lo, _, hi = dep.bounds(runs)
            self.assertEqual((lo, hi), (len(slots) - covered, min(matched)))
            blocks += 1
        self.assertEqual(blocks, 72)

    def test_ordered_caps_and_fixed_denominator(self):
        results, decisions = dep.summarize(read(dep.SNAPSHOT))
        for policy in dep.POLICIES:
            for name in dep.names:
                subset = [r for r in results if r["id"] == name and r["rule"] == policy]
                for key in ["lower", "upper", "independent"]:
                    values = [r[key] for r in subset]
                    self.assertEqual(values, sorted(values))
        for row in decisions:
            self.assertGreaterEqual(row["max_regret_fail"], 0)
            self.assertGreaterEqual(row["max_regret_pass"], 0)
        with self.assertRaises(ValueError):
            dep.summarize(read(dep.SNAPSHOT)[1:])

    def test_loss_tables_and_chart(self):
        from xml.etree import ElementTree

        results, losses = dep.summarize(read(dep.SNAPSHOT))
        ElementTree.fromstring(dep.chart(results))
        with TemporaryDirectory() as tmp:
            for name, rows in (("loss.csv", losses),):
                path = Path(tmp) / name
                dep.save(path, rows)
                self.assertEqual(
                    path.read_bytes(), (ROOT / "docs/results" / name).read_bytes()
                )

    def test_public_run(self):
        with TemporaryDirectory() as tmp:
            out = Path(tmp) / "audit"
            dep.run(out)
            rows = read(out / "bounds.csv")
            self.assertEqual(len(rows), 36)
            self.assertTrue((out / "COMPLETE.json").is_file())
            for r in rows:
                self.assertLessEqual(float(r["lower"]), float(r["independent"]) + 1e-12)
                self.assertLessEqual(float(r["independent"]), float(r["upper"]) + 1e-12)
            self.assertEqual(len(read(out / "loss.csv")), 144)
            self.assertEqual(
                (out / "bounds.csv").read_bytes(),
                (ROOT / "docs/results/bounds.csv").read_bytes(),
            )
            self.assertEqual(
                (out / "bounds.svg").read_bytes(),
                (ROOT / "docs/bounds.svg").read_bytes(),
            )
            with self.assertRaises(FileExistsError):
                dep.run(out)

    @unittest.skipUnless(os.getenv("TRIAGE_RAW"), "historical snapshot")
    def test_historical_counts(self):
        with TemporaryDirectory() as tmp:
            out = Path(tmp) / "refit"
            dep.run(out, Path(os.environ["TRIAGE_RAW"]))
            self.assertEqual(
                (out / "bounds.csv").read_bytes(),
                (ROOT / "docs/results/bounds.csv").read_bytes(),
            )
