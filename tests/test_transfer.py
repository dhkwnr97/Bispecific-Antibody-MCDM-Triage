import unittest
from itertools import product

import numpy as np

from research.v014 import transfer as t


class Transfer(unittest.TestCase):
    def test_shared_and_random_effects(self):
        z = np.array([[1.0, 0.0], [0.0, 1.0], [2.0, -1.0]])
        y = np.array([80.0, 65.0, 86.0])
        groups = ["a", "a", "b"]
        design = np.column_stack((np.full(3, 2.0), z))
        local = np.column_stack((np.ones(3), z))
        full = np.column_stack(
            (design, *[local * (np.array(groups) == g)[:, None] for g in ("a", "b")])
        )
        test = np.column_stack((design, np.zeros((3, 6))))
        cov = np.linalg.inv(np.eye(full.shape[1]) + full.T @ full)
        mean = 70 + test @ cov @ full.T @ (y - 70)
        np.testing.assert_allclose(mean, t.predict(z, y, groups, z)["hierarchy"])
        contrast = np.array([0.5, 0.0, -0.5])
        m, s = t.contrast(z, y, groups, z, contrast, 1)
        var = (
            100
            * contrast
            @ (test @ cov @ test.T + local @ local.T + np.eye(3))
            @ contrast
        )
        self.assertAlmostEqual(m, contrast @ mean)
        self.assertAlmostEqual(s**2, var)
        self.assertEqual(t.contrast(z, y, groups, z, np.zeros(3), 1), (0.0, 0.0))

    def test_diagnostics(self):
        rows = list(t.checks())
        self.assertEqual(len(rows), 12)
        self.assertTrue(all(0 < r["probability"] < 1 for r in rows))
        self.assertEqual({r["n_train"] for r in rows if r["temp"] == 40}, {46})
        p = t.panels()
        for label in t.FAILURES:
            f = t.fold(p, label, 40, "both")
            for k in ("linear3", "hierarchy3", "gp3", "bnn3"):
                self.assertEqual(set(f[k]["picks"][0]), set(f["priority"]["picks"][0]))
        sweep = list(t.sweep())
        self.assertEqual(len(sweep), 2 * (3 + 2 + 9 + 7))
        self.assertEqual(sum(r["gain"] < 0 for r in sweep if r["temp"] == 40), 2)

    def test_linear_primal(self):
        z = np.array([[1.0, 0.0], [0.0, 1.0], [2.0, -1.0]])
        y = np.array([10.0, 45.0, 86.0])
        f = np.column_stack((np.full(3, 2.0), z))
        c = np.linalg.inv(np.eye(3) + f.T @ f)
        expected = 70 + f @ c @ f.T @ (y - 70)
        means = t.predict(z, y, ["a", "a", "b"], z)
        np.testing.assert_allclose(means["linear"], expected)
        np.testing.assert_allclose(
            t.predict(z, y, ["a", "a", "b"], z[::-1])["hierarchy"],
            means["hierarchy"][::-1],
        )
        for k in means:
            other = t.predict(z[::-1], y[::-1], ["b", "a", "a"], z)[k]
            np.testing.assert_allclose(means[k], other, atol=1e-10)

    def test_bnn_primal(self):
        z = np.array([[1.0, 0.0], [0.0, 1.0], [2.0, -1.0]])
        y = np.array([80.0, 65.0, 86.0])
        predictions = []
        weights = []
        for a in product([-1, 0, 1], repeat=2):
            if not any(a):
                continue
            for b in (-1, 0, 1):
                f = np.column_stack((np.full(3, 2.0), np.tanh(z @ a + b)))
                c = np.linalg.inv(np.eye(2) + f.T @ f)
                h = f.T @ ((y - 70) / 10)
                weights.append(np.sqrt(np.linalg.det(c)) * np.exp(0.5 * h @ c @ h))
                predictions.append(70 + f @ c @ f.T @ (y - 70))
        np.testing.assert_allclose(
            t.predict(z, y, ["a", "a", "b"], z)["bnn"],
            np.average(predictions, axis=0, weights=weights),
        )

    def test_training_exclusions(self):
        panels = t.panels()
        for label in panels:
            x, y, groups = t.training(panels, label, 40, "base")
            self.assertNotIn(label, groups)
            if label in t.LINKED:
                self.assertFalse(set(groups) & t.LINKED)
            self.assertEqual(x.shape, (len(y), 3))
        for name in t.FAILURES:
            self.assertFalse(set(t.training(panels, name, 40, "both")[2]) & t.FAILURES)
            self.assertEqual(t.training(panels, name, 40, "all2")[0].shape[1], 2)
            rows = t.fold(panels, name, 40, "all2")
            self.assertEqual(set(rows), {"linear2", "hierarchy2", "gp2", "bnn2"})
            self.assertGreater(
                rows["gp2"]["n_train"], len(t.training(panels, name, 40, "base")[1])
            )
        key = "mAb-scFvbiAb"
        a = t.fold(panels, key, 40, "base")
        self.assertAlmostEqual(a["reference"]["mean"], 46.429602, places=5)
        self.assertAlmostEqual(a["priority"]["mean"], 77.873253, places=5)
        for k in panels[key][1][40]:
            panels[key][1][40][k] = t.q(1)
        b = t.fold(panels, key, 40, "base")
        self.assertEqual(
            {k: v["picks"] for k, v in a.items()}, {k: v["picks"] for k, v in b.items()}
        )

    def test_missing_and_ties(self):
        p = t.panels()
        igg = t.fold(p, "IgG", 40, "base")
        self.assertNotIn("priority", igg)
        self.assertIn("bnn2", igg)
        self.assertNotIn("bnn3", igg)
        self.assertEqual(len(t.fold(p, "HzATNP", 40, "base")["sec"]["picks"]), 15)
        self.assertEqual(t.fold(p, "biAb_TNF", 40, "base"), {})
