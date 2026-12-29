"""Propagate within-concentration FIDA variation through both selection policies."""

from collections import Counter, defaultdict

import numpy as np
from threadpoolctl import threadpool_limits

from . import decision, evidence
from .io import dump, save

FIELDS = dict(
    zip(
        ("PDL1DY490", "PDL1DY490HER2", "HER2DY490", "HER2DY490PDL1"),
        decision.KD,
        strict=True,
    )
)


def fit(points, draws, rng):
    """Return a point estimate followed by resampled apparent dissociation constants in nM."""
    levels = defaultdict(list)
    for x, y in points:
        if not np.isfinite([x, y]).all() or x < 0:
            raise ValueError("Invalid concentration or response")
        levels[x].append(y)
    if len(levels) < 4 or draws < 1:
        raise ValueError("Insufficient levels or draws")
    x = np.array(sorted(levels))
    groups = [levels[k] for k in x]
    means = np.column_stack(
        [
            np.r_[np.mean(g), rng.choice(g, size=(draws, len(g))).mean(axis=1)]
            for g in groups
        ]
    )
    # Profile out the intercept and positive amplitude by projection with equal weight per level.
    grid = np.geomspace(0.001, 2000.0, 1501)
    basis = x / (grid[:, None] + x)
    basis -= basis.mean(axis=1)[:, None]
    basis /= np.linalg.norm(basis, axis=1)[:, None]
    centered = means - means.mean(axis=1)[:, None]
    projection = centered @ basis.T
    idx = projection.argmax(axis=1)
    if (projection.max(axis=1) <= 0).any() or np.isin(idx, [0, len(grid) - 1]).any():
        raise ValueError("Non-increasing or boundary fit")
    # Interpolate the local maximum on the equally spaced log scale.
    left, mid, right = (projection[np.arange(len(idx)), idx + j] for j in (-1, 0, 1))
    delta = 0.5 * (left - right) / (left - 2 * mid + right)
    # The 1:1 apparent radius is (K + x) / (K / free + x / bound).
    # The half-response is K * bound / free, so convert back to K.
    half = grid[idx] * (grid[1] / grid[0]) ** delta
    frac = x / (half[:, None] + x)
    diff = frac - frac.mean(axis=1)[:, None]
    amplitude = (diff * centered).sum(axis=1) / (diff**2).sum(axis=1)
    free = means.mean(axis=1) - frac.mean(axis=1) * amplitude
    if not (free > 0).all() or not (amplitude > 0).all():
        raise ValueError("Invalid fitted radii")
    return half * free / (free + amplitude)


def replay(rows, estimates, mode):
    """Reuse the same parent draw for every candidate in a panel."""
    panel = {r["id"]: r.copy() for r in rows}
    observed = sorted(decision.evaluate(rows, mode)["selected"])
    sets = Counter()
    for i in range(len(next(iter(estimates.values())))):
        for (key, col), values in estimates.items():
            panel[key][col] = float(values[i])
        chosen = sorted(decision.evaluate(panel.values(), mode)["selected"])
        if i == 0:
            refit = chosen
        else:
            sets["|".join(chosen) or "empty"] += 1
    return dict(
        published=observed,
        refit=refit,
        matching=sets["|".join(observed) or "empty"],
        sets=dict(sets),
    )


def run(raw, out, rows, draws=2000, seed=37):
    published = {
        (key, col): r[col]
        for key, r in decision.parse(rows).items()
        for col in decision.KD
        if r[col] is not None
    }
    rng = np.random.default_rng(seed)
    estimates = {}
    audit = []
    with threadpool_limits(limits=1, user_api="blas"):
        for name, label, points in evidence.curves(raw):
            field = FIELDS[name.removeprefix("FIDA_affinity_").removesuffix(".xlsx")]
            key = (
                label.replace("α", "")
                .replace("PD-L1", "PDL1")
                .replace("-IgG", "")
                .replace("-sdAb-Fc", "-sdFc")
            )
            pair = key, field
            if pair not in published or pair in estimates:
                raise ValueError("Unexpected or duplicate curve")
            values = estimates[pair] = fit(points, draws, rng)
            lo, hi = np.quantile(values[1:], [0.025, 0.975])
            audit.append(
                dict(
                    id=key,
                    field=field,
                    published_nM=published[pair],
                    refit_nM=values[0],
                    low_nM=lo,
                    high_nM=hi,
                    fold_error=max(
                        values[0] / published[pair], published[pair] / values[0]
                    ),
                )
            )
    if estimates.keys() != published.keys() or len(estimates) != 42:
        raise ValueError("Incomplete curve panel")
    save(out / "fida_refits.csv", audit)
    summary = dict(
        draws=draws,
        seed=seed,
        curves=len(audit),
        within_half_unit=sum(
            int(abs(r["refit_nM"] - r["published_nM"]) <= 0.05) for r in audit
        ),
        max_abs_error_nM=float(
            max(abs(r["refit_nM"] - r["published_nM"]) for r in audit)
        ),
        median_fold_error=float(np.median([r["fold_error"] for r in audit])),
    )
    anchored = {
        pair: published[pair] * (values / values[0])
        for pair, values in estimates.items()
    }
    for mode in ("absolute", "relative"):
        summary[mode] = replay(rows, estimates, mode)
        summary[mode]["anchored"] = replay(rows, anchored, mode)
    dump(out / "repeatability.json", summary)
    return summary
