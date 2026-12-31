"""Bound technical admission frequencies over all pairings of fixed empirical marginals."""

import argparse
from itertools import groupby, product
from pathlib import Path

import numpy as np

from .io import ROOT, checked, dump, output_path, read, save, sha, snapshot_path
from .study import caps, kd, names, refs, require

N = 2000
POLICIES = {**caps, "fixed_parent": caps["relative"]}
ARMS = ("PDL1", "HER2")
SNAPSHOT = ROOT / "docs" / "results" / "arms.csv"
DIGEST = "1b27cd6bdd450839ea6fbed8a4d7ac5e21dfe03483d087a51e5a91e81c2644c5"


def counts(x, y, t):
    """Count inclusive passes in sorted threshold slots and compress repeated counts."""
    x, y, t = (np.asarray(v, dtype=float) for v in (x, y, t))
    for v in (x, y, t):
        require(
            v.ndim == 1 and v.size == x.size > 0 and np.all(np.isfinite(v) & (v > 0)),
            "Expected equal nonempty vectors of positive finite values",
        )
    t = np.sort(t)
    a, b = [np.searchsorted(np.sort(v), t, side="right") for v in (x, y)]
    return [(int(i), int(j), len(list(g))) for (i, j), g in groupby(zip(a, b))]


def bounds(runs):
    """Return sharp joint-pass counts and the conditional-product probability.

    On a plateau the lower-bound constraint is tightest at the first slot.
    The upper-bound constraints are tightest at its last slot.
    """
    require(len(runs) > 0, "Empty count table")
    require(all(type(v) is int for row in runs for v in row), "Expected integer counts")
    n = sum(m for a, b, m in runs)
    lo, hi, total, start = 0, n, 0, 0
    prev_a = prev_b = 0
    for a, b, m in runs:
        require(m > 0 and prev_a <= a <= n and prev_b <= b <= n, "Invalid count run")
        lo = max(lo, a + b - n - start)
        start += m
        hi = min(hi, min(a, b) + n - start)
        total += a * b * m
        prev_a, prev_b = a, b
    require(
        lo * n**2 <= total <= hi * n**2, "Product probability outside matching bounds"
    )
    return lo, total / n**3, hi


def joint(first, second, n):
    """Intersect two arm events with unrestricted dependence between their blocks."""
    return (
        max(0, first[0] + second[0] - n),
        first[1] * second[1],
        min(first[2], second[2]),
    )


def loss(lo, hi, n, r):
    """Classify a technical pass event with false-pass loss r and missed-pass loss 1."""
    require(0 <= lo <= hi <= n and n > 0 and r > 0, "Invalid interval or loss")
    left = (1 + r) * lo - r * n
    right = (1 + r) * hi - r * n
    label = "pass" if left >= 0 else "fail" if right < 0 else "unresolved"
    return label, max(0, -left) / n, max(0, right) / n


def scenarios():
    for rule, limits in POLICIES.items():
        yield from product([rule], limits, names)


def historical(raw):
    """Compute local count runs and validate against the paired technical draws."""
    from .decision import parse
    from .measurement import refit

    for s in read(ROOT / "docs" / "study_inputs.csv"):
        checked(snapshot_path(raw, s["relative_path"]), s["sha256"])
    est, _, _ = refit(raw, parse(read(raw / "assays.csv")), np.random.default_rng(37))
    require(len(est) == 42, "Incomplete curve set")
    rows, paired = [], []
    for rule, cap, name in scenarios():
        events, arms = [], []
        for j, arm in enumerate(ARMS):
            k, z = kd[2 * j : 2 * j + 2]
            x, y = est[name, k][1:], est[name, z][1:]
            p = est[refs(name)[j], k]
            if rule == "absolute":
                t = np.full(N, cap)
            elif rule == "fixed_parent":
                t = np.full(N, cap * p[0])
            else:
                t = cap * p[1:]
            data = counts(x, y, t)
            rows.extend(
                dict(rule=rule, cap=cap, id=name, arm=arm, single=a, dual=b, slots=m)
                for a, b, m in data
            )
            arms.append(bounds(data))
            events.append((x <= t) & (y <= t))
        observed = np.count_nonzero(events[0] & events[1])
        low, _, high = joint(*arms, N)
        require(low <= observed <= high, "Original pairing excluded")
        paired.append(dict(rule=rule, cap=cap, id=name, paired_count=observed, n=N))
    return rows, paired


def aggregate(records):
    groups = {}
    for row in records:
        key = row["rule"], float(row["cap"]), row["id"], row["arm"]
        groups.setdefault(key, []).append(
            tuple(int(row[v]) for v in ("single", "dual", "slots"))
        )
    detail = []
    for rule, cap, name in scenarios():
        base = dict(rule=rule, cap=cap, id=name)
        blocks = []
        for arm in ARMS:
            runs = groups.pop((rule, cap, name, arm), [])
            require(sum(m for a, b, m in runs) == N, "Incomplete threshold slots")
            blocks.append(bounds(runs))
            lo, ind, hi = blocks[-1]
            detail.append(
                dict(**base, arm=arm, lower=lo / N, independent=ind, upper=hi / N)
            )
    require(not groups, "Unexpected count run")
    return detail


def summarize(records):
    """Reconstruct candidate bounds from the published arm-level summaries."""
    groups = {}
    for row in records:
        key = row["rule"], float(row["cap"]), row["id"], row["arm"]
        a, p, b = (float(row[col]) for col in ("lower", "independent", "upper"))
        lo, hi = round(a * N), round(b * N)
        require(
            key not in groups and 0 <= a <= p <= b <= 1 and lo / N == a and hi / N == b,
            "Invalid or duplicate arm",
        )
        groups[key] = lo, p, hi
    results, decisions = [], []
    for rule, cap, name in scenarios():
        base = dict(rule=rule, cap=cap, id=name)
        blocks = []
        for arm in ARMS:
            key = rule, cap, name, arm
            require(key in groups, "Missing arm")
            blocks.append(groups.pop(key))
        lo, ind, hi = joint(*blocks, N)
        require(
            lo / N - 1e-12 <= ind <= hi / N + 1e-12, "Inconsistent product benchmark"
        )
        results.append(
            dict(
                **base,
                n=N,
                lower=lo / N,
                independent=ind,
                upper=hi / N,
                width=(hi - lo) / N,
            )
        )
        for r in [1, 4, 9, 19]:
            status, rp, rf = loss(lo, hi, N, r)
            decisions.append(
                dict(
                    **base,
                    false_pass_loss=r,
                    cutoff=r / (1 + r),
                    robust_label=status,
                    max_regret_pass=rp,
                    max_regret_fail=rf,
                )
            )
    require(not groups, "Unexpected scenario")
    return results, decisions


def chart(results):
    """Compare sharp admission ranges on the same 0–100 percent axis."""
    lookup = {(r["rule"], r["cap"], r["id"]): r for r in results}
    parts = [
        '<svg xmlns="http://www.w3.org/2000/svg" width="1080" height="636" viewBox="0 0 1080 636" role="img" aria-labelledby="title desc">',
        '<title id="title">How strongly does the pairing of measurements affect eligibility?</title>',
        '<desc id="desc">Technical pass frequency ranges for selected gates. Diamonds show independent curves with a shared parent per arm. Thin gray lines fix the parent.</desc>',
        '<rect width="1080" height="636" rx="14" fill="#f6f8fb"/>',
        '<g font-family="Arial, Helvetica, sans-serif" fill="#122f49">',
    ]

    def label(x, y, s, size=16, color="#122f49", bold=400, anchor="start"):
        parts.append(
            f'<text x="{x}" y="{y}" font-size="{size}" font-weight="{bold}" text-anchor="{anchor}" fill="{color}">{s}</text>'
        )

    def line(x1, y1, x2, y2, c, w, style=""):
        parts.append(
            f'<line x1="{x1}" y1="{y1}" x2="{x2}" y2="{y2}" stroke="{c}" stroke-width="{w}" {style}/>'
        )

    def diamond(x, y):
        parts.append(
            f'<path d="M{x:.2f} {y - 7}l7 7 -7 7 -7 -7Z" fill="#142e48" stroke="white" stroke-width="1.4"/>'
        )

    label(32, 42, "When does the pairing of measurements matter?", 28, bold=700)
    label(
        32,
        72,
        "Technical pass frequency across all pairings of 2,000 resampled fits per curve",
        18,
    )
    line(32, 100, 64, 100, "#087c79", 9)
    label(78, 105, "Possible range", 16)
    diamond(266, 100)
    label(282, 105, "Independent curves", 16)
    line(494, 100, 526, 100, "#7b8797", 4)
    label(540, 105, "Parent held fixed", 16)
    line(765, 100, 805, 100, "#b45125", 2, 'stroke-dasharray="6 4"')
    label(817, 105, "90% example cutoff", 16)
    parts.append(
        '<rect x="20" y="128" width="1040" height="445" rx="10" fill="white"/>'
    )
    label(34, 159, "Gate", 15, bold=700)
    label(116, 159, "Format", 15, bold=700)
    label(860, 159, "Range (%)", 15, bold=700, anchor="middle")
    label(997, 159, "Indep. (%)", 15, bold=700, anchor="middle")
    for v in [0, 25, 50, 75, 100]:
        x = 250 + 5 * v
        label(x, 159, f"{v}%", 15, anchor="middle")
        line(x, 172, x, 558, "#d9e2ed", 1)
    line(700, 172, 700, 558, "#b45125", 2, 'stroke-dasharray="6 5"')
    row = 0
    for rule, cap, ids, tag in [
        ("absolute", 5, names[:2], "5 nM"),
        ("relative", 2, names, "2×"),
        ("relative", 1.5, names[2:], "1.5×"),
    ]:
        for i, name in enumerate(ids):
            y = 193 + 48 * row
            if i == 0:
                label(34, y + 5, tag, 17, bold=700)
                if row:
                    line(28, y - 23, 1052, y - 23, "#d9e2ed", 1)
            label(116, y + 5, name, 16)
            r = lookup[rule, cap, name]
            lower, upper, benchmark = (
                r[k] * 100 for k in ["lower", "upper", "independent"]
            )
            line(
                250 + 5 * lower,
                y,
                250 + 5 * upper,
                y,
                "#087c79",
                10,
                'stroke-linecap="round"',
            )
            diamond(250 + 5 * benchmark, y)
            if rule == "relative":
                f = lookup["fixed_parent", cap, name]
                line(
                    250 + 500 * f["lower"],
                    y + 12,
                    250 + 500 * f["upper"],
                    y + 12,
                    "#7b8797",
                    4,
                    'stroke-linecap="round"',
                )
            label(
                860, y + 5, f"{lower:.2f} – {upper:.2f}", 16, bold=700, anchor="middle"
            )
            label(997, y + 5, f"{benchmark:.2f}", 16, anchor="middle")
            row += 1
    label(
        32,
        598,
        "Each row represents one format at a fixed gate. Relative gates share one parental measurement within each arm.",
        15,
    )
    label(
        32,
        620,
        "The ranges describe sensitivity to dependence. The dashed line illustrates a 9-to-1 loss ratio.",
        15,
    )
    return "\n".join([*parts, "</g></svg>", ""])


def run(out, raw=None):
    out = output_path(out, raw, ROOT / "docs")
    out.mkdir(parents=True, exist_ok=False)
    checked(SNAPSHOT, DIGEST)
    if raw:
        rows, paired = historical(raw)
        save(out / SNAPSHOT.name, aggregate(rows))
        checked(out / SNAPSHOT.name, DIGEST)
        save(out / "paired.csv", paired)
    results, decisions = summarize(read(out / SNAPSHOT.name if raw else SNAPSHOT))
    save(out / "bounds.csv", results)
    save(out / "loss.csv", decisions)
    (out / "bounds.svg").write_text(chart(results), encoding="utf8", newline="\n")
    dump(
        out / "COMPLETE.json",
        dict(
            version="0.14.1",
            arms_sha256=DIGEST,
            refit=bool(raw),
            files={f.name: sha(f) for f in sorted(out.iterdir())},
        ),
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--raw", type=Path)
    run(**vars(parser.parse_args()))


if __name__ == "__main__":
    main()
