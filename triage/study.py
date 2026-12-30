"""Fixed-scale decisions for the published HER2 x PD-L1 panel."""

import argparse
from itertools import combinations, product
from pathlib import Path

import numpy as np
from scipy.optimize import linprog

from . import decision
from .io import ROOT, checked, dump, output_path, read, save, sha

names = ["NHC-HER2", "CHC-HER2", "NHC-PDL1", "CHC-PDL1"]
labels = "ABCD"
kd = decision.KD
caps = {"absolute": (4, 5, 25), "relative": (1.5, 2, 3)}
weights = np.array([w for w in product(range(1, 8), repeat=4) if sum(w) == 10]) / 10


def require(test, reason):
    if not test:
        raise ValueError(reason)


def refs(name):
    return ("PDL1", "HER2-sdFc") if name.endswith("-PDL1") else ("PDL1-sdFc", "HER2")


def combine(states):
    return "fail" if "fail" in states else "unknown" if "unknown" in states else "pass"


def state(v, t, lower=False):
    if v is None:
        return "unknown"
    return "pass" if (v >= t if lower else v <= t) else "fail"


def classify(name, q, absolute, relative):
    status = dict(zip(decision.FIELDS[1:4], q, strict=True))
    quality = combine(q)
    return dict(
        id=name,
        **status,
        quality=quality,
        binding=absolute,
        parent_ratio=relative,
        absolute=combine([quality, absolute]),
        relative=combine([quality, relative]),
        joint=combine([quality, absolute, relative]),
    )


def admit(panel, name):
    """Keep known failures even if another arm or reference is missing."""
    row = panel[name]
    y, c, s = [row[k] for k in decision.FIELDS[1:4]]
    rel = []
    for j, k in enumerate(kd):
        parent = panel.get(refs(name)[j // 2], {}).get(kd[j - j % 2])
        value = row[k]
        rel.append(
            state(None if parent is None or value is None else value / parent, 2)
        )
    return classify(
        name,
        [state(y, 40, True), state(c, 95, True), state(s, 2)],
        combine([state(row[k], 5) for k in kd]),
        combine(rel),
    )


def reduce_panel(panel):
    """Export only margins, worst-case statistics and incomplete-field status."""
    result = []
    for name in decision.IDS[4:]:
        r = panel[name]
        y, c, s = [r[k] for k in decision.FIELDS[1:4]]
        a = [r[k] for k in kd]
        b = [panel[refs(name)[i // 2]][kd[i - i % 2]] for i in range(4)]
        result.append(
            dict(
                id=name,
                yield_margin=round(y - 40, 6),
                ce_margin=round(c - 95, 6),
                sec_margin=round(2 - s, 6),
                max_observed=max(x for x in a if x is not None),
                max_ratio=max(x / p for x, p in zip(a, b) if x is not None),
                observed=sum(x is not None for x in a),
            )
        )
    return result


def admissions(rows):
    for r in rows:

        def check(key, t):
            v = state(float(r[key]), t)
            return "unknown" if v == "pass" and int(r["observed"]) < 4 else v

        yield classify(
            r["id"],
            [state(float(r[f + "_margin"]), 0, True) for f in ("yield", "ce", "sec")],
            check("max_observed", 5),
            check("max_ratio", 2),
        )


def inputs(rows):
    idx = {r["id"]: r for r in rows}
    require(
        len(idx) == len(rows) == 10 and set(idx) == set(decision.IDS[4:]),
        "Incorrect panel",
    )
    q = np.array(
        [
            [
                40 + float(idx[n]["yield_margin"]),
                95 + float(idx[n]["ce_margin"]),
                2 - float(idx[n]["sec_margin"]),
            ]
            for n in names
        ]
    )
    return q, [
        np.array([float(idx[n][k]) for n in names])
        for k in ("max_observed", "max_ratio")
    ]


def decode(x):
    return "".join(c for j, c in enumerate(labels) if x & (1 << j)) or "empty"


def masks(score, ok):
    order = np.argsort(-np.where(ok, score, -np.inf), axis=-1, kind="stable")[..., :2]
    return (np.take_along_axis(ok, order, axis=-1) * (1 << order)).sum(axis=-1)


def axes(q, t, scale, shape="linear"):
    require(
        shape in ("linear", "log") and scale > 1 and (t > 0).all(),
        "Invalid utility arguments",
    )
    base = np.stack((1 - 40 / q[:, 0], (q[:, 1] - 95) / 5, 1 - q[:, 2] / 2), axis=-1)
    val = 1 - t / scale if shape == "linear" else 1 - np.log(t) / np.log(scale)
    return np.concatenate(
        [
            np.broadcast_to(np.clip(base, 0, 1), t.shape + (3,)),
            np.clip(val[..., None], 0, 1),
        ],
        axis=-1,
    )


def decompose(y, mode, scenario):
    # Orthogonal functional ANOVA of the one-hot unordered outcome under the
    # uniform product measure over draw index, threshold index and weight index.
    f = ["technical", "threshold", "weights"]
    components = {}
    for size in (1, 2, 3):
        for s in combinations(range(3), size):
            rem = tuple(i for i in range(3) if i not in s)
            between = sum((y == a).mean(axis=rem).var() for a in np.unique(y))
            comp = between - sum(v for u, v in components.items() if set(u) < set(s))
            require(comp > -1e-10, "Negative variance component")
            components[s] = max(0, comp)
    total = sum(components.values())
    require(
        abs(total - (1 - sum((y == a).mean() ** 2 for a in np.unique(y)))) < 1e-10,
        "Inconsistent variance sum",
    )
    return [
        dict(
            policy=mode,
            scope=scenario,
            disagreement=total,
            **{"+".join(f[i] for i in s): v for s, v in components.items()},
        )
    ]


def rank_range(u, i, floor):
    """Enumerate weak orderings with a common weight vector. Ties may break either way."""
    rivals = [j for j in range(len(u)) if j != i]
    attainable = []
    for pattern in product((-1, 1), repeat=len(rivals)):
        mat = (u[rivals] - u[i]) * np.array(pattern)[:, None]
        fit = linprog(
            np.zeros(4),
            A_ub=mat,
            b_ub=np.zeros(len(mat)),
            A_eq=[np.ones(4)],
            b_eq=[1],
            bounds=(floor, 1),
            method="highs",
        )
        require(fit.status in (0, 2), "Rank feasibility solver failed")
        if fit.success:
            attainable.append(1 + pattern.count(-1))
    return min(attainable), max(attainable)


def exact(u, admitted, mode, shape, floor):
    require(
        0 <= floor <= 0.25 and len(admitted) >= 2,
        "Need feasible weights and at least two admissions",
    )
    pairs = list(combinations(admitted, 2))
    U = np.array([u[list(pair)].sum(0) for pair in pairs])
    vertices = floor + np.eye(4) * (1 - 4 * floor)
    score = U @ vertices.T
    regret = (score.max(axis=0) - score).max(axis=1)
    counts = np.argmax(U @ weights.T, axis=0)
    for k, pair in enumerate(pairs):
        mat = U - U[k]
        result = linprog(
            [0.0] * 4,
            A_ub=mat,
            b_ub=np.zeros(len(mat)),
            A_eq=[[1.0] * 4],
            b_eq=[1.0],
            bounds=[(floor, 1)] * 4,
            method="highs",
        )
        require(result.status in (0, 2), "LP failed")
        if result.success:
            require((mat @ result.x).max() <= 1e-7, "Invalid solution")
        yield dict(
            policy=mode,
            shape=shape,
            min_weight=floor,
            pair="".join(labels[j] for j in pair),
            possible=int(result.success),
            necessary=int(regret[k] <= 1e-10),
            max_regret=regret[k],
            minimax=int(regret[k] <= min(regret) + 1e-10),
            grid84_wins_at_floor_0p1=sum(counts == k) if floor == 0.1 else "",
        )


def point_checks(q, values, out):
    ranks = []
    bounds = []
    boundary = []
    cf = []
    for (mode, limits), t in zip(caps.items(), values, strict=True):
        scale = limits[-1]
        for shape in ["linear", "log"]:
            v = axes(q, t, scale, shape)
            for floor in [0, 0.1]:
                eligible = np.flatnonzero(t <= scale)
                for i, j in enumerate(eligible):
                    lo, hi = rank_range(v[eligible], i, floor)
                    ranks.append(
                        dict(
                            policy=mode,
                            shape=shape,
                            min_weight=floor,
                            id=names[j],
                            best=lo,
                            worst=hi,
                        )
                    )
                bounds.extend(exact(v, np.where(t <= scale)[0], mode, shape, floor))
        utility = axes(q, t, scale).mean(-1)
        for c in [4, 5, 23, 25] if mode == "absolute" else limits:
            valid = t <= c
            # No Pareto ordering conflicts on the published four-row panel.
            legacy = axes(q, t, c).mean(-1)
            boundary.append(
                dict(
                    policy=mode,
                    cap=c,
                    admitted=decode(int(np.sum(valid * (1 << np.arange(4))))),
                    legacy=decode(masks(legacy, valid)),
                    fixed=decode(masks(utility, valid)),
                )
            )
        for c, s in [(limits[1], 2), (limits[0], 1)]:
            for j, n in enumerate(names):
                x, y = max(c, t[j]), max(s, q[j, 2])
                chosen = masks(utility, (t <= x) & (q[:, 2] <= y))
                cf.append(
                    dict(
                        policy=mode,
                        cap=c,
                        sec=s,
                        id=n,
                        cap_increase=x - c,
                        sec_increase_pp=y - s,
                        selected_after_relaxation=bool(chosen & (1 << j)),
                    )
                )
    save(out / "counterfactuals.csv", cf)
    save(out / "thresholds.csv", boundary)
    require(len(ranks) == 28, "Rank coverage")
    save(out / "ranks.csv", ranks)
    save(out / "pairs.csv", bounds)


def run(out, raw=None, external=None):
    if external and not raw:
        raise ValueError("External audit requires the original panel")
    out = output_path(out, raw, external, ROOT / "docs")
    out.mkdir(parents=True, exist_ok=False)
    summary = ROOT / "docs" / "panel.csv"
    checked(summary, "fb114e646c36a1f6f52d9f30ccce45b96789a9ef7aead78ef353c7d8cecf7c9e")
    rows = read(summary)
    gates = list(admissions(rows))
    require(
        {r["id"] for r in gates if r["quality"] == "pass"} == set(names),
        "Quality gate mismatch",
    )
    save(out / "eligibility.csv", gates)
    q, values = inputs(rows)
    point_checks(q, values, out)
    if raw:
        from .measurement import analyze

        analyze(raw, out, q, gates, values, external)
    dump(
        out / "COMPLETE.json",
        dict(
            version="0.13.0",
            refit=bool(raw),
            external=bool(external),
            panel=sha(summary),
            files={f.name: sha(f) for f in sorted(out.iterdir())},
        ),
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--raw", type=Path)
    parser.add_argument("--external", type=Path)
    run(**vars(parser.parse_args()))


if __name__ == "__main__":
    main()
