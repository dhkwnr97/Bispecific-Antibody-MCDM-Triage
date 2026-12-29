"""Two independent gate policies with a two-slot budget. No inferred assay values."""

import math
from collections import Counter
from itertools import product

from .io import ROOT, read, save

FIELDS = "id yield_mg_L ce_monomer_pct sec_agg_pct tm1_C agg_onset_C pd_alone_nM pd_with_her_nM her_alone_nM her_with_pd_nM".split()
KD = FIELDS[-4:]
PARENTS = ["PDL1", "PDL1-sdFc", "HER2", "HER2-sdFc"]
FORMATS = ["NHC", "CHC", "NLC", "CLC", "CHC-CLC"]
IDS = PARENTS + [f"{f}-{p}" for p in ("PDL1", "HER2") for f in FORMATS]


def demo():
    """Entirely fictional values for CI. Fixed IDs exercise the same schema."""
    rows = []
    for i, name in enumerate(IDS):
        values = [name, 50 + i, 97, 1, 70, 76, 2, 2, 2, 2]
        if i < 4:
            values[-4:] = [None] * 4
            values[6 if i < 2 else 8] = [4, 1, 1, 8][i]
        elif i < 9:
            values[-4:] = [4, 4, 9, 10]
        else:
            values[-4:] = [3, 3, 4 if i == 9 else 5, 3]
        if i >= 4 and (i - 4) % 5 >= 2:
            values[1] = 25
        if i == 13:
            values[6] = None
        rows.append(
            dict(
                zip(FIELDS, ("" if v is None else str(v) for v in values), strict=True)
            )
        )
    return rows


def parse(rows):
    parsed = {}
    for r in rows:
        if set(r) != set(FIELDS) or r["id"] not in IDS or r["id"] in parsed:
            raise ValueError("schema or identifier")
        data = {}
        for key in FIELDS[1:]:
            if r[key] is None:
                raise ValueError("truncated row")
            v = None if r[key] == "" else float(r[key])
            if v is not None and (
                not math.isfinite(v)
                or (key in KD and v <= 0)
                or (key.endswith("_pct") and not 0 <= v <= 100)
                or (key == FIELDS[1] and v < 0)
            ):
                raise ValueError("range " + key)
            data[key] = v
        parsed[r["id"]] = data
    return parsed


def dominates(a, b):
    return all(x >= y for x, y in zip(a, b, strict=True)) and any(
        x > y for x, y in zip(a, b, strict=True)
    )


def evaluate(
    rows, mode="absolute", cap=None, sec=2, ce=95, yld=40, weights=(1, 1, 1, 1)
):
    if mode not in ("absolute", "relative"):
        raise ValueError("mode")
    if cap is None:
        cap = 5 if mode == "absolute" else 2
    if (
        not all(map(math.isfinite, (cap, sec, ce, yld)))
        or min(cap, sec, yld) <= 0
        or not 0 <= ce < 100
        or sec > 100
    ):
        raise ValueError("limits")
    if (
        len(weights) != 4
        or not all(math.isfinite(w) and w >= 0 for w in weights)
        or sum(weights) <= 0
    ):
        raise ValueError("weights")
    panel = parse(rows)
    info = {}
    axes = {}
    for key, x in sorted(panel.items()):
        if key in PARENTS:
            continue
        refs = ("PDL1", "HER2-sdFc") if key.endswith("-PDL1") else ("PDL1-sdFc", "HER2")
        base = [
            panel.get(name, {}).get(col)
            for name, col in zip(refs, KD[::2])
            for _ in range(2)
        ]
        vals = [x[k] for k in KD]
        peak = max(vals) if None not in vals else None
        fold = (
            max(a / b for a, b in zip(vals, base)) if None not in vals + base else None
        )
        target = peak if mode == "absolute" else fold
        y, c, s = (x[k] for k in FIELDS[1:4])
        flags = [
            k
            for k, bad in [
                ("yield", y is None or y < yld),
                ("CE", c is None or c < ce),
                ("SEC", s is None or s > sec),
                ("incomplete", peak is None),
                ("reference", mode == "relative" and None in base),
                (mode, target is not None and target > cap),
            ]
            if bad
        ]
        score = None
        if not flags:
            # Bounded margins against pre-specified gates, independent of the other candidates.
            axes[key] = (
                1 - yld / y,
                (c - ce) / (100 - ce),
                1 - s / sec,
                1 - target / cap,
            )
            score = sum(w * a for w, a in zip(weights, axes[key])) / sum(weights)
        info[key] = dict(
            id=key,
            max_nM=peak,
            max_fold=fold,
            flags="|".join(flags) or "pass",
            score=score,
        )
    front = sorted(
        k for k, v in axes.items() if not any(dominates(u, v) for u in axes.values())
    )
    ordered = sorted(axes, key=lambda k: (k not in front, -info[k]["score"], k))
    for k, v in info.items():
        v.update(front=k in front, selected=k in ordered[:2])
    return dict(
        eligible=sorted(axes),
        front=front,
        selected=ordered[:2],
        details=list(info.values()),
    )


def analyze(panel, out, frozen=False):
    if set(parse(panel)) != set(IDS):
        raise ValueError("Incomplete panel")
    result = {"legacy_checked": 0}
    sensitivity = []
    counts = []
    for mode, limits in [("absolute", (4, 5, 25)), ("relative", (1.5, 2, 3))]:
        summary = evaluate(panel, mode)
        save(out / (mode + "_policy.csv"), summary.pop("details"))
        result[mode] = summary
        for cap, sec, ce, y in product(limits, (1, 2, 3), (90, 95, 97), (30, 40, 60)):
            v = evaluate(panel, mode, cap, sec, ce, y)
            sensitivity.append(
                dict(
                    mode=mode,
                    cap=cap,
                    sec=sec,
                    ce=ce,
                    min_yield=y,
                    eligible="|".join(v["eligible"]),
                    selected="|".join(v["selected"]),
                )
            )
        # Vary preferences under both a strict policy and an expanded feasible set.
        for cap in limits[1:]:
            first = Counter()
            chosen = Counter()
            n = 0
            for w in product(range(1, 8), repeat=4):
                if sum(w) != 10:
                    continue
                ranked = evaluate(panel, mode, cap, weights=w)["selected"]
                if ranked:
                    first[ranked[0]] += 1
                chosen.update(ranked)
                n += 1
            for key in IDS[4:]:
                counts.append(
                    dict(
                        mode=mode,
                        cap=cap,
                        id=key,
                        settings=n,
                        first=first[key],
                        top2=chosen[key],
                    )
                )
    if frozen:
        for mode, file in [("relative", "sensitivity"), ("absolute", "absolute")]:
            oracle = read(ROOT / "legacy/results" / (file + ".csv"))
            if len(oracle) != (81 if mode == "relative" else 6):
                raise ValueError("Incomplete oracle")
            for r in oracle:
                params = [
                    float(r[k]) for k in list(r)[: 4 if mode == "relative" else 1]
                ]
                if evaluate(panel, mode, *params)["eligible"] != sorted(
                    filter(None, r["ids"].split("|"))
                ):
                    raise ValueError("Regression against v0.1.0")
                result["legacy_checked"] += 1
    result["both"] = sorted(
        set(result["absolute"]["eligible"]) & set(result["relative"]["eligible"])
    )
    result["grid"] = len(sensitivity)
    save(out / "gate_grid.csv", sensitivity)
    save(out / "weights.csv", counts)
    return result
