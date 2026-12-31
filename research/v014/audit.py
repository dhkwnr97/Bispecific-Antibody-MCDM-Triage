"""Research-only diagnostics. No parameters are fitted or written to the production policy."""

from fractions import Fraction as F
from itertools import combinations, product
from statistics import mean

from scipy.stats import kendalltau

from triage.benchmark import bounds, choices
from triage.io import read
from triage.panel import require
from triage.panel_audit import workbook
from triage.stability import DATA, DIGEST, MIXED, select


def q(x):
    return F(str(x)) if x is not None else None


def num(x):
    return None if x is None else round(float(x), 6)


def eligible(x, strict=False):
    return {
        i: v
        for i, v in x.items()
        if None not in v[:2] and v[1] >= 60 and (v[0] > 95 if strict else v[0] >= 95)
    }


def components(v):
    return min(F(1), (F(v[0]) - 95) / 5), min(F(1), (F(v[1]) - 60) / 20)


def score(v, w=F(1, 2)):
    s, t = components(v)
    return w * s + (1 - w) * t


def shortlists(g, rule, w=F(1, 2)):
    if not g:
        return []
    scores = {
        i: (score(v, w) if rule == "score" else v[{"sec": 0, "tagg": 1}[rule]])
        for i, v in g.items()
    }
    return choices(scores, min(2, len(g)))


def tier(g, limit):
    """Shadow comparison. A warning below the published Tm1 limit has priority over score."""
    if not g or any(v[2] is None for v in g.values()):
        return None
    return choices(
        {i: 2 * (v[2] >= limit) + score(v) for i, v in g.items()}, min(2, len(g))
    )


def possible(g):
    """All weight ratios and cutoff resolutions. Scores are affine in the SEC weight."""
    cuts = {F(0), F(1)}
    for v, u in combinations(g.values(), 2):
        a, b = components(v)
        c, d = components(u)
        denom = (a - c) - (b - d)
        if denom and 0 < (d - b) / denom < 1:
            cuts.add((d - b) / denom)
    points = sorted(cuts)
    cuts.update((a + b) / 2 for a, b in zip(points, points[1:]))
    return {tuple(sorted(pair)) for w in cuts for pair in shortlists(g, "score", w)}


def uncertain(x, radii, sec=0):
    """Individual membership over independent SEC and Tagg intervals, with all ties."""
    x = {i: v for i, v in x.items() if None not in v[:2]}
    require(q(sec) >= 0 and all(q(radii[i]) >= 0 for i in x), "Negative half width")

    def contains(name, d):
        altered = {
            i: (
                min(100, s + q(sec) * (d if i == name else -d)),
                t + q(radii[i]) * (d if i == name else -d),
                tm,
            )
            for i, (s, t, tm) in x.items()
        }
        return [name in ids for ids in shortlists(eligible(altered), "score")] or [
            False
        ]

    return sorted(i for i in x if all(contains(i, -1))), sorted(
        i for i in x if any(contains(i, 1))
    )


def avg(sets, y):
    if not sets or any(y[j] is None for ids in sets for j in ids):
        return None
    return mean(mean(y[j] for j in ids) for ids in sets)


def envelope(sets, y, ref=None):
    pairs = [bounds(a, b, y) for a, b in product(sets, ref or [()])]
    return min(a for a, b in pairs), max(b for a, b in pairs)


def diagnostics(x, y):
    """Exploratory diagnostics for non-overlapping Condado labels only."""
    g = eligible(x)
    if not g:
        return {}
    info = {"gate_range": list(map(num, envelope([tuple(g)], y, [tuple(x)])))}
    if len(g) <= 2:
        return info
    info["stress"] = {
        f"{s}/{t}": uncertain(x, dict.fromkeys(x, t), s)
        for s, t in [
            ("0.49", "0"),
            ("0.5", "0"),
            ("0", "1.99"),
            ("0", "2"),
            ("0.25", "1"),
        ]
    }
    if any(y[i] is None for i in g):
        return info
    info["drop_one"] = {}
    for i in g:
        h = {j: v for j, v in g.items() if j != i}
        info["drop_one"][i] = num(
            avg(shortlists(h, "score"), y) - mean(y[j] for j in h)
        )
    orders = {"score": {i: score(v) for i, v in g.items()}}
    first = choices(orders["score"], 1)
    original = choices(orders["score"], 2)
    free = avg([(i, j) for (i,) in first for j in g if i != j], y)
    info["free_second"] = num(free)
    info["second_contribution"] = num(avg(original, y) - free)
    info["best_of_two_minus_uniform"] = num(
        mean(max(y[i], y[j]) for i, j in original)
        - mean(max(y[i], y[j]) for i, j in combinations(g, 2))
    )
    if all(v[2] is not None for v in g.values()):
        orders["tm1"] = {i: v[2] for i, v in g.items()}
    info["pair_order"] = {}
    for name, values in orders.items():
        signs = [(values[i] - values[j]) * (y[i] - y[j]) for i, j in combinations(g, 2)]
        info["pair_order"][name] = [
            sum(z > 0 for z in signs),
            sum(z < 0 for z in signs),
            signs.count(0),
        ]
    info["budgets"] = {}
    for k in range(1, len(g)):
        chosen = choices(orders["score"], k)
        m = avg(chosen, y)
        pool = [mean(y[i] for i in ids) for ids in combinations(g, k)]
        info["budgets"][str(k)] = dict(
            total=len(pool),
            choices=len(chosen),
            better=sum(v > m for v in pool),
            worse=sum(v < m for v in pool),
            vs_uniform=num(m - mean(pool)),
        )
    return info


def analyze(x, y, strict=False, *, locked=False):
    g = eligible(x, strict)
    result = dict(
        n=len(x), eligible=len(g), k=min(2, len(g)), pairs=len(g) * (len(g) - 1) // 2
    )
    if not g:
        return result
    methods = {k: shortlists(g, k) for k in ("score", "sec", "tagg")}
    if not locked and all(v[2] is not None for v in g.values()):
        methods["tm1"] = choices({i: v[2] for i, v in g.items()}, min(2, len(g)))
    main = methods["score"]
    if not locked:
        choices_w = possible(g)
        result["weight_sets"] = len(choices_w)
        result["weight_span"] = list(map(num, envelope(choices_w, y)))
        methods.update(tier60=tier(g, 60), tier55=tier(g, 55))
    result["uniform"] = num(avg([tuple(g)], y))
    result["vs_uniform_range"] = list(map(num, envelope(main, y, [tuple(g)])))
    diff = (
        avg(main, y) - avg([tuple(g)], y) if all(y[i] is not None for i in g) else None
    )
    result["vs_uniform"] = num(diff)
    result["unstable_cutoff"] = len(main) > 1
    result["strict_dominance"] = len(g) > 2 and all(
        g[i][0] > g[j][0] and g[i][1] > g[j][1]
        for i in main[0]
        for j in g
        if j not in main[0]
    )
    for name, sets in methods.items():
        result[name + "_mean"] = num(avg(sets, y))
        result[name + "_options"] = len(sets) if sets else 0
        result[name + "_ids"] = list(sets[0]) if sets and len(sets) == 1 else None
        if sets:
            result[name + "_range"] = list(map(num, envelope(sets, y)))
            result["score_minus_" + name] = (
                list(map(num, envelope(main, y, sets))) if name != "score" else [0, 0]
            )
    return result


def condado(raw):
    rows = workbook(raw, "Dataset_S2_Assay_Results.xlsx", DIGEST, 3, 75)
    a = {f"Var{r[1]}": r for r in rows}
    panels = select(read(DATA / "early.csv"))
    result = {}
    parts = {}
    thermal = {}
    for label, p in panels.items():
        if label == MIXED:
            continue
        ids = [r["candidate_id"] for r in p["rows"]]
        early = {i: tuple(q(a[i][j]) for j in (8, 22, 3)) for i in ids}
        g = eligible(early)
        require(
            set(g) == {r["candidate_id"] for r in p["rows"] if r["status"] == "pass"},
            "Gate mismatch",
        )
        require(
            list((shortlists(g, "score") or [()])[0]) == p["selected"],
            "Selection mismatch",
        )
        outputs = {}
        thermal[label] = {}
        for temperature, j in [(40, 21), (30, 20)]:
            outputs[temperature] = {i: q(a[i][j]) for i in ids}
            high, low = (15, 16) if temperature == 40 else (17, 18)
            observed = [
                a[i] for i in ids if all(a[i][c] is not None for c in (3, j, high, low))
            ]
            tau = {"n": len(observed)}
            for name, c in [("monomer", j), ("lmw", low), ("hmw", high)]:
                xs = [r[3] for r in observed]
                ys = [r[c] for r in observed]
                tau[name] = (
                    num(kendalltau(xs, ys, variant="b").statistic)
                    if len(xs) >= 3 and min(len(set(xs)), len(set(ys))) >= 2
                    else None
                )
            thermal[label][str(temperature)] = tau
            if len(g) <= 2 or not all(a[i][j] is not None for i in g):
                continue
            key = f"{label}-{temperature}"
            chosen = shortlists(g, "score")
            other = [tuple(i for i in g if i not in pair) for pair in chosen]
            measures = {}
            for k, c in [("monomer", j), ("HMW", high), ("LMW", low)]:
                y = {i: q(a[i][c]) for i in g}
                first = avg(chosen, y)
                rest = avg(other, y)
                measures[k] = [
                    num(first),
                    num(rest),
                    num(first - rest),
                    num(first - mean(y.values())),
                ]
            require(
                abs(sum(values[2] for values in measures.values())) < 2e-6,
                "Component balance",
            )
            parts[key] = measures
        result[label] = (early, outputs)
    xt = [r[8] + r[7] for r in rows if r[8] is not None and r[7] is not None]
    return result, dict(
        thermal=thermal,
        paired_tagg=sum(
            a[f"Var{i}"][22] == a[f"Var{i + 53}"][22] for i in range(10, 21)
        ),
        t0_pairs=len(xt),
        sum_above_101=sum(v > 101 for v in xt),
        max_sum=num(max(xt)),
        parts=parts,
    )


def development(raw):
    panels, meta = condado(raw)
    return dict(
        meta=meta,
        panels={
            name: {str(t): analyze(x, y) for t, y in ys.items()}
            for name, (x, ys) in panels.items()
        },
        diagnostic={
            name: {str(t): diagnostics(x, y) for t, y in ys.items()}
            for name, (x, ys) in panels.items()
        },
        strict={
            name: analyze(x, ys[40], True)
            for name, (x, ys) in panels.items()
            if any(v[0] == 95 for v in x.values())
        },
    )
