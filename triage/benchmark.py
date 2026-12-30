"""Enumerate within-panel alternatives for the frozen v0.13.0 stability audit."""

import argparse
import json
from fractions import Fraction
from itertools import combinations, product
from math import comb
from pathlib import Path

from .io import checked, dump, output_path, read, save, sha
from .panel import require
from .stability import DATA, POLICY, TARGET, outcomes, select


def choices(scores, k):
    """Return the ID-tiebroken list first and every alternative at the cutoff."""
    require(0 < k <= len(scores), "Invalid filled budget")
    ids = sorted(scores, key=lambda name: (-scores[name], name))
    cut = scores[ids[k - 1]]
    fixed = tuple(i for i in ids if scores[i] > cut)
    tied = [i for i in ids if scores[i] == cut]
    return [fixed + x for x in combinations(tied, k - len(fixed))]


def bounds(left, right, y):
    """Sharp bounds on mean(left) minus mean(right). Empty right means zero."""
    lo = hi = Fraction(0)
    for i in set(left) | set(right):
        weight = (Fraction(1, len(left)) if i in left else 0) - (
            Fraction(1, len(right)) if i in right else 0
        )
        if y[i] is None:
            lo += min(0, 100 * weight)
            hi += max(0, 100 * weight)
        else:
            lo += weight * y[i]
            hi += weight * y[i]
    return lo, hi


def interval(row, name, pair):
    for suffix, x in zip(("_lo", "_hi"), pair, strict=True):
        row[name + suffix] = round(float(x), 6) if x is not None else None


def alternative(row, rule, lists, reference, y):
    row[rule] = "|".join(lists[0]) if lists else None
    row[rule + "_options"] = len(lists)
    interval(row, rule, bounds(lists[0], (), y) if lists else (None, None))
    if rule == "mcdm":
        return
    interval(
        row,
        "vs_" + rule,
        bounds(reference[0], lists[0], y) if reference else (None, None),
    )
    all_diffs = [bounds(a, b, y) for a, b in product(reference, lists)]
    interval(
        row,
        "ties_vs_" + rule,
        (min(x for x, _ in all_diffs), max(x for _, x in all_diffs))
        if all_diffs
        else (None, None),
    )


def utility(s, t):
    return (min(1, s / 5) + min(1, t / 20)) / 2


def envelope(primary, sec_radius, tagg_radius):
    """Sharp individual membership under a rectangular perturbation set."""
    require(set(primary) == TARGET, "Use the complete biparatopic TNF panel")
    ds, dt = Fraction(sec_radius), Fraction(tagg_radius)
    require(min(ds, dt) >= 0, "Radii must be nonnegative")

    def corner(i, direction):
        s = min(5, Fraction(primary[i]["sec_margin"]) + direction * ds)
        t = Fraction(primary[i]["tagg_margin"]) + direction * dt
        return utility(s, t) if min(s, t) >= 0 else None

    def selected(focus, direction):
        scores = {
            i: corner(i, direction if i == focus else -direction) for i in primary
        }
        eligible = [i for i in scores if scores[i] is not None]
        return focus in sorted(eligible, key=lambda i: (-scores[i], i))[:2]

    rows = []
    for i in sorted(primary):
        best, worst = selected(i, 1), selected(i, -1)
        require(best or not worst, "Inconsistent corner ordering")
        rows.append(
            dict(
                sec_pp=sec_radius,
                tagg_C=tagg_radius,
                id=i,
                status="always" if worst else "possible" if best else "never",
            )
        )
    return rows


def policies(early):
    """Construct every policy from early data alone."""
    by_id = {r["id"]: r for r in early}
    for label, panel in select(early).items():
        selected = tuple(panel["selected"])
        if not selected:
            continue
        complete = tuple(r["candidate_id"] for r in panel["rows"] if not r["missing"])
        eligible = tuple(
            r["candidate_id"] for r in panel["rows"] if r["status"] == "pass"
        )

        def scores(pool, key):
            return {i: Fraction(by_id[i][key + "_margin"]) for i in pool}

        sec, tagg = scores(eligible, "sec"), scores(eligible, "tagg")
        scores_mcdm = {i: utility(sec[i], tagg[i]) for i in eligible}
        k = len(selected)
        mcdm = choices(scores_mcdm, k)
        require(
            mcdm[0] == selected and (len(mcdm) > 1) == panel["boundary_tie"],
            "Policy mismatch",
        )
        pools = [("complete", complete, k), ("eligible", eligible, k)]
        if k < panel["budget"] <= len(complete):
            pools.append(("capacity", complete, panel["budget"]))
        for name, pool, size in pools:
            options = {key: choices(scores(pool, key), size) for key in ("sec", "tagg")}
            yield (
                dict(panel=label, pool=name, k=size),
                pool,
                eligible,
                mcdm if size == k else [],
                options,
            )


def compare(early, later):
    plans = list(policies(early))
    ys = outcomes(later)
    rows, detail = [], []
    for info, pool, eligible, mcdm, options in plans:
        for temp, y in ys.items():
            key = dict(**info, temp=temp)
            k = key["k"]
            cases = {ids: bounds(ids, (), y) for ids in combinations(pool, k)}
            n = len(cases)
            require(n == comb(len(pool), k), "Duplicate subset")
            expectation = bounds(pool, (), y)
            require(
                tuple(sum(pair[j] for pair in cases.values()) / n for j in (0, 1))
                == expectation,
                "Enumeration mismatch",
            )
            for ids, (lo, hi) in cases.items():
                detail.append(
                    dict(
                        **key,
                        ids="|".join(ids),
                        lo=round(float(lo), 6),
                        hi=round(float(hi), 6),
                    )
                )
            missing = sum(y[i] is None for i in pool)
            row = dict(**key, n=len(pool), missing=missing, subsets=n)
            alternative(row, "mcdm", mcdm, mcdm, y)
            for rule, lists in options.items():
                alternative(row, rule, lists, mcdm, y)
            interval(row, "uniform", expectation)
            interval(
                row, "vs_uniform", bounds(mcdm[0], pool, y) if mcdm else (None, None)
            )
            interval(
                row,
                "screening",
                bounds(eligible, pool, y)
                if info["pool"] == "complete"
                else (None, None),
            )
            interval(
                row, "ranking", bounds(mcdm[0], eligible, y) if mcdm else (None, None)
            )
            row["match_or_beat"] = None
            if mcdm and not missing:
                target = bounds(mcdm[0], (), y)[0]
                row["match_or_beat"] = sum(lo >= target for lo, _ in cases.values())
                require(
                    bounds(mcdm[0], pool, y)[0]
                    == bounds(mcdm[0], eligible, y)[0] + bounds(eligible, pool, y)[0],
                    "Contrast mismatch",
                )
            rows.append(row)
    return rows, detail


def replay(out):
    out = output_path(out)
    frozen = json.loads((DATA / "manifest.json").read_text())
    checked(POLICY, frozen["policy"])
    early = read(checked(DATA / "early.csv", frozen["early"]))
    checked(DATA / "decisions.csv", frozen["decisions"])
    primary = {r["id"]: r for r in early if r["id"] in TARGET}
    scenarios = product(("0", "1", "1.1", "2", "4.6", "5"), ("0", "1", "5", "6.1", "7"))
    save(
        out / "envelope.csv",
        (row for ds, dt in scenarios for row in envelope(primary, ds, dt)),
    )
    late = read(checked(DATA / "later.csv", frozen["later"]))
    rows, detail = compare(early, late)
    save(out / "benchmark.csv", rows)
    save(out / "subsets.csv", detail)
    dump(
        out / "benchmark.json",
        dict(
            source=frozen,
            envelope=sha(out / "envelope.csv"),
            comparisons=len(rows),
            subset_rows=len(detail),
            benchmark=sha(out / "benchmark.csv"),
            subsets=sha(out / "subsets.csv"),
            unfilled_panels=[
                name for name, p in select(early).items() if not p["selected"]
            ],
        ),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    replay(parser.parse_args().out)
