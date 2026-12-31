"""Retrospective format holdout with matched rows and fixed Gaussian priors."""

import argparse
from itertools import product
from pathlib import Path
from statistics import NormalDist

import numpy as np

from triage.benchmark import choices
from triage.io import output_path, read, save
from triage.panel import require
from triage.stability import DATA, MIXED, outcomes, select

from .audit import avg, eligible, envelope, num, q, shortlists, tier

LINKED = {"IgG", "scFv-scFv"}
FAILURES = {"biscFv", "mAb-scFvbiAb"}
CASES = ("base", "both", "pass", "noise5", "noise20", "all2")


def panels():
    tm = read(DATA / "tm1.csv")
    margins = {r["id"]: r["tm1_margin"] for r in tm}
    early = read(DATA / "early.csv")
    rows = {r["id"]: r for r in early}
    later = outcomes(read(DATA / "later.csv"))
    result = {}

    def plus(v, base):
        return q(v) + base if v else None

    for name, group in select(early).items():
        if name == MIXED:
            continue
        x = {}
        for row in group["rows"]:
            i = row["candidate_id"]
            x[i] = (
                plus(rows[i]["sec_margin"], 95),
                plus(rows[i]["tagg_margin"], 60),
                plus(margins[i], 60),
            )
        result[name] = (x, {temp: {i: v[i] for i in x} for temp, v in later.items()})
    ids = [i for x, _ in result.values() for i in x]
    require(
        len(ids) == len(tm) == len(set(ids)) == len(margins) == 70, "Panel mismatch"
    )
    return result


def features(v):
    return [float((n - a) / b) for n, a, b in zip(v, (95, 60, 60), (5, 10, 10))]


def training(data, label, temp, case):
    exclude = {label}
    if label in LINKED:
        exclude.update(LINKED)
    if case == "both":
        exclude.update(FAILURES)
    rows = []
    for group, (x, ys) in data.items():
        if group in exclude:
            continue
        for i, v in (eligible(x) if case == "pass" else x).items():
            inputs = v[:2] if case == "all2" else v
            if None not in inputs and ys[temp][i] is not None:
                rows.append((features(inputs), float(ys[temp][i]), group))
    z, y, groups = zip(*rows)
    return np.array(z), np.array(y), groups


def predict(z, y, groups, test, noise=1.0):
    """Return posterior means for an unseen group. Scores are ranking statistics."""
    n, d = z.shape
    target = (y - 70) / 10
    obs = np.eye(n) * noise**2

    def posterior(k, c):
        return 70 + 10 * c @ np.linalg.solve(k + obs, target)

    def rbf(a, b):
        return np.exp(-0.5 * np.sum((a[:, None, :] - b[None, :, :]) ** 2, axis=2))

    linear = 4 + z @ z.T
    cross = 4 + test @ z.T
    same = np.equal.outer(groups, groups)
    out = {
        "linear": posterior(linear, cross),
        "hierarchy": posterior(linear + same * (1 + z @ z.T), cross),
        "gp": posterior(4 + rbf(z, z), 4 + rbf(test, z)),
    }
    # Exact marginalization over a uniform prior on one hidden tanh unit.
    # Simultaneous sign flips have identical covariance and identical posterior mean.
    preds = []
    logmass = []
    for w in product((-1, 0, 1), repeat=d):
        if next((v for v in w if v), 0) != 1:
            continue
        for b in (-1, 0, 1):
            h = np.tanh(z @ w + b)
            k = 4 + np.outer(h, h) + obs
            alpha = np.linalg.solve(k, target)
            sign, ld = np.linalg.slogdet(k)
            require(sign == 1, "Invalid Gaussian covariance")
            logmass.append(-0.5 * (target @ alpha + ld))
            preds.append((4 + np.outer(np.tanh(test @ w + b), h)) @ alpha)
    out["bnn"] = 70 + 10 * np.average(
        preds, axis=0, weights=np.exp(logmass - np.max(logmass))
    )
    return out


def fold(data, label, temp, case):
    x, ys = data[label]
    g = eligible(x)
    if len(g) <= 2:
        return {}
    s = {
        "reference": shortlists(g, "score"),
        "sec": shortlists(g, "sec"),
        "tagg": shortlists(g, "tagg"),
    }
    complete = all(v[2] is not None for v in g.values())
    if complete:
        s["tm1"] = choices({i: v[2] for i, v in g.items()}, 2)
        s["priority"] = tier(g, 60)
    z, y, groups = training(data, label, temp, case)
    for d in [2, 3] if complete and case != "all2" else [2]:
        test = np.array([features(v[:d]) for v in g.values()])
        predictions = predict(
            z[:, :d], y, groups, test, {"noise5": 0.5, "noise20": 2.0}.get(case, 1.0)
        )
        for key, a in predictions.items():
            s[key + str(d)] = choices(dict(zip(g, np.round(a, 9), strict=True)), 2)
    # The held-out endpoint is used only after all shortlists have been formed.
    endpoint = ys[temp]
    result = {}
    for key, sets in s.items():
        if case == "all2" and not key.endswith("2"):
            continue
        diff = (
            envelope(sets, endpoint, s["reference"]) if key != "reference" else (0, 0)
        )
        result[key] = dict(
            picks=sets,
            mean=num(avg(sets, endpoint)),
            lo=num(diff[0]),
            hi=num(diff[1]),
            n_train=len(y) if key[-1].isdigit() else 0,
        )
    return result


def results():
    data = panels()
    for temp, case, name in product((40, 30), CASES, data):
        if case == "both" and name not in FAILURES:
            continue
        rows = fold(data, name, temp, case)
        for key, r in rows.items():
            yield dict(
                temp=temp,
                case=case,
                panel=name,
                method=key,
                n_train=r["n_train"],
                choices=len(r["picks"]),
                sets=";".join("|".join(s) for s in r["picks"]),
                monomer=r["mean"],
                delta_low=r["lo"],
                delta_high=r["hi"],
            )


def contrast(z, y, groups, test, c, noise):
    """Mean and predictive SD of a fixed shortlist difference for an unseen format."""
    require(abs(c.sum()) < 1e-12, "A mean contrast must sum to zero")
    gram = z @ z.T
    train = (
        4
        + gram
        + np.equal.outer(groups, groups) * (1 + gram)
        + noise**2 * np.eye(len(z))
    )
    cross = 4 + test @ z.T
    target = 5 + 2 * test @ test.T + noise**2 * np.eye(len(test))
    v = c @ cross
    coeff = np.linalg.solve(train, v)
    var = c @ target @ c - v @ coeff
    require(var >= -1e-10, "Invalid variance")
    return coeff @ (y - 70), 10 * np.sqrt(max(0.0, var))


def checks():
    data = panels()
    for temp, name, noise in product((40, 30), sorted(FAILURES), (0.5, 1.0, 2.0)):
        g = eligible(data[name][0])
        (proposed,) = tier(g, 60)
        (base,) = shortlists(g, "score")
        c = np.array([((i in proposed) - (i in base)) / 2 for i in g])
        z, y, groups = training(data, name, temp, "both")
        test = np.array([features(v) for v in g.values()])
        m, s = contrast(z, y, groups, test, c, noise)
        yield dict(
            temp=temp,
            panel=name,
            noise_pp=noise * 10,
            n_train=len(y),
            predicted_gain=num(m),
            predictive_sd=num(s),
            probability=num(NormalDist().cdf(m / s)),
            lo95=num(m - 1.95996398454 * s),
            hi95=num(m + 1.95996398454 * s),
        )


def sweep():
    from .audit import score

    for name, (x, ys) in panels().items():
        g = eligible(x)
        if len(g) <= 2 or any(v[2] is None for v in g.values()):
            continue
        for temp, y in ys.items():
            for k in range(1, len(g)):
                base, proposed = [
                    choices(
                        {i: score(v) + flag * (v[2] >= 60) for i, v in g.items()}, k
                    )
                    for flag in (0, 2)
                ]
                a, b = avg(base, y), avg(proposed, y)
                yield dict(
                    temp=temp,
                    panel=name,
                    budget=k,
                    reference=num(a),
                    priority=num(b),
                    gain=num(b - a),
                )


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=Path("local/transfer"))
    args = p.parse_args()
    out = output_path(args.out, DATA)
    out.mkdir(exist_ok=False, parents=True)
    for name, fn in [("transfer", results), ("contrast", checks), ("budget", sweep)]:
        save(out / (name + ".csv"), fn(), exclusive=True)


if __name__ == "__main__":
    main()
