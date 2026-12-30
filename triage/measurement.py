"""Historical uncertainty analysis, independent from the legacy replay."""

import json
from collections import Counter

import numpy as np
from openpyxl import load_workbook
from threadpoolctl import threadpool_limits

from . import decision, evidence, uncertainty
from .io import ROOT, checked, read, save, snapshot_path
from .study import (
    admit,
    axes,
    decode,
    decompose,
    inputs,
    kd,
    masks,
    names,
    reduce_panel,
    refs,
    require,
    weights,
)

N = 2000


def norm(s):
    return (
        s.replace(" ", "-")
        .replace("\u03b1", "")
        .replace("PD-L1", "PDL1")
        .replace("-IgG", "")
        .replace("-sdAb-Fc", "-sdFc")
    )


def metrics(d):
    A = np.stack([[d[n, k] for k in kd] for n in names], axis=0)
    B = np.stack([[d[r, k] for r, k in zip(refs(n), kd[::2])] for n in names], axis=0)
    return A.max(axis=1).T, (A / B.repeat(2, axis=1)).max(axis=1).T


def refit(raw, panel, rng):
    """Fit archived curves in their original order for both sensitivity analyses."""
    est, diagnostics, omitted = {}, [], {}
    with threadpool_limits(limits=1, user_api="blas"):
        for file, label, points in evidence.curves(raw):
            field = uncertainty.FIELDS[
                file.removeprefix("FIDA_affinity_").removesuffix(".xlsx")
            ]
            key = norm(label)
            require(
                (key, field) not in est and panel[key][field] is not None,
                "Duplicate or unmatched affinity curve",
            )
            fit = uncertainty.fit(points, N, rng)
            est[key, field] = fit
            lev = Counter(x for x, y in points)
            loo = []
            for x in sorted(lev):
                v = uncertainty.fit(
                    [(t, y) for t, y in points if t != x], 1, np.random.default_rng(37)
                )[0]
                omitted[key, field, x] = v
                loo.append((abs(np.log2(v / fit[0])), x, v))
            shift, removed, v = max(loo)
            diagnostics.append(
                dict(
                    id=key,
                    field=field,
                    levels=len(lev),
                    readings=len(points),
                    min_per_level=min(lev.values()),
                    max_per_level=max(lev.values()),
                    refit_nM=fit[0],
                    loo_min_nM=min(b[2] for b in loo),
                    loo_max_nM=max(b[2] for b in loo),
                    most_influential_level_nM=removed,
                    at_omission_nM=v,
                )
            )
    return est, diagnostics, omitted


def analyze(raw, out, q, gates, values, external=None):
    """Match all published results before emitting the additional statistics."""

    def write(name, records):
        save(out / (name + ".csv"), records)

    snapshot = read(ROOT / "docs" / "study_inputs.csv")
    for record in snapshot:
        checked(snapshot_path(raw, record["relative_path"]), record["sha256"])
    rows = read(raw / "assays.csv")
    panel = decision.parse(rows)
    require(set(panel) == set(decision.IDS), "Unexpected IDs")
    require([admit(panel, n) for n in decision.IDS[4:]] == gates, "Admission mismatch")
    q0, v0 = inputs(reduce_panel(panel))
    require(np.allclose(q0, q) and np.allclose(v0, values), "Input summaries changed")
    rng = np.random.default_rng(37)
    est, diagnostics, omitted = refit(raw, panel, rng)
    write("refits", diagnostics)
    require(len(est) == 42, "Expected 42 fits")
    old = json.loads((ROOT / "docs/repeatability.json").read_text())
    for m in ["absolute", "relative"]:
        require(
            uncertainty.replay(rows, est, m)["sets"] == old[m]["sets"],
            "Published bootstrap outcomes changed",
        )

    sizing = snapshot_path(
        raw, "Madsen.et.al.2023.mAbs/Raw_data/FIDA_complex_sizing.xlsx"
    )
    wb = load_workbook(sizing, read_only=True, data_only=True)
    size = {}
    for line in list(wb["Data"].values)[2:]:
        name = norm(line[0])
        for a, idx in [("PDL1", 1), ("HER2", 5)]:
            single, sd1, dual, sd2 = line[idx : idx + 4]
            size[name, a] = dict(
                id=name,
                indicator=a,
                alone_nm=single,
                STD_alone_nm=sd1,
                with_other_nm=dual,
                STD_with_other_nm=sd2,
                delta_Rh_nm=dual - single,
            )
    wb.close()
    require(len(size) == 30, "Expected 30 sizing contrasts")
    write("sizing", size.values())
    contrasts = []
    for name in decision.IDS[4:]:
        for a, j, parent in zip(("PDL1", "HER2"), (0, 2), refs(name)):
            if (name, kd[j]) not in est:
                continue
            a0 = est[name, kd[j]]
            a1 = est[name, kd[j + 1]]
            ref = est[parent, kd[j]]
            ratio = a1 / a0
            lo, hi = np.quantile(ratio[1:], [0.025, 0.975])
            contrasts.append(
                dict(
                    id=name,
                    indicator=a,
                    parent=parent,
                    alone_nM=a0[0],
                    with_other_nM=a1[0],
                    parent_nM=ref[0],
                    baseline_fold=a0[0] / ref[0],
                    conditional_fold=ratio[0],
                    low=lo,
                    high=hi,
                    log2_shift=np.log2(ratio[0]),
                    fraction_above_one=np.mean(ratio[1:] > 1),
                    combined_fold=a1[0] / ref[0],
                    reported_fold=panel[name][kd[j + 1]] / panel[name][kd[j]],
                    delta_Rh_nm=size[name, a]["delta_Rh_nm"],
                )
            )
    require(len(contrasts) == 19, "Expected 19 conditional shifts")
    write("contrasts", contrasts)
    paired = []
    for rec in contrasts:
        key = rec["id"]
        j = 0 if rec["indicator"] == "PDL1" else 2
        common = sorted(
            {x for n, f, x in omitted if n == key and f == kd[j]}
            & {x for n, f, x in omitted if n == key and f == kd[j + 1]}
        )
        ratios = [omitted[key, kd[j + 1], x] / omitted[key, kd[j], x] for x in common]
        paired.append(
            dict(
                id=key,
                indicator=rec["indicator"],
                n_common=len(common),
                min_shift=min(ratios),
                max_shift=max(ratios),
                min_at_nM=common[np.argmin(ratios)],
                max_at_nM=common[np.argmax(ratios)],
            )
        )
    write("matched_omission", paired)
    joint = []
    for key in decision.IDS[4:]:
        if (key, kd[0]) not in est:
            continue
        rp = est[key, kd[1]] / est[key, kd[0]]
        rh = est[key, kd[3]] / est[key, kd[2]]
        ratio = rp / rh
        lo, hi = np.quantile(ratio[1:], [0.025, 0.975])
        joint.append(
            dict(
                id=key,
                ratio_of_ratios=ratio[0],
                low=lo,
                high=hi,
                log2_ratio=np.log2(ratio[0]),
                fraction_above_one=np.mean(ratio[1:] > 1),
            )
        )
    write("directional_contrast", joint)

    def legacy(d):
        # Direct v0.9 replay includes the Pareto-first rule.
        ret = []
        for mode in ["absolute", "relative"]:
            part = {r["id"]: r.copy() for r in rows}
            arr = []
            for j in range(1, N + 1):
                for (n, k), v in d.items():
                    part[n][k] = v[j]
                arr.append(
                    sum(
                        1 << names.index(n)
                        for n in decision.evaluate(part.values(), mode)["selected"]
                    )
                )
            ret.append(np.array(arr))
        return np.array(ret)

    baseline = legacy(est)
    focus = [pair for pair in est if pair[0] in names + decision.PARENTS]

    def fast(t, cap):
        # Vectorized Pareto-first v0.9.0, equivalent on this four-row quality subset.
        u = axes(q, t, cap)
        ok = t <= cap
        dom = (u[..., :, None, :] >= u[..., None, :, :]).all(-1) & (
            u[..., :, None, :] > u[..., None, :, :]
        ).any(-1)
        front = ~(dom & ok[..., :, None]).any(-2)
        return masks(u.mean(-1) + front * 2, ok)

    def both(d):
        a, b = metrics(d)
        return np.stack([fast(a[1:], 5), fast(b[1:], 2)])

    require(
        np.array_equal(both(est), baseline),
        "Vectorized and scalar replays disagree",
    )
    impact = []
    for pair in focus:
        rates = []
        for rep in range(32):
            alt = dict(est)
            alt[pair] = np.r_[est[pair][0], rng.permutation(est[pair][1:])]
            rates.append(np.mean(both(alt) != baseline, axis=1))
        rates = np.array(rates)
        impact.append(
            dict(
                id=pair[0],
                field=pair[1],
                abs_rate=rates[:, 0].mean(),
                rel_rate=rates[:, 1].mean(),
                abs_shuffle_sd=rates[:, 0].std(ddof=1),
                rel_shuffle_sd=rates[:, 1].std(ddof=1),
                shuffles=len(rates),
                draws=N,
            )
        )
    write("redraw", impact)
    # Fixed quality and binding scales for a diagnostic replay. These choices are illustrative.
    grid = []
    counts = []
    for mode, t, limits in zip(
        ("absolute", "relative"), metrics(est), ([4, 5, 25], [1.5, 2, 3])
    ):
        ceiling = limits[-1]
        t = t[1:]
        valid = t[:, None, None, :] <= np.array(limits)[None, :, None, None]
        u = axes(q, t, ceiling)
        scores = (u @ weights.T).transpose(0, 2, 1)[:, None, :, :]
        require(
            not np.any((np.diff(np.sort(scores, axis=-1), axis=-1) == 0)),
            "Tied utility in the sensitivity grid",
        )
        y = masks(scores, valid)
        grid.extend(decompose(y, mode, "three_caps"))
        for i, limit in enumerate(limits):
            grid.extend(decompose(y[:, i : i + 1, :], mode, str(limit)))
            for mask, n in Counter(y[:, i, :].ravel()).items():
                counts.append(
                    dict(
                        policy=mode,
                        cap=limit,
                        selected=decode(mask),
                        count=n,
                        total=N * len(weights),
                    )
                )

    write("uncertainty", grid)
    write("scenario_counts", counts)
    if external:
        from .transfer_checks import audit

        audit(external, panel, out)
