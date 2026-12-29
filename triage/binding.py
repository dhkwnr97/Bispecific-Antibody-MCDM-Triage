"""Fit the supplied random split, with no use of plate results for training."""

import math
from collections import Counter

import duckdb
import numpy as np
from openpyxl import load_workbook
from scipy.sparse import csr_matrix
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import average_precision_score, roc_auc_score

from .io import AA, read, save


def control(rows):
    refs = {r["H3"] for r in rows if r["Label"] == "Positive Control"}
    if len(refs) != 1 or len(next(iter(refs))) != 10:
        raise ValueError("WT control")
    return refs.pop()


def kinetics(on, off, kd):
    null = dict(kd_nM=None, consistent=None)
    if not all(
        isinstance(v, (float, int)) and math.isfinite(v) and v > 0
        for v in (on, off, kd)
    ):
        return null
    return dict(kd_nM=kd * 1e9, consistent=math.isclose(off / on, kd, rel_tol=0.05))


def plate(folder, out, model, known):
    submitted = read(folder / "spr_submitted.csv")
    lookup = {r["name"]: r for r in submitted}
    if len(lookup) != len(submitted):
        raise ValueError("Duplicate plate ID")
    wb = load_workbook(folder / "spr_results.xlsx", read_only=True, data_only=True)
    rows = []
    try:
        for r in wb.active.iter_rows(min_row=17, values_only=True):
            if not r[13]:
                continue
            s = lookup[r[13]]
            if r[0] not in {None, r[13]} or s["H"] != r[15] or s["L"] != r[22]:
                raise ValueError("Clone/sequence mismatch")
            values = kinetics(*r[2:5])
            hit = values["kd_nM"] is not None
            seq = s["H3"]
            rows.append(
                dict(
                    clone=r[13],
                    group=s["Label"],
                    status="fit" if hit else str(r[4]) if r[4] else "missing",
                    kon_M_s=r[2] if hit else None,
                    koff_s=r[3] if hit else None,
                    **values,
                    in_fit_or_val=seq in known,
                    seq=seq,
                )
            )
    finally:
        wb.close()
    if len({r["clone"] for r in rows}) != len(rows) or set(lookup) != {
        r["clone"] for r in rows
    }:
        raise ValueError("Plate coverage")
    save(out / "kinetics.csv", rows)
    # Use only singletons outside train/validation. Do not relabel N/A or I.C. as negative.
    freq = Counter(r["seq"] for r in rows)
    selected = [
        r
        for r in rows
        if r["status"] == "fit"
        and r["consistent"]
        and len(r["seq"]) == 10
        and not r["in_fit_or_val"]
        and freq[r["seq"]] == 1
        and r["group"]
        in ("ablang_all", "ablang_one", "blosum", "esm_one", "protein_mpnn")
    ]
    rho = None
    if len(selected) >= 5:
        from scipy.stats import spearmanr

        scores = model.decision_function(encode([r["seq"] for r in selected]))
        rho = float(spearmanr(scores, [-r["kd_nM"] for r in selected]).statistic)
    return dict(
        plates=len(rows),
        kinetics=dict(Counter(r["status"] for r in rows)),
        ratio_flag=sum(r["consistent"] is False for r in rows),
        selected_fits=len(selected),
        rho_score_minus_kd=rho,
    )


def encode(seqs):
    if any(len(s) != 10 for s in seqs):
        raise ValueError("Sequence length")
    x = np.frombuffer("".join(seqs).encode("ascii"), dtype=np.uint8)
    if len(x) != len(seqs) * 10:
        raise ValueError("Unexpected length")
    lut = np.full(256, -1, dtype=np.int32)
    lut[list(AA.encode())] = np.arange(20)
    col = lut[x].reshape(-1, 10)
    if (col < 0).any():
        raise ValueError("Unknown residue")
    col += np.arange(10, dtype=np.int32) * 20
    return csr_matrix(
        (np.ones(len(x)), col.ravel(), np.arange(0, len(x) + 1, 10)),
        shape=(len(seqs), 200),
    )


def measure(y, score):
    # Stable row order break for ties. Also report a fractional top-100 expectation.
    k = min(100, len(y))
    cut = np.sort(score)[-k]
    mask = score > cut
    top = float(y[mask].sum() + (k - mask.sum()) * y[score == cut].mean())
    return dict(
        ap=float(average_precision_score(y, score)),
        auc=float(roc_auc_score(y, score)),
        hits100=top,
    )


def run(raw, out):
    folder = raw / "Tz_her2_affinity_and_beyond/data"
    base = (
        folder
        / "affinity_data/her2/her2_aff_large/processed/remove_overlap/random_split/0.7_0.15_0.15"
    )
    parts = {}
    with duckdb.connect() as db:
        for split in ("train", "val", "test"):
            data = db.execute(
                "select seq,label,class from read_csv_auto(?) order by seq,label",
                [str(base / (split + ".csv"))],
            ).fetchall()
            if any(
                (v == "high") != bool(y) or y not in (0, 1) or len(s) != 10
                for s, y, v in data
            ):
                raise ValueError("Label or length mismatch")
            x = [r[0] for r in data]
            if len(set(x)) != len(x):
                raise ValueError("Duplicate sequence in " + split)
            parts[split] = (x, np.array([r[1] for r in data]))
    train, val, test = (parts[k] for k in ("train", "val", "test"))
    if set(train[0]) & set(val[0]) or (set(train[0]) | set(val[0])) & set(test[0]):
        raise ValueError("Cross-split overlap")
    model = LogisticRegression(
        max_iter=1000, solver="liblinear", tol=1e-5, random_state=37
    )
    model.fit(encode(train[0]), train[1])
    if model.n_iter_.max() >= model.max_iter:
        raise RuntimeError("Non-converged screen")
    wt = control(read(folder / "spr/spr_submitted.csv"))
    metrics = {}
    for key, (x, y) in [("val", val), ("test", test)]:
        scores = model.decision_function(encode(x))
        sim = np.array([sum(a == b for a, b in zip(s, wt)) for s in x])
        metrics[key] = dict(
            n=len(x),
            prevalence=float(y.mean()),
            logistic=measure(y, scores),
            wt_match=measure(y, sim),
        )
        if key == "test":
            save(
                out / "heldout_top100.csv",
                [
                    dict(
                        index=int(i),
                        seq=x[i],
                        logit=float(scores[i]),
                        observed=int(y[i]),
                    )
                    for i in np.argsort(-scores, kind="stable")[:100]
                ],
            )
    return dict(
        train=len(train[0]),
        **metrics,
        **plate(folder / "spr", out, model, set(train[0]) | set(val[0])),
    )
