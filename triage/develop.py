"""Within-assay validation and a frozen AC-SINS transfer challenge."""

import math
from collections import defaultdict
from difflib import SequenceMatcher
from statistics import median

import numpy as np
from scipy.stats import spearmanr
from sklearn.linear_model import Ridge
from sklearn.model_selection import GroupKFold
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

from .io import AA, read, save, sha

ASSAYS = {
    "acsins_nm": ("aggregation", "jain2017biophysical_ACSINS.csv", "lower"),
    "hic_min": ("aggregation", "jain2017biophyscial_HICRT.csv", "lower"),
    "fab_tm_C": ("thermostability", "jain2017biophysical_Tm.csv", "higher"),
}
PBS = "acsins_deltaLmax_1X PBS_median"


def features(h, light):
    v = []
    for seq in (h, light):
        if not seq or not set(seq) <= set(AA):
            raise ValueError("Invalid variable chain")
        v.extend(seq.count(a) / len(seq) for a in AA)
        v.extend(
            [
                len(seq),
                sum(seq.count(a) for a in "KR") - sum(seq.count(a) for a in "DE"),
            ]
        )
    return np.array(v)


def clean_pairs(rows):
    data = defaultdict(list)
    for h, light, y in rows:
        if not math.isfinite(y):
            raise ValueError("Nonfinite measurement")
        data[h, light].append(y)
    return {k: float(median(v)) for k, v in data.items()}


def fit(x, y):
    return make_pipeline(StandardScaler(), Ridge(alpha=100.0)).fit(x, y)


def score(y, p):
    return {
        "rho": float(spearmanr(y, p).statistic)
        if np.ptp(p) > 0 and np.ptp(y) > 0
        else None,
        "mae_nm_or_assay_unit": float(np.mean(np.abs(np.array(y) - p))),
    }


def groups(pairs):
    # Connected components prevent exact reuse of either chain across folds.
    labels = np.arange(len(pairs))
    seen = {}
    for i, pair in enumerate(pairs):
        for j, seq in enumerate(pair):
            prev = seen.setdefault((j, seq), i)
            labels[labels == labels[i]] = labels[prev]
    return labels


def validate(data):
    x = np.stack([features(*k) for k in data])
    y = np.array(list(data.values()))
    g = groups(list(data))
    pred = np.empty_like(y)
    base = np.empty_like(y)
    for a, b in GroupKFold(n_splits=5).split(x, y, g):
        if set(g[a]) & set(g[b]):
            raise RuntimeError("group leakage")
        pred[b] = fit(x[a], y[a]).predict(x[b])
        base[b] = np.median(y[a])
    return dict(
        pairs=len(y),
        groups=len(set(g)),
        ridge=score(y, pred),
        median_mae=float(np.mean(abs(y - base))),
    )


def dataset(root, name):
    category, file, _ = ASSAYS[name]
    rows = read(root / category / file)
    return clean_pairs(
        (r["heavy"], r["light"], float(r["fitness"]))
        for r in rows
        if r["fitness"].strip()
    )


def flab(raw, out):
    root = raw / "FLAb2/data"
    meta = read(root / "flab_metadata.csv")
    inventory = []
    for r in meta:
        path = root / r["category"] / r["filename"]
        if not path.resolve().is_relative_to(root.resolve()):
            raise ValueError("Invalid metadata path")
        inventory.append(
            dict(
                file=r["filename"],
                category=r["category"],
                claimed_n=r["size"],
                unit=r["assay/units_raw"],
                doi=r["doi"],
                license=r["license"],
                sha256=sha(path),
            )
        )
    save(out / "flab_catalog.csv", inventory)
    results = {}
    for name, (_, file, direction) in ASSAYS.items():
        results[name] = dict(
            direction=direction, file=file, **validate(dataset(root, name))
        )
    return dict(
        catalog=len(meta), categories=len({r["category"] for r in meta}), assays=results
    )


def homolog(seq, targets):
    # Screening heuristic for nearly identical full variable domains.
    for target in targets:
        matcher = SequenceMatcher(None, seq, target, autojunk=False)
        if (
            matcher.real_quick_ratio() >= 0.95
            and matcher.quick_ratio() >= 0.95
            and matcher.ratio() >= 0.95
        ):
            return True
    return False


def transfer(raw, out):
    g = read(raw / "GDPa4/GDPa4.1_20260616.csv")
    p = {r["antibody_name"]: r for r in g if r["molecule_type"] == "monospecific"}
    bs = [r for r in g if r["molecule_type"] == "bispecific"]
    if len({r["antibody_name"] for r in g}) != len(g) or len(p) + len(bs) != len(g):
        raise ValueError("GDPa4 identity")
    names = [r["antibody_name"].split("__x__") for r in bs]
    used = set()
    for r, ns in zip(bs, names):
        if len(ns) != 2:
            raise ValueError("Missing parent")
        for j, n in enumerate(ns, 1):
            used.add(n)
            if (
                r[f"vh_{j}_protein_sequence"] != p[n]["vh_protein_sequence"][:-1]
                or r[f"vl_{j}_protein_sequence"] != p[n]["vl_protein_sequence"]
            ):
                raise ValueError("Unverified variable domain boundary")
    parents = {
        n: (p[n]["vh_protein_sequence"], p[n]["vl_protein_sequence"])
        for n in sorted(used)
    }
    h, light = zip(*parents.values())
    data = dataset(raw / "FLAb2/data", "acsins_nm")
    mask = {
        k: v
        for k, v in data.items()
        if not homolog(k[0], h) and not homolog(k[1], light)
    }
    if len(mask) < 25:
        raise ValueError("Insufficient non-overlapping data")
    reg = fit(np.stack([features(*k) for k in mask]), list(mask.values()))
    v = reg.predict(np.stack([features(*s) for s in parents.values()]))
    lookup = dict(zip(parents, v))
    pred = np.array([np.mean([lookup[a], lookup[b]]) for a, b in names])
    y = np.array([float(r[PBS]) for r in bs])
    observed = np.array(
        [np.mean([float(p[a][PBS]), float(p[b][PBS])]) for a, b in names]
    )
    constant = np.full(len(y), np.median(list(mask.values())))
    if not np.isfinite(y + observed).all():
        raise ValueError("Invalid AC-SINS")
    # Sensitivity to recurrent parents, not a confidence interval.
    jack = []
    for n in sorted(used):
        keep = np.array([n not in ns for ns in names])
        jack.append(float(spearmanr(y[keep], pred[keep]).statistic))
    save(
        out / "gdpa4_predictions.csv",
        [
            dict(row=i + 1, pred_nm=a, observed_nm=b, parent_mean_nm=c)
            for i, (a, b, c) in enumerate(zip(pred, y, observed))
        ],
    )
    return dict(
        bispecific=len(y),
        mono=len(p),
        parents=len(used),
        removed=len(data) - len(mask),
        train=len(mask),
        ridge=score(y, pred),
        parent_measurement=score(y, observed),
        constant=score(y, constant),
        drop_parent_rho=[min(jack), max(jack)],
    )
