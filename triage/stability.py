"""Replay the Condado-Morales audit with separate decision and endpoint files."""

import argparse
import json
from collections import defaultdict
from decimal import Decimal
from fractions import Fraction
from pathlib import Path

from .io import ROOT, dump, output_path, read, save, sha
from .panel import evaluate, require
from .panel_audit import workbook

DATA = ROOT / "docs" / "stability"
POLICY = ROOT / "examples" / "quality.json"
DIGEST = "5f09b5de176c9a62dd8bfe32ecb0259e3c6e62534dbdc435738f77f298f01c6b"
PRIMARY = "biAb_TNF"
MIXED = "biAb_with_controls"
LABELS = {
    f"Var{i}": name
    for start, end, name in [
        (1, 9, "HzATNP"),
        (10, 20, "IgG"),
        (21, 28, "biAb"),
        (29, 35, "mAb-scFvbiAb"),
        (36, 40, "scFv"),
        (41, 44, "Fab-scFv-Fc"),
        (45, 48, "biscFv"),
        (49, 54, "biscFv-Fc"),
        (55, 62, "diAb"),
        (63, 73, "scFv-scFv"),
    ]
    for i in range(start, end + 1)
}
TARGET = {f"Var{i}" for i in range(24, 29)}


def extract(raw, out):
    """Check all reported monomer fractions against the two other SEC fractions."""
    out = output_path(out, raw)
    early, later = [], []
    for r in workbook(raw, "Dataset_S2_Assay_Results.xlsx", DIGEST, 3, 75):
        row = dict(id=f"Var{r[1]}", label=r[0])
        for key, value, limit in [("sec_margin", r[8], 95), ("tagg_margin", r[22], 60)]:
            row[key] = "" if value is None else Decimal(str(value)) - limit
        early.append(row)
        result = dict(id=row["id"])
        for temp, mono, hmw, lmw in [
            (40, r[21], r[15], r[16]),
            (30, r[20], r[17], r[18]),
        ]:
            if mono is not None:
                require(
                    abs(mono + hmw + lmw - 100) < 1e-9, "SEC fractions do not close"
                )
            result[f"nonmonomer_{temp}"] = "" if mono is None else round(hmw + lmw, 6)
        later.append(result)
    save(out / "early.csv", early)
    save(out / "later.csv", later)


def validate(rows, keys):
    require(
        len(rows) == len(LABELS) and {r["id"] for r in rows} == set(LABELS),
        "Expected Var1 through Var73 once each",
    )
    require(
        all(set(r) == keys and None not in r.values() for r in rows),
        "Unexpected columns or truncated record",
    )


def select(early):
    """Only early measurements and the fixed membership map are in scope."""
    validate(early, {"id", "label", "sec_margin", "tagg_margin"})
    groups = defaultdict(list)

    def original(value, limit):
        return str(Decimal(value) + limit) if value else ""

    for row in early:
        name = row["id"]
        label = LABELS[name]
        require(label == row["label"], "Unexpected workbook label")
        record = {
            "Clone": name,
            "SEC monomer (%)": original(row["sec_margin"], 95),
            "Aggregation onset (C)": original(row["tagg_margin"], 60),
        }
        if name in TARGET:
            groups[PRIMARY].append(record)
        groups[MIXED if label == "biAb" else label].append(record)
    config = json.loads(POLICY.read_text())
    return {
        label: evaluate(groups[label], "custom", config=config, budget=2)
        for label in [PRIMARY, MIXED, *sorted(set(groups) - {PRIMARY, MIXED})]
    }


def outcomes(later):
    validate(later, {"id", "nonmonomer_40", "nonmonomer_30"})
    result = {}
    for temp in (40, 30):
        values = {}
        for row in later:
            raw = row[f"nonmonomer_{temp}"]
            y = 100 - Fraction(Decimal(raw)) if raw else None
            require(y is None or 0 <= y <= 100, "Invalid area percentage")
            values[row["id"]] = y
        result[temp] = values
    return result


def replay(out, source=DATA):
    out = output_path(out)
    early, late = source / "early.csv", source / "later.csv"
    panels = select(read(early))
    decisions = out / "decisions.csv"
    save(
        decisions,
        (dict(panel=label, **r) for label, p in panels.items() for r in p["rows"]),
    )
    manifest = dict(
        workbook_sha256=DIGEST,
        early=sha(early),
        policy=sha(POLICY),
        decisions=sha(decisions),
    )
    # Persist selection before reading the endpoint file. This is an audit trail,
    # not evidence that the investigators were blinded.
    ys = outcomes(read(late))
    rows = []
    for label, p in panels.items():
        picks = p["selected"]
        row = dict(
            panel=label,
            n=len(p["rows"]),
            complete=p["complete"],
            **p["counts"],
            selected="|".join(picks),
            unused=p["unused"],
            boundary_tie=p["boundary_tie"],
        )
        for temp, y in ys.items():
            values = [y[i] for i in picks if y[i] is not None]
            row[f"observed_{temp}"] = sum(
                y[r["candidate_id"]] is not None for r in p["rows"]
            )
            row[f"selected_observed_{temp}"] = len(values)
            row[f"mean_{temp}"] = (
                round(float(sum(values) / len(values)), 6)
                if values and len(values) == len(picks)
                else None
            )
        rows.append(row)
    save(out / "stability.csv", rows)
    dump(
        out / "manifest.json",
        dict(**manifest, later=sha(late), stability=sha(out / "stability.csv")),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--raw",
        type=Path,
        help="Optional directory containing the published S2 workbook",
    )
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    if args.raw:
        extract(args.raw, args.out)
    replay(args.out, args.out if args.raw else DATA)
