"""Check published mappings. Print aggregate evidence without copying raw workbooks."""

import argparse
import json
from pathlib import Path

from .io import ROOT, checked, read
from .panel import evaluate, require


def historical(raw):
    """The legacy adapter alone knows the original panel and parent assignments."""
    from . import decision, study

    source = read(
        checked(raw / "assays.csv", read(ROOT / "docs/study_inputs.csv")[0]["sha256"])
    )
    panel = decision.parse(source)
    rows = []
    for name in decision.IDS[4:]:
        r = panel[name]
        a, b = study.refs(name)
        rows.append(
            dict(
                candidate_id=name,
                target_a="PD-L1",
                target_b="HER2",
                assay="FIDA",
                yield_mg_L=r["yield_mg_L"],
                ce_monomer_pct=r["ce_monomer_pct"],
                sec_agg_pct=r["sec_agg_pct"],
                kd_a_nM=r["pd_alone_nM"],
                kd_a_with_b_nM=r["pd_with_her_nM"],
                kd_b_nM=r["her_alone_nM"],
                kd_b_with_a_nM=r["her_with_pd_nM"],
                parent_a_id=a,
                parent_b_id=b,
                parent_a_kd_nM=panel[a]["pd_alone_nM"],
                parent_b_kd_nM=panel[b]["her_alone_nM"],
            )
        )
    results = {}
    for objective in ("absolute", "relative"):
        run = evaluate(strings(rows), "full", objective)
        for item in run["rows"]:
            expected = study.admit(panel, item["candidate_id"])[objective]
            require(expected == item["status"], "Historical decision mismatch")
        require(
            set(decision.evaluate(source, objective)["selected"])
            == set(run["selected"]),
            "Historical shortlist mismatch",
        )
        results[objective] = dict(selected=run["selected"], matched=len(run["rows"]))
    return results


def strings(rows):
    return [{k: "" if v is None else str(v) for k, v in row.items()} for row in rows]


def benschop():
    """Table 1 central estimates. The precursor itself is a bispecific candidate."""
    rows = [
        dict(
            candidate_id=name,
            target_a="IL17A",
            target_b="BAFF",
            assay="SPR",
            kd_a_pM=a,
            kd_b_pM=b,
            parent_a_id="ixekizumab",
            parent_a_kd_pM=2,
            parent_b_id="tabalumab",
            parent_b_kd_pM=25,
        )
        for name, a, b in [("precursor", 10, 23), ("LY3090106", 14, 60)]
    ]
    result = evaluate(strings(rows), "binding", "relative")
    return {r["candidate_id"]: r["max_observed"] for r in result["rows"]}


def workbook(raw, name, digest, start, end):
    import openpyxl

    matches = list(raw.glob("*/" + name)) + list(raw.glob(name))
    require(len(matches) == 1, "Expected one copy of " + name)
    book = openpyxl.load_workbook(
        checked(matches[0], digest), read_only=True, data_only=True
    )
    try:
        return list(book.active.iter_rows(min_row=start, max_row=end, values_only=True))
    finally:
        book.close()


def workbooks(raw):
    """Exercise typed fields within each dataset. Do not compare scores across studies."""
    condado = workbook(
        raw,
        "Dataset_S2_Assay_Results.xlsx",
        "5f09b5de176c9a62dd8bfe32ecb0259e3c6e62534dbdc435738f77f298f01c6b",
        3,
        75,
    )
    jain = workbook(
        raw,
        "pnas.1616408114.sd03.xlsx",
        "8538513ca1ffc1408372aebb4eb79a2c6699f5352674fa98135cde82ad483a78",
        2,
        138,
    )
    require([r[1] for r in condado] == list(range(1, 74)), "Unexpected variant order")
    quality = json.loads((ROOT / "examples/quality.json").read_text(encoding="utf8"))
    # Keep outcomes and precomputed flag counts out of the measurement map.
    sets = {}
    for r in condado:
        sets.setdefault(r[0], []).append(
            {"Clone": r[1], "SEC monomer (%)": r[8], "Aggregation onset (C)": r[22]}
        )
    results = {
        k: evaluate(strings(v), "custom", config=quality) for k, v in sets.items()
    }
    assay_rows = [
        dict(candidate_id=r[0], hek_titer_mg_L=r[1], fab_tm_C=r[2]) for r in jain
    ]
    run = evaluate(
        strings(assay_rows),
        "custom",
        config={"rules": {"hek_titer_mg_L": [40, 100, 1], "fab_tm_C": [60, 80, 1]}},
    )
    return dict(
        condado=dict(
            total=len(condado),
            complete=sum(v["complete"] for v in results.values()),
            families=len(results),
            biAb_total=results["biAb"]["total"],
            biAb_counts=results["biAb"]["counts"],
            monomer_40C_available=sum(isinstance(r[21], (float, int)) for r in condado),
        ),
        jain=dict(total=run["total"], complete=run["complete"]),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workbooks", type=Path)
    parser.add_argument("--historical", type=Path)
    args = parser.parse_args()
    report = {"benschop_max_fold": benschop()}
    if args.workbooks:
        report.update(workbooks(args.workbooks))
    if args.historical:
        report["madsen"] = historical(args.historical)
    print(json.dumps(report, indent=2))
