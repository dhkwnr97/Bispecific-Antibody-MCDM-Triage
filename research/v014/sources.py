"""Read-only adapters for the retrospective review. Only aggregated audits are written."""

import argparse
import os
import re
from collections import defaultdict
from pathlib import Path
from xml.etree import ElementTree as et
from zipfile import ZipFile

import numpy as np
from openpyxl import load_workbook
from pypdf import PdfReader
from scipy.stats import spearmanr

from triage.benchmark import choices
from triage.io import checked, dump, output_path
from triage.panel import require

from .audit import analyze, avg, development, eligible, num, q, uncertain


def source(raw, pattern, digest):
    paths = list(raw.glob(pattern))
    require(len(paths) == 1, "Ambiguous or missing source " + pattern)
    return checked(paths[0], digest)


def auxiliary(raw):
    p = source(
        raw,
        "GDPa4/*.xlsx",
        "0a49df167336847965fa5138963fce431506419e7ad174184ee8bf1e2691667d",
    )
    tm = defaultdict(list)
    plates = defaultdict(set)
    sec = defaultdict(list)
    w = load_workbook(p, read_only=True, data_only=True)
    try:
        for r in w["Assay Data - tidy format"].values:
            if "__x__" not in str(r[0]) or r[7] != "Usable":
                continue
            if r[4] == "thermostability_tm1" and r[8] == "High":
                tm[r[0]].append(q(r[5]))
                plates[r[0]].add(r[6])
            if r[4] == "sehplc_pct_mono":
                sec[r[0]].append(r[8])
    finally:
        w.close()
    require(
        set(tm) == set(sec) and all(len(v) == 3 for v in tm.values()),
        "Unexpected replicate design",
    )
    ranges = [float(max(v) - min(v)) for v in tm.values()]
    w = load_workbook(
        source(
            raw,
            "Jain*/*03.xlsx",
            "8538513ca1ffc1408372aebb4eb79a2c6699f5352674fa98135cde82ad483a78",
        ),
        read_only=True,
        data_only=True,
    )
    try:
        rows = list(w.active.iter_rows(min_row=2, max_row=138, values_only=True))
    finally:
        w.close()
    require(len({r[0] for r in rows}) == 137, "Jain identity")
    t, s = zip(*[(float(r[2]), float(r[6])) for r in rows])
    return dict(
        triples=len(tm),
        one_plate=sum(len(v) == 1 for v in plates.values()),
        sec_single=sum(len(v) == 1 for v in sec.values()),
        sec_low=sum(v == ["Low"] for v in sec.values()),
        ranges_median_p90_max=[num(n) for n in np.quantile(ranges, [0.5, 0.9, 1])],
        crosses_60=sum(min(v) < 60 <= max(v) for v in tm.values()),
        below_60=sum(max(v) < 60 for v in tm.values()),
        jain_n=len(rows),
        fab_tm_slope_rho=num(spearmanr(t, s).statistic),
        fab_tm_below60=sum(i < 60 for i in t),
    )


def tam(raw):
    p = source(
        raw,
        "Tam*/antibodies-06-00012.pdf",
        "2fb4a0769a5ff0f17fa2f052ada97d990d2bb2c872356abb2d19f13fef23e82e",
    )
    pdf = PdfReader(p)
    t = (
        pdf.pages[13]
        .extract_text(extraction_mode="layout")
        .split("Release (%)")[1]
        .split("Representative data of SEC analysis")[0]
    )
    sec = {}
    y = {}
    for line in t.splitlines():
        c = line.split()
        if c and c[0].startswith("IgG"):
            key = "".join(c[:-4])
            sec[key] = q(c[-4])
            y[key] = q(c[-1])
    require(len(sec) == 8, "Tam Table 4")
    out = {}
    lines = [
        line
        for page in (13, 14)
        for line in pdf.pages[page].extract_text(extraction_mode="layout").splitlines()
    ]
    for stage in ["R", "Week 0"]:
        x = {}
        radii = {}
        for line in lines:
            m = re.fullmatch(
                r"(IgG.*?)\s+(R|Week 0)\s+([\d.]+)\s*±\s*([\d.]+)\s+([\d.]+)\s*±\s*([\d.]+)",
                " ".join(line.split()),
            )
            if not m or m[2] != stage:
                continue
            key = m[1].replace(" ", "")
            if key not in sec:
                continue
            x[key] = (sec[key], q(m[5]), None)
            radii[key] = q(m[6])
        require(set(sec) == set(x), "Tam Table 5 join")
        necessary, possible = uncertain(x, radii)
        out[stage] = dict(
            x=sorted(x),
            analysis=analyze(x, y),
            necessary=necessary,
            possible=possible,
            eligibility_sensitive=sorted(
                i for i, (_, t, _) in x.items() if t - radii[i] < 60 <= t + radii[i]
            ),
        )
    return out


def johansson(raw):
    source(
        raw,
        "Johansson*/*.pdf",
        "8265d018598e4cfc80a5d7e2c44a3c7b001fb0824d8e9623605fbbe7feccfdb7",
    )
    p = source(
        raw,
        "Johansson*/*.docx",
        "b34bf754dda7f2dae01db858750a4d96ebc6db5b910e08b66990c21594d0341f",
    )
    ns = "{http://schemas.openxmlformats.org/wordprocessingml/2006/main}"
    with ZipFile(p) as z:
        doc = et.fromstring(z.read("word/document.xml"))
    table = list(doc.iter(ns + "tbl"))[3]
    rows = [
        [
            "".join(t.text or "" for t in cell.iter(ns + "t"))
            for cell in row.iter(ns + "tc")
        ]
        for row in table.iter(ns + "tr")
    ][2:]
    # Manual read of the two Figure 7E Tagg columns in Supplementary Table 4 row order.
    tagg = [
        "58.1 59.6 56.9 58.9 61.3 59.8 57.2 57.3 60.4 56.9 60.1 58.5",
        "52.4 62.4 53.7 50.5 52.6 52.1 51.1 49.3 52.4 51.1 51.4 53.9",
    ]
    require(
        len(rows) == 12
        and len({r[0] for r in rows}) == 12
        and rows[0][0] == "Parental",
        "Johansson row order",
    )
    out = []
    for start, text in zip((2, 5), tagg, strict=True):
        x = {}
        y = {}
        for n, (r, t) in enumerate(zip(rows, text.split(), strict=True), 1):
            x[str(n)] = (q(r[start]), q(t), None)
            y[str(n)] = q(r[start + 2])
        require(
            all(v is not None for v in y.values()), "Signed changes must be complete"
        )
        result = analyze(x, y)
        # Figure 7F and 7G. The two normalized measurements are separate comparators.
        if len(eligible(x)) > 2:
            require(
                start == 2 and set(eligible(x)) == {"5", "9", "11"},
                "Check figure row mapping",
            )
            for key, values in [
                ("peg", "1.00 1.13 1.21 0.95 1.08 0.90 1.33 0.94 0.91 1.21 1.25 1.26"),
                (
                    "chemical",
                    "1.00 0.98 0.96 0.98 0.98 0.97 0.95 0.82 0.89 0.82 0.97 0.97",
                ),
            ]:
                feature = dict(zip(x, map(q, values.split()), strict=True))
                ranks = choices({i: feature[i] for i in eligible(x)}, 2)
                result[key + "_mean"] = num(avg(ranks, y))
                result[key + "_ids"] = list(ranks[0])
        out.append(result)
    return out


def wilkinson(raw):
    """Join the CD20 columns by normalized sample description."""
    p = source(
        raw,
        "Wilkinson*/journal.pone.0260954.pdf",
        "20650b68328179ce9da41ad41df9830b3b8db6037e3d51a42b76aeffca4c1627",
    )
    pdf = PdfReader(p)
    y = {7: {}, 14: {}}
    initial = {}
    for line in pdf.pages[19].extract_text(extraction_mode="layout").splitlines():
        c = line.replace("–", "-").split()
        if not c or not c[0].startswith("2-"):
            continue
        desc = "".join(c[1:-3]).replace("-", "")
        initial[desc] = (c[0], q(c[-3]))
        y[7][c[0]] = q(c[-2])
        y[14][c[0]] = q(c[-1])
    x = {}
    t = (
        pdf.pages[20]
        .extract_text(extraction_mode="layout")
        .split("Mean Tagg")[1]
        .split("Results which")[0]
    )
    for line in t.splitlines():
        c = line.split()
        if len(c) < 7:
            continue
        key, s = initial["".join(c[:-6]).replace("-", "")]
        x[key] = (s, q(c[-3]), None)
    require(len(initial) == len(x) == 10 and set(x) == set(y[14]), "Wilkinson join")
    return x, y


def kaur(raw):
    p = source(
        raw,
        "Kaur*/e011323.full.pdf",
        "e042ec08b40fd24bc7a7e1250a95095eccfe242b36ed3b1a8b62c450efd7ef48",
    )
    t = " ".join(PdfReader(p).pages[3].extract_text().split())
    rows = re.findall(r"(CD28_07[3-7]) × Nectin- 4_001 (\d+) \d+ \d+ (\d+) ", t)
    x = {i: (q(s), q(t), None) for i, s, t in rows}
    require(len(x) == 5 and len(eligible(x)) < 3, "Revisit locked coverage rule")
    return {"n": len(x), "pass": sorted(eligible(x)), "cross_process": True}


def external(raw):
    """Replay only the locked reference and comparators. No alternative policy input."""
    x, y = wilkinson(raw)
    rows = {}
    for key, group in [
        ("variants", {i: v for i, v in x.items() if i != "2-1"}),
        ("with_wt", x),
    ]:
        for day in (14, 7):
            rows[f"{key}_{day}"] = analyze(group, y[day], locked=True)
    return dict(wilkinson=rows, kaur=kaur(raw))


def main():
    p = argparse.ArgumentParser()
    p.add_argument("mode", choices=["development", "external"])
    mode = p.parse_args().mode
    raw = Path(os.environ["AB_RAW"]).resolve(strict=True)
    if mode == "development":
        data = dict(
            condado=development(raw),
            auxiliary=auxiliary(raw),
            johansson=johansson(raw),
            tam=tam(raw),
        )
    else:
        data = external(raw)
    dump(output_path(Path("local") / (mode + ".json"), raw), data)


if __name__ == "__main__":
    main()
