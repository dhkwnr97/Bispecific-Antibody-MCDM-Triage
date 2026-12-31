"""Screen a single comparable SEC and aggregation-onset panel offline."""

import argparse
import csv
import json
import tempfile
from bisect import bisect_left, bisect_right
from collections import Counter
from fractions import Fraction
from html import escape
from pathlib import Path
from statistics import median

from .io import dump, output_path, read, save, sha
from .panel import measure, observations, require

SEC = "sec_monomer_pct"
TAGG = "tagg_C"
TM = "tm1_C"
ID = "candidate_id"
FIELDS = (SEC, TAGG, TM)
ALIASES = {
    ID: ("Clone",),
    SEC: ("SEC monomer (%)", "SEC purity (Mon. %)"),
    TAGG: ("Aggregation onset (C)", "Tagg (°C)"),
    TM: ("Tm1 (C)", "Tm1 (°C)"),
}
CONTEXT = (
    "target_a",
    "target_b",
    "assay",
    "formulation",
    "format",
    "purification_stage",
)


def parse(rows):
    require(rows, "Empty panel")
    header = set(rows[0])
    names = {}
    for dest, aliases in ALIASES.items():
        hits = header.intersection((dest, *aliases))
        require(len(hits) <= 1, f"Ambiguous {dest} columns")
        if hits:
            names[dest] = hits.pop()
    for key in (ID, SEC, TAGG):
        require(key in names, f"Missing required column {key}")
    require(all(isinstance(k, str) and k.strip() for k in header), "Blank header")
    context = set(CONTEXT) & header
    for row in rows:
        require(
            set(row) == header and all(isinstance(v, str) for v in row.values()),
            "Ragged CSV",
        )
        require(
            all(row[k].strip() == rows[0][k].strip() for k in context),
            "Split mixed panels first",
        )
    labels = {k: k for k in context if k in ("target_a", "target_b", "assay")}
    observations(rows, {ID: names[ID], **labels}, False)
    data = {}
    for r in rows:
        i = r[names[ID]].strip()
        data[i] = {}
        for key in FIELDS:
            token = r[names[key]].strip() if key in names else ""
            values = (
                [measure(key, v, f"{i} {key}") for v in token.split("|")]
                if token
                else []
            )
            if values:
                data[i][key] = (min(values), median(values), max(values), len(values))
    return data, sorted(header - set(names.values()) - context), names


def evaluate(rows, budget=2):
    require(type(budget) is int and budget > 0, "Budget must be a positive integer")
    data, ignored, names = parse(rows)

    def score(i, j):
        r = data[i]
        if SEC not in r or TAGG not in r:
            return None
        s, t = r[SEC][j], r[TAGG][j]
        if s < 95 or t < 60:
            return None
        return ((s - 95) / 5 + min(Fraction(1), (t - 60) / 20)) / 2

    possible = [i for i in data if score(i, 2) is not None]
    missing = [i for i in possible if TM not in data[i]]
    crossing = [
        i for i in possible if TM in data[i] and data[i][TM][0] < 60 <= data[i][TM][2]
    ]
    # The route is fixed before perturbing inputs. A possibly eligible competitor
    # with an unresolved thermal tier prevents applying tiers to the entire panel.
    use = bool(possible) and not missing and not crossing
    if not possible:
        reason = "No complete candidate can pass within the observed ranges."
    elif not use:
        reason = f"Tm1 absent for {len(missing)} potential qualifiers and unresolved across 60 °C for {len(crossing)}. Using SEC and Tagg for everyone."
    else:
        reason = "All potential qualifiers have resolved Tm1 measurements. Prioritize Tm1 ≥ 60 °C, then rank by SEC and Tagg."

    def key(i, j):
        v = score(i, j)
        if v is None:
            return None
        return (int(use and data[i][TM][j] >= 60), v)

    active = sorted(i for i in data if score(i, 1) is not None)
    ranked = sorted(active, key=lambda i: key(i, 1), reverse=True)
    reference = sorted(active, key=lambda i: score(i, 1), reverse=True)[:budget]
    chosen = ranked[:budget]
    shortlist = set(chosen)
    ranks = {i: k for k, i in enumerate(ranked, 1)}
    tie = len(ranked) > budget and key(ranked[budget - 1], 1) == key(ranked[budget], 1)
    low = sorted(k for i in data if (k := key(i, 0)) is not None)
    high = sorted(key(i, 2) for i in possible)

    def membership(i):
        if SEC not in data[i] or TAGG not in data[i]:
            if any(
                k in data[i] and data[i][k][2] < v for k, v in [(SEC, 95), (TAGG, 60)]
            ):
                return "excluded"
            return "unknown"
        lo, hi = key(i, 0), key(i, 2)
        if hi is None:
            return "excluded"
        # The count at or above the focal lower bound includes the focal candidate.
        if lo is not None and len(high) - bisect_left(high, lo) <= budget:
            return "necessary"
        return "possible" if len(low) - bisect_right(low, hi) < budget else "excluded"

    details = []
    for i in sorted(data):
        r = data[i]
        fails = [k for k, b in [(SEC, 95), (TAGG, 60)] if k in r and r[k][1] < b]
        absent = [k for k in (SEC, TAGG) if k not in r]
        state = "fail" if fails else "unknown" if absent else "pass"
        thermal = (
            "missing"
            if TM not in r
            else "crosses 60"
            if r[TM][0] < 60 <= r[TM][2]
            else "below 60"
            if r[TM][1] < 60
            else "at least 60"
        )
        detail = dict(
            candidate_id=i,
            status=state,
            rank=ranks.get(i),
            selected=i in shortlist,
            membership=membership(i),
            failed="|".join(fails),
            missing="|".join(absent),
            tm1_state=thermal,
            score=float(score(i, 1)) if i in ranks else None,
        )
        for field in FIELDS:
            for j, suffix in enumerate(("_min", "", "_max", "_n")):
                detail[field + suffix] = (
                    (int(r[field][j]) if j == 3 else float(r[field][j]))
                    if field in r
                    else None
                )
        details.append(detail)
    counts = Counter(r["status"] for r in details)
    return dict(
        route="thermal" if use else "reference",
        reason=reason,
        selected=chosen,
        reference=reference,
        budget=budget,
        unused=budget - len(chosen),
        tie=tie,
        ignored=ignored,
        columns=names,
        rows=details,
        unresolved=sorted(missing + crossing),
        competitive=len(active) > budget,
        counts={s + "_count": counts[s] for s in ("pass", "fail", "unknown")},
    )


def report(result):
    def names(ids):
        return ", ".join(map(escape, ids)) or "None"

    def value(r, k):
        if r[k] is None:
            return "—"
        v = f"{r[k]:.8g}"
        if r[k + "_n"] > 1:
            v += f"<small>{r[k + '_min']:.8g} – {r[k + '_max']:.8g} · n={r[k + '_n']}</small>"
        return v

    def line(r):
        reason = " · ".join(filter(None, [r["failed"], r["missing"]]))
        marks = [
            str(r["rank"] or "—"),
            escape(r[ID]),
            r["status"] + "<small>" + reason + "</small>",
            *[value(r, k) for k in FIELDS],
            r["tm1_state"],
            f"{r['score']:.4f}" if r["score"] is not None else "—",
            r["membership"],
        ]
        return (
            '<tr class="'
            + ("chosen" if r["selected"] else "")
            + '">'
            + "".join("<td>" + v + "</td>" for v in marks)
            + "</tr>"
        )

    rows = sorted(result["rows"], key=lambda r: r["rank"] or len(result["rows"]) + 1)
    slots = []
    for row in rows:
        if not row["selected"]:
            continue
        evidence = (
            "retained from the reference"
            if row[ID] in result["reference"]
            else "promoted by measured Tm1"
        )
        assurance = (
            "selected across the supplied ranges"
            if row["membership"] == "necessary"
            else "may change with range or tie resolution"
        )
        slots.append(
            f"<li><strong>Slot {row['rank']} · {escape(row[ID])}</strong> — {evidence}, {assurance}.</li>"
        )
    alternatives = [
        row[ID]
        for row in rows
        if not row["selected"] and row["membership"] == "possible"
    ]
    notes = []
    if result["tie"]:
        notes.append(
            "Cutoff tie. Candidate ID breaks the display tie. Inspect all possible members."
        )
    if not result["competitive"]:
        notes.append("No competition for slots. Screening alone determines membership.")
    if result["unused"]:
        notes.append(f"{result['unused']} slot(s) unfilled. Gates were preserved.")
    if result["unresolved"]:
        notes.append("Tm1 review: " + names(result["unresolved"]))
    if result["ignored"]:
        notes.append("Unused columns: " + names(result["ignored"]))
    if alternatives:
        notes.append(
            "Other candidates within reach under the supplied ranges or ties · "
            + names(alternatives)
        )
    if any(r["membership"] == "possible" for r in rows):
        notes.append("Review the rows marked possible before committing the last slot.")
    if not notes:
        notes.append("No cutoff ambiguity under the supplied observations.")
    return f"""<!doctype html><html lang="en"><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1"><title>Antibody shortlist</title>
<style>
body{{max-width:1120px;margin:5vh auto;padding:0 4%;font:16px/1.55 system-ui;color:#162e42;background:#f7f9fb}}
h1{{font-size:2rem;line-height:1.15;margin:.5em 0;overflow-wrap:anywhere}}
header{{background:#102c42;color:white;border-left:7px solid #51d1b9;padding:22px 28px;border-radius:8px}}
header b{{color:#82ebd2;letter-spacing:1px;font-size:.82rem}}
section{{overflow:auto;margin:20px 0}}table{{border-collapse:collapse;font-size:.91rem;width:100%;background:white}}
td,th{{padding:12px 10px;border-bottom:1px solid #cfdae2;text-align:left;white-space:nowrap;font-variant-numeric:tabular-nums}}
th{{background:#dde8ef}}.chosen{{background:#d8f7ed;font-weight:600}}small{{display:block;color:#476073}}
aside{{border-left:4px solid #d9a040;padding:3px 18px;background:#fff6df}}footer{{font-size:.86rem;color:#476073;overflow-wrap:anywhere}}
</style><header><b>ANTIBODY TRIAGE · EXPLORATORY</b><h1>{names(result["selected"])}</h1>
{len(result["selected"])} of {result["budget"]} slots filled · {len(rows)} candidates · {result["route"].title()} rule</header>
<h2>Why these candidates?</h2><p>{escape(result["reason"])} The reference selected {names(result["reference"])}.</p><ul>{"".join(slots)}</ul>
<aside><ul>{"".join("<li>" + n + "</li>" for n in notes)}</ul></aside>
<section><table><thead><tr>{"".join("<th>" + t + "</th>" for t in ["Rank", "Candidate", "Screen", "SEC %", "Tagg °C", "Tm1 °C", "Tm1 band", "Score", "Membership"])}</tr></thead>
<tbody>{"".join(map(line, rows))}</tbody></table></section>
<p>Green rows are selected. Gates require SEC ≥ 95% and Tagg ≥ 60 °C. The score averages the capped fractions of each margin to 100% and 80 °C. Tm1 never changes eligibility.</p>
<p>The decision uses medians. Necessary means selected under every allowed combination of observed ranges and ties. Possible means selected under some. Unknown indicates incomplete screening. A single reading is held fixed. Ranges are descriptive, not confidence intervals.</p>
<footer>Retrospective research · One comparable panel · No imputed measurements or efficacy predictions.<br>Input SHA-256 · {result["input_sha256"]}</footer></html>"""


def run(source, out=None, budget=2):
    digest = sha(source)
    result = evaluate(read(source), budget)
    require(sha(source) == digest, "Input changed during analysis")
    if out is None:
        parent = output_path("local", source)
        parent.mkdir(parents=True, exist_ok=True)
        out = Path(tempfile.mkdtemp(prefix="shortlist-", dir=parent))
    else:
        out = output_path(out, source)
        out.mkdir(parents=True, exist_ok=False)
    result.update(input_sha256=digest, policy="thermal-priority-1", version="0.14.1")
    (out / "report.html").write_text(report(result), encoding="utf8")
    save(out / "decisions.csv", result["rows"], exclusive=True)
    result.update(
        decisions_sha256=sha(out / "decisions.csv"),
        report_sha256=sha(out / "report.html"),
    )
    dump(out / "COMPLETE.json", result)
    return out


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("csv", type=Path)
    p.add_argument("--budget", type=int, default=2)
    p.add_argument("--out", type=Path)
    args = p.parse_args()
    try:
        out = run(args.csv, args.out, args.budget)
    except (ValueError, OSError, csv.Error) as e:
        p.error(str(e))
    print("Report", (out / "report.html").resolve())
    print(
        "Selected",
        json.loads((out / "COMPLETE.json").read_text(encoding="utf8"))["selected"],
    )


if __name__ == "__main__":
    main()
