"""Self-contained review page. No external scripts, telemetry or remote images."""

import json
from html import escape

from .io import read


def render(out, m):
    d = m["decision"]
    real = m["source"] == "historical"
    mode = "Historical reanalysis" if real else "Synthetic demonstration only"

    def names(xs):
        return " · ".join(escape(x) for x in xs) or "None"

    def fmt(x):
        return f"{float(x):.2f}" if x else "Missing"

    a = read(out / "absolute_policy.csv")
    r = read(out / "relative_policy.csv")
    rows = ""
    for x, y in zip(a, r, strict=True):
        if x["id"] != y["id"]:
            raise ValueError("Policy alignment")

        def flag(v):
            return (
                "<strong>Selected</strong>"
                if v["selected"] == "True"
                else escape(v["flags"])
            )

        rows += f"<tr><td>{escape(x['id'])}</td><td>{fmt(x['max_nM'])}</td><td>{fmt(y['max_fold'])}</td><td>{flag(x)}</td><td>{flag(y)}</td></tr>"
    events = json.loads((out / "replay/timeline.json").read_text(encoding="utf8"))
    labels = {
        "quarantined": "Quarantined",
        "accepted": "Accepted",
        "duplicate": "Duplicate",
    }
    history = "".join(
        f"<tr><td>{e['batch']}</td><td>{labels[e['status']]}</td><td>{e['active']}</td><td>{names(e['selected'])}</td><td>{names(e['relative'])}</td></tr>"
        for e in events
    )
    evidence = ""
    if real:
        h = m["h3"]
        b = m["binding"]
        t = m["transfer"]
        u = m["repeatability"]
        evidence = f"""<h2>Would the same two formats return?</h2>
        <p>Across {u["draws"]:,} resamples of readings within each concentration, the exact pair returned
        {u["absolute"]["matching"]:,} times under the absolute rule and {u["relative"]["matching"]:,} times under the relative rule.
        These frequencies describe technical variation conditional on the observed curves. Independent lots may differ.</p>
        <h2>Why model predictions stayed out of the score</h2>
        <ul><li>On {h["test"]} loops, median H3 error was {h["median_A"]:.2f} Å versus {h["baseline_A"]:.2f} Å for the mean shape.</li>
        <li>The HER2 classifier achieved average precision of {b["test"]["logistic"]["ap"]:.3f}. Its rank correlation with negative SPR K<sub>D</sub> was {b["rho_score_minus_kd"]:.3f} across {b["selected_fits"]} selected fits.</li>
        <li>Across {t["bispecific"]} bispecifics, AC-SINS rank correlations were {t["ridge"]["rho"]:.3f} for sequence regression and {t["parent_measurement"]["rho"]:.3f} for the mean of measured parents. Only the latter requires parent measurements.</li></ul>
        <h2>What to verify next</h2><p>NHC-HER2 misses a stricter 4 nM limit. CHC-HER2 misses a stricter 1% SEC limit. Recheck both margins in independent lots and review simultaneous binding alongside parent controls.</p>
        <p>Madsen et al., mAbs (2023), DOI 10.1080/19420862.2023.2189432, Tables 1–3. The main decisions use published values. The repeatability analysis uses refitted FIDA curves.</p>"""
    html = f"""<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1">
    <title>Bispecific Antibody MCDM Triage | v0.13.1</title>
    <style>body{{margin:auto;max-width:990px;padding:4vw;color:#18384a;background:#fbfcfd;font:16px/1.7 system-ui,sans-serif;word-break:keep-all}}
    h1{{font-size:clamp(25px,4vw,38px);line-height:1.2}}h2{{margin:1.5em 0 .5em;font-size:21px}}small,strong{{color:#04685a}}
    section{{display:grid;gap:1em;grid-template-columns:repeat(auto-fit,minmax(270px,1fr))}}article{{background:#16364d;color:white;border-radius:9px;padding:20px}}article+article{{background:#126459}}
    b{{display:block;font-size:21px;margin:.35em 0}}div{{overflow:auto}}table{{border-collapse:collapse;text-align:left;width:100%;font-size:14px}}th,td{{padding:8px;border-bottom:1px solid #ccdae0;white-space:nowrap}}th{{background:#edf3f5}}p,li{{font-size:15px}}@media print{{body{{padding:0}}h2,tr,article{{break-inside:avoid}}article{{color:#18384a;background:white!important;border:1px solid}}}}</style>
    <header><small>v0.13.1 &nbsp; / &nbsp; HER2 × PD-L1 &nbsp; / &nbsp; {mode}</small><h1>Bispecific Antibody MCDM Triage</h1></header>
    <section><article>Absolute · up to 5 nM<b>{names(d["absolute"]["selected"])}</b>Meet a common binding target</article>
    <article>Relative · up to 2×<b>{names(d["relative"]["selected"])}</b>Preserve parental binding</article></section>
    <p>Eligible under both rules · {names(d["both"])}. Each rule allocates up to two follow-up slots. Clinical outcomes remain unknown.</p>
    <h2>Ten formats</h2><div><table><thead><tr><th>Format</th><th>Max K<sub>D</sub> (nM)</th><th>Max ratio</th><th>Absolute</th><th>Relative</th></tr></thead><tbody>{rows}</tbody></table></div>
    <p>Yield ≥ 40 mg/L, CE monomer ≥ 95%, SEC aggregates ≤ 2%. A missing binding measurement triggers an incomplete flag. The full sweep covers 162 settings.</p>
    <h2>Six simulated arrivals</h2><div><table><thead><tr><th>Batch</th><th>Action</th><th>Active rows</th><th>Absolute</th><th>Relative</th></tr></thead><tbody>{history}</tbody></table></div>
    <p>Batch 3 contains an invalid CE value. Batch 5 repeats batch 4. Both events preserve the previous decision.</p>
    {evidence}</html>"""
    (out / "report.html").write_text(html, encoding="utf8")
