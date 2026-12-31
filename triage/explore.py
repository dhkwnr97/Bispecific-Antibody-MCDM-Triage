"""Offline sensitivity explorer. Only the Python standard library is needed."""

import argparse
import json
from itertools import product
from pathlib import Path

from . import decision
from .io import ROOT, checked, output_path, read

PREFS = [(1, 1, 1, 1)] + [tuple(7 if i == j else 1 for i in range(4)) for j in range(4)]


def scenarios(rows):
    if set(decision.parse(rows)) != set(decision.IDS):
        raise ValueError("Panel missing IDs")
    data = {}
    for mode, caps in [("absolute", (4, 5, 25)), ("relative", (1.5, 2, 3))]:
        for cap, s, c, y in product(caps, (1, 2, 3), (90, 95, 97), (30, 40, 60)):
            for i, w in enumerate(PREFS):
                v = decision.evaluate(rows, mode, cap, s, c, y, w)
                data["/".join(map(str, (mode, cap, s, c, y, i)))] = [
                    v["selected"],
                    v["eligible"],
                ]
    return data


def build(out, source=None):
    out = output_path(out)
    if source:
        digest = next(
            line.split()[0]
            for line in (ROOT / "legacy/checksums.txt").read_text().splitlines()
            if line.endswith("assays.csv")
        )
        rows = read(checked(source, digest))
        label = "Historical measurements · Madsen et al. (2023) · DOI 10.1080/19420862.2023.2189432"
    else:
        rows = decision.demo()
        label = "Synthetic example only"
    data = scenarios(rows)
    html = PAGE.replace("@SOURCE@", label).replace(
        "@DATA@", json.dumps(data, separators=(",", ":")).replace("<", r"\u003c")
    )
    out.parent.mkdir(parents=True, exist_ok=True)
    with out.open("x", encoding="utf8") as f:
        f.write(html)


PAGE = """<!doctype html><html lang="en"><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>Two follow-up slots | Bispecific Antibody MCDM Triage</title>
<style>
*{box-sizing:border-box}body{background:#f2f5f6;color:#163349;margin:0;font:16px/1.6 system-ui,sans-serif;word-break:keep-all}
main{max-width:1040px;margin:auto;padding:4vw 24px}header,footer{display:flex;justify-content:space-between;align-items:center;gap:14px;flex-wrap:wrap}
header{font-size:14px;color:#126553;border-bottom:1px solid #cad7da;padding-bottom:16px}
h1{font-size:clamp(26px,4vw,41px);line-height:1.3;letter-spacing:-.04em;margin:26px 0 8px}p{margin:0 0 20px}
form,section{display:grid;gap:14px}form{background:white;border:1px solid #dbe5e7;border-radius:16px;padding:18px;grid-template-columns:repeat(auto-fit,minmax(126px,1fr))}
label,small{font-size:14px}select,button{font:inherit;border:1px solid #b4c7cc;color:#143749;background:white;border-radius:7px;padding:9px}
select{display:block;width:100%;margin-top:6px;font-weight:650}button{cursor:pointer;margin:4px 3px 4px 0}button:hover{background:#d8eee8}
nav{margin:13px 0 22px;font-size:14px}section{grid-template-columns:repeat(auto-fit,minmax(min(100%,330px),1fr))}
article{background:#183b54;border-radius:16px;color:white;padding:22px}article+article{background:#106857}
h2{font-size:18px;margin:0 0 17px}article b{display:block;font-size:24px;min-height:76px;line-height:1.5}article p{margin:14px 0 0;font-size:14px}
aside{padding:18px 0;margin-bottom:20px;border-bottom:1px solid #cad7da}footer{font-size:14px}details{margin:14px 0}summary{cursor:pointer;font-weight:650}
</style>
<main><header><b>Bispecific Antibody MCDM Triage · 0.14.1</b><span>@SOURCE@</span></header>
<h1>Which two formats merit follow-up?</h1>
<p>Compare two binding rules across ten HER2 × PD-L1 formats under the same quality thresholds.</p>
<form id="controls">
<label>Absolute limit (nM)<select id="a"><option>4</option><option selected>5</option><option>25</option></select></label>
<label>Parent ratio (×)<select id="r"><option>1.5</option><option selected>2</option><option>3</option></select></label>
<label>SEC maximum (%)<select id="s"><option>1</option><option selected>2</option><option>3</option></select></label>
<label>CE minimum (%)<select id="c"><option>90</option><option selected>95</option><option>97</option></select></label>
<label>Yield (mg/L) ≥<select id="y"><option>30</option><option selected>40</option><option>60</option></select></label>
<label>Priority<select id="w"><option value="0">Equal weights</option><option value="1">Yield</option><option value="2">CE</option><option value="3">SEC</option><option value="4">Binding</option></select></label>
</form>
<nav><button onclick="preset(5,2)">Reset</button> <button onclick="preset(4,2)">Tighter binding limit</button> <button onclick="preset(5,1)">Tighter SEC limit</button> <button onclick="preset(4,1)">Tighten both</button> <button onclick="preset(25,2)">Relax binding limit</button></nav>
<noscript>Enable JavaScript to compare scenarios.</noscript>
<section aria-live="polite"><article><h2 id="at"></h2><b id="ap"></b><p id="ae"></p></article>
<article><h2 id="rt"></h2><b id="rp"></b><p id="re"></p></article></section>
<aside id="both" aria-live="polite"></aside>
<details open><summary>How selection works</summary>Each policy checks all four apparent binding measurements. The absolute policy uses the largest value. The relative policy uses the largest ratio to the corresponding parent. Incomplete formats remain on hold. Among eligible formats, Pareto-efficient candidates come first. A weighted mean breaks ties within each group. Prioritizing one measure gives it 70% of the weight and the others 10% each. Equal weights give each measure 25%.</details>
<footer>81 settings per policy × 5 preferences · Retrospective sensitivity analysis only</footer></main>

<script>
const data=@DATA@;
const el=id=>document.getElementById(id);
const names=xs=>xs.join(' · ')||'None';
function show(mode,id,unit){
 const key=[mode,id,'s','c','y','w'].map((v,i)=>i?el(v).value:v).join('/');
 const [p,e]=data[key];
 el(id+'t').textContent=(id==='a'?'Absolute limit':'Parent ratio')+' ≤ '+el(id).value+unit;
 el(id+'p').textContent=p.length?p.join(' · '):'No selection';
 el(id+'e').textContent='Eligible '+e.length+' · Open slots '+(2-p.length)+' | Waitlist '+names(e.filter(x=>!p.includes(x)));
 return e;
}
function update(){
 const a=show('absolute','a',' nM'),r=show('relative','r','×');
 el('both').textContent='Eligible under both policies  ·  '+names(a.filter(x=>r.includes(x)));
}
function preset(a,s){el('controls').reset();el('a').value=a;el('s').value=s;update()}
el('controls').onchange=update; update();
</script></html>"""

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--assays", type=Path)
    args = parser.parse_args()
    build(args.out, args.assays)
