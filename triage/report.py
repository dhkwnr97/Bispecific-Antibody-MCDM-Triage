"""Self-contained review page. No external scripts, telemetry or remote images."""

import json
from html import escape

from .io import read


def render(out, m):
    d = m["decision"]
    real = m["source"] == "historical"
    mode = "공개 실측값 재분석" if real else "합성 데이터 모의 실행 · 연구 해석 금지"

    def names(xs):
        return " · ".join(escape(x) for x in xs) or "없음"

    def fmt(x):
        return f"{float(x):.2f}" if x else "미측정"

    a = read(out / "absolute_policy.csv")
    r = read(out / "relative_policy.csv")
    rows = ""
    for x, y in zip(a, r, strict=True):
        if x["id"] != y["id"]:
            raise ValueError("Policy alignment")

        def flag(v):
            return (
                "<strong>선정</strong>"
                if v["selected"] == "True"
                else escape(v["flags"])
            )

        rows += f"<tr><td>{escape(x['id'])}</td><td>{fmt(x['max_nM'])}</td><td>{fmt(y['max_fold'])}</td><td>{flag(x)}</td><td>{flag(y)}</td></tr>"
    events = json.loads((out / "replay/timeline.json").read_text(encoding="utf8"))
    labels = {"quarantined": "오류 격리", "accepted": "반영", "duplicate": "중복 제외"}
    history = "".join(
        f"<tr><td>{e['batch']}차</td><td>{labels[e['status']]}</td><td>{e['active']}</td><td>{names(e['selected'])}</td><td>{names(e['relative'])}</td></tr>"
        for e in events
    )
    evidence = ""
    if real:
        h = m["h3"]
        b = m["binding"]
        t = m["transfer"]
        evidence = f"""<h2>모델을 후보 점수에서 제외한 근거</h2>
        <ul><li>H3 좌표 복원 {h["test"]}건의 중앙 오차는 {h["median_A"]:.2f} Å로 평균 구조 기준인 {h["baseline_A"]:.2f} Å보다 컸습니다.</li>
        <li>HER2 분류 AP는 {b["test"]["logistic"]["ap"]:.3f}이지만 조건을 충족한 SPR {b["selected_fits"]}건에서 점수와 −K<sub>D</sub>의 순위상관은 {b["rho_score_minus_kd"]:.3f}였습니다.</li>
        <li>GDPa4 {t["bispecific"]}건에서 AC-SINS 순위상관은 서열 예측 {t["ridge"]["rho"]:.3f}, 실측 부모 평균 {t["parent_measurement"]["rho"]:.3f}입니다. 두 방법의 입력 정보량이 다릅니다.</li></ul>
        <h2>후속 확인 요청</h2><p>NHC-HER2는 결합력 상한을 4 nM로 좁히면 탈락합니다. CHC-HER2는 SEC 응집 상한을 1%로 좁히면 탈락합니다. 각 후보의 취약 조건을 독립 배치에서 우선 확인합니다.</p>
        <p>부모 단독과 혼합 대조, 무관 항체를 포함해 조립 상태와 동시 결합, 세포 표적 의존성을 검토합니다. 배치별 원본 곡선과 제외 사유를 보존하고 기준 위반 시 해당 포맷을 보류합니다.</p>
        <p>출처 · Madsen et al., mAbs (2023), DOI 10.1080/19420862.2023.2189432, Tables 1–3. FIDA 곡선은 입력을 점검했으며 결합상수는 논문 표를 사용했습니다.</p>"""
    html = f"""<!doctype html><html lang="ko"><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1">
    <title>Bispecific Antibody MCDM Triage | v0.8.0</title>
    <style>body{{margin:auto;max-width:990px;padding:4vw;color:#18384a;background:#fbfcfd;font:16px/1.7 system-ui,sans-serif;word-break:keep-all}}
    h1{{font-size:clamp(25px,4vw,38px);line-height:1.2}}h2{{margin:1.5em 0 .5em;font-size:21px}}small,strong{{color:#04685a}}
    section{{display:grid;gap:1em;grid-template-columns:repeat(auto-fit,minmax(270px,1fr))}}article{{background:#16364d;color:white;border-radius:9px;padding:20px}}article+article{{background:#126459}}
    b{{display:block;font-size:21px;margin:.35em 0}}div{{overflow:auto}}table{{border-collapse:collapse;text-align:left;width:100%;font-size:14px}}th,td{{padding:8px;border-bottom:1px solid #ccdae0;white-space:nowrap}}th{{background:#edf3f5}}p,li{{font-size:15px}}@media print{{body{{padding:0}}h2,tr,article{{break-inside:avoid}}article{{color:#18384a;background:white!important;border:1px solid}}}}</style>
    <header><small>v0.8.0 &nbsp; / &nbsp; HER2 × PD-L1 &nbsp; / &nbsp; {mode}</small><h1>Bispecific Antibody MCDM Triage</h1></header>
    <section><article>절대 결합력 · 최대 5 nM<b>{names(d["absolute"]["selected"])}</b>두 항원에서 목표 결합력 충족</article>
    <article>부모 대비 · 최대 2배<b>{names(d["relative"]["selected"])}</b>기존 결합 특성 보존</article></section>
    <p>두 기준 동시 충족 포맷은 {names(d["both"])}입니다. 후속 확인 예산은 최대 두 자리입니다. 대조군은 별도이며 임상 효능이나 안전성을 추론할 수 없습니다.</p>
    <h2>포맷 10종의 판정 근거</h2><div><table><thead><tr><th>포맷</th><th>최대 K<sub>D</sub> (nM)</th><th>최대 배수</th><th>절대 기준</th><th>부모 기준</th></tr></thead><tbody>{rows}</tbody></table></div>
    <p>공통 조건은 회수량 ≥ 40 mg/L, CE 단량체 ≥ 95%, SEC 응집 ≤ 2%입니다. incomplete는 필수 측정값 결측을 뜻합니다. 사후 기준 162조합을 평가했습니다.</p>
    <h2>6회 모의 입고</h2><div><table><thead><tr><th>회차</th><th>처리</th><th>누적 행</th><th>절대 기준</th><th>부모 기준</th></tr></thead><tbody>{history}</tbody></table></div>
    <p>입고 시점과 이상치는 시연용입니다. 3차에는 CE 범위 오류를 주입했고 5차에는 직전 파일을 재전송했습니다. 두 사건 모두 기존 판정을 보존했습니다.</p>
    {evidence}</html>"""
    (out / "report.html").write_text(html, encoding="utf8")
