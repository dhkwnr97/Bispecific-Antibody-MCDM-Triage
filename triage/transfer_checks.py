"""Separate checks for five published tables, with no pooled cohort."""

import numpy as np
from scipy.stats import spearmanr

from .io import ROOT, checked, dump, read, save
from .study import kd, require


def scalar_nm(components):
    """Refuse ambiguous kinetic reductions and undocumented units."""
    require(len(components) == 1, "A single component is required")
    record = components[0]
    require(record["unit"] in ("nM", "uM"), "Unsupported KD unit")
    value = float(record["KD"]) * (1000 if record["unit"] == "uM" else 1)
    require(np.isfinite(value) and value > 0, "Invalid KD")
    return value


def audit(external, panel, out):
    for row in read(ROOT / "docs" / "external_inputs.csv"):
        checked(external / row["file"], row["sha256"])

    def data(code, n):
        rs = read(external / ("PMC" + code + ".csv"))
        require(len(rs) == n, "Unexpected table length")
        return rs

    def col(rs, k):
        return np.array([float(r[k]) for r in rs])

    loh = data("10324450", 8)
    require(
        len({r["format"] for r in loh}) == 8,
        "Repeated format",
    )
    for stage in ("protA", "cex"):
        require(
            np.max(
                abs(
                    sum(
                        col(loh, stage + "_" + f + "_pct")
                        for f in ("HMW", "mono", "LMW")
                    )
                    - 100
                )
            )
            < 0.03,
            "Purity fractions do not sum to 100 percent",
        )
    x = np.maximum(col(loh, "bli_HER2_KD_nM"), col(loh, "bli_CD3ED_KD_nM"))
    y = col(loh, "killing_EC50_nM")
    z = data("5037989", 9)
    a = data("9036444", 5)
    require(
        sum(bool(r["EGFR_nM"] and r["PDL1_nM"]) for r in a) == 3,
        "Incorrect numerical binding coverage",
    )
    b = data("9724730", 5)
    require(
        sum(r["target_channel"] == "FIX" and r["mode"] == "ternary" for r in b) == 2,
        "Expected two ternary FIX components",
    )
    same = data("9558742", 6)
    overlap = []
    for r, n in zip(same[2:5], ("CHC-PDL1", "CLC-PDL1", "CHC-CLC-PDL1")):
        diff = [
            abs(float(r[k]) - panel[n][j])
            for k, j in zip(["pd_nM", "pd_with_her_nM", "her_nM", "her_with_pd_nM"], kd)
        ]
        overlap.append(
            dict(
                figure_row=r["fig2B_row"],
                candidate_match=n,
                within_0p1=sum(d <= 0.100001 for d in diff),
                max_abs_difference_nM=max(diff),
            )
        )
    save(out / "overlap.csv", overlap)
    require(
        sum(o["within_0p1"] for o in overlap) == 12,
        "Overlap check failed",
    )
    ext = dict(
        format_count=len(loh),
        worst_BLI_max_min=x.max() / x.min(),
        cell_EC50_max_min=y.max() / y.min(),
        rho_worst_vs_cell=spearmanr(x, y).statistic,
        top2_overlap=len(set(x.argsort()[:2]) & set(y.argsort()[:2])),
        thermal_mAb_rho_Tm1_loss40=spearmanr(
            col(z, "DSC_Tm1_C"), col(z, "SEC_loss40_pct")
        ).statistic,
        thermal_mAb_rho_Tm1_HMW40=spearmanr(
            col(z, "DSC_Tm1_C"), col(z, "SEC_HMWchange40_pct")
        ).statistic,
    )

    require([r["unit"] for r in b] == ["uM", "uM", "nM", "nM", "nM"], "Mixed units")
    ext["IGG1_rho_Tm1_loss40"] = spearmanr(
        col(z[2:], "DSC_Tm1_C"), col(z[2:], "SEC_loss40_pct")
    ).statistic
    ext["within_valency_n"] = {
        v: sum(r["valency"] == v for r in loh) for v in ("1+1", "2+1", "2+2")
    }
    ext["biphasic_FIX"] = "no scalar ratio"
    ext["FX_ternary_over_binary"] = scalar_nm(
        [r for r in b if r["target_channel"] == "FX" and r["mode"] == "ternary"]
    ) / scalar_nm(
        [r for r in b if r["target_channel"] == "FX" and r["mode"] == "binary"]
    )
    dump(out / "external_checks.json", ext)
