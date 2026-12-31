# Can a thermal measurement improve a two-slot shortlist?

**Retrospective research.** Two screening measurements can agree completely and still rank the least stable pair first. Adding the measured first thermal transition (Tm1) changed two of four competitive shortlists with complete inputs and follow-up. Both changed pairs retained more monomer after storage. A small deterministic rule captured the improvements and preserved the other two shortlists. These are development results from one published study.

## Use the tool

Run from the project root with Python 3.13. No installation is needed for the automatic command.

~~~bash
python -m triage.auto examples/thermal.csv
python -m triage.auto examples/quality.csv
~~~

The first input illustrates repeated measurements. The second illustrates the fallback without Tm1. Each run creates a fresh directory under `local/`. Open `report.html` to review the picks, range sensitivity and alternatives. Use `decisions.csv` for row-level results and `COMPLETE.json` for the input hash, routing reason and file checksums. The optional `--budget` defaults to two and `--out` accepts a new directory.

Use one comparable panel per CSV, one candidate per row. If present, the target, assay, format, purification stage and formulation fields must agree across the panel. Without those fields the program cannot verify comparability. Columns outside the recognized schema are listed as unused.

| Column | Meaning | If absent or blank |
|---|---|---|
| `candidate_id` | Unique label | Reject the file |
| `sec_monomer_pct` | Measured initial SEC monomer, 0–100 | Required header. A blank cannot qualify. |
| `tagg_C` | Measured aggregation onset in °C | Required header. A blank cannot qualify. |
| `tm1_C` | First measured thermal transition in °C | Optional. Never substitute Fab Tm, Tagg or a structural prediction. |

The [example](../examples/thermal.csv) uses vertical bars within a cell for repeats. Supported aliases include `Clone`, `SEC monomer (%)`, `Aggregation onset (C)` and `Tm1 (°C)`. Do not mix units or pool measurements across protocols. A PDB entry describes a structure. A melting transition depends on experimental conditions, including [formulation](https://doi.org/10.1177/1087057114565593). The tool makes no network request.

### One automatic decision

1. Use the median of each supplied measurement. Require SEC $s\ge95$ and Tagg $t\ge60$. A measured violation fails. Other incomplete screens remain unknown. Never backfill a slot from failed or unknown candidates.
2. Check every candidate that could pass at the upper endpoints of its supplied SEC and Tagg ranges. If any lacks Tm1 or spans both sides of 60 °C, apply the reference to the whole panel. This prevents missing measurements from conferring an advantage.
3. Otherwise prioritize the band with Tm1 at least 60 °C, then rank within each band by the reference score. Lower-band candidates remain eligible. Report ID-based cutoff decisions and flag ties. The earlier `triage.panel` command is unchanged.

$$
S(s,t)=\tfrac12\left[\min(1,(s-95)/5)+\min(1,(t-60)/20)\right].
$$

The band threshold draws on Table 1 of [Condado-Morales et al.](https://doi.org/10.1080/19420862.2024.2403156) after the original failures were known. We use inclusive thresholds. The paper's low-risk definitions use strict inequalities. One important candidate, Var33, sits at exactly 95% SEC. Requiring SEC above 95% reduces the larger gain from 31.44 to 23.35 percentage points (pp). This rule is a preference for exploratory triage, not a stability probability.

### What the uncertainty labels guarantee

Fix the route once from the complete ranges. Rank by the ordered pair of thermal band and score. Within a rectangular set of measured ranges, the screen and the ordering key are monotone. At the focal row's worst corner, count the *other* candidates whose best keys can tie or exceed its key. The row is necessary if it always passes and fewer than the budget can do so. At its best corner, count others whose worst keys strictly exceed its key. The row is possible if it can pass and that count is below budget. Unresolved screen inputs remain unknown unless a known violation excludes them. The implementation uses two sorted key arrays and binary search, avoiding enumeration of all joint measurement errors.

Membership refers to the supplied ranges and all cutoff ties among evaluable rows. A single reading is held fixed. Observed min–max ranges are neither confidence intervals nor estimates of between-lab uncertainty. Possible candidates need not be jointly selectable. The shortlist may change when missing evidence arrives.

## The biological question

In the mAb-scFvbiAb panel, Var31 and Var30 each exceed both Var34 and Var33 on SEC and Tagg. Every score that strictly respects this dominance gives the same pair under the same gates. A nonmonotone model can change the order, but its direction must be learned elsewhere. In biscFv, the two criteria disagree. The normalized SEC weight at the cutoff is $12/55$, obtained from $0.86w=0.24(1-w)$. This crossing is specific to this panel.

At 40 °C after one year, the first pair averaged 46.43% monomer versus 62.15% for uniform selection among the four qualifiers. The difference comprises 13.0536 pp more fragment area and 2.6682 pp more soluble aggregate area. Thus fragments account for 83.0% of the area gap. At 30 °C the aggregate contrast reverses while the fragment contrast stays positive. The SEC components sum to 100% among detected peaks. This identity establishes neither a molecular cause nor absolute mass recovery. In 18/69 records, reported initial SEC purity plus initial aggregate area exceeds 101%. We do not infer initial fragment area by subtraction.

A separate check fixes the first reference pick and draws the second uniformly from the remaining qualifiers. Scoring the second slot changes the **pair mean** by −16.25 pp for mAb-scFvbiAb and −7.50 pp for biscFv, but +3.15 pp for scFv-scFv. The additional slot can help or hurt.

## What the comparison found

The unit is an equally weighted panel. The four panels below have more than two qualifiers, complete Tm1 for those qualifiers and complete 40 °C follow-up. They include one control panel. The primary TNF panel has just one qualifier, so its screening benefit cannot distinguish rankings. IgG lacks three qualifying Tm1 readings and is reported separately. The remaining four panels have at most two qualifiers.

| Mean monomer area at 40 °C, % | mAb-scFvbiAb | biscFv | scFv-scFv | HzATNP controls | Mean difference vs reference, pp |
|---|---:|---:|---:|---:|---:|
| Reference | 46.43 | 38.96 | 72.75 | 82.24 | 0.00 |
| SEC only | 46.43 | 38.96 | 71.05 | 81.93 | −0.50 |
| Tagg only | 46.43 | 53.96 | 69.28 | 82.24 | +2.88 |
| Tm1 only | 77.87 | 53.96 | 69.28 | 80.15 | +10.22 |
| **Thermal priority** | **77.87** | **53.96** | **72.75** | **82.24** | **+11.61** |

The comparison is retrospective. The gains are concentrated in the two discovery panels. Excluding those two leaves zero average improvement for thermal priority. The same rule gains 1.67 pp on average at 30 °C. The temperatures share constructs. They are not independent replications.

| Model trained on other formats | SEC and Tagg, 40 °C | With Tm1, 40 °C | SEC and Tagg, 30 °C | With Tm1, 30 °C |
|---|---:|---:|---:|---:|
| Bayesian linear shrinkage | +3.05 | +10.67 | −0.18 | +1.21 |
| Hierarchical Gaussian regression | −0.70 | +10.67 | 0.00 | +1.08 |
| Radial basis Gaussian process | −1.51 | +9.91 | −0.30 | +0.40 |
| One-unit Bayesian neural network | −0.70 | +10.22 | −0.19 | +0.31 |

Cells are equal-panel differences from the original score in pp. The primary comparison matches the training rows for both input sets. Adding every usable two-feature row leaves the primary 40 °C two-feature picks unchanged. On the separate IgG panel a two-input Gaussian process reaches 84.23% versus 70.86% for the reference, but SEC alone spans 83.22–84.23%. It would be premature to switch models based on one favorable panel.

Across 21 within-panel budgets from one through the eligible count minus one, the thermal rule improves nine, ties ten and loses two at 40 °C. Both losses occur in scFv-scFv at budgets eight and nine. At 30 °C the counts are seven, ten and four. These budgets overlap. They provide sensitivity checks, not additional samples.

## Model specification and checks

**Split.** Leave the entire test label out. Always remove IgG and scFv-scFv together because their ordered Tagg sequences coincide in all 11 positions. The explanation for that overlap is unknown. Exclude Var21–23 from the primary dataset. Fit on observed outcomes with complete inputs across the measured range, including candidates that failed screening. A sensitivity fit restricts training to qualifiers. Test rankings are always restricted to the same eligible set. Labels may share scaffolds and protocols, so holding out a format does not isolate a new study. Wilkinson and Kaur have no role in fitting, selection or evaluation of these new methods.

**Priors.** Use $z=((s-95)/5,(t-60)/10,(Tm1-60)/10)$, dropping the last coordinate in two-input fits. For each temperature separately set $u=(y-70)/10$, where $y$ is observed monomer area in percent. The fixed intercept has a zero-mean Gaussian prior with variance 4 in scaled units. The baseline residual SD is one scaled unit (10 pp). Repeat with 5 and 20 pp. These are analytical assumptions, not measured assay errors. Posterior means rank candidates and are not bounded predictions of percentages.

$$
\widehat y_*=70+10K_{*X}(K_{XX}+\sigma^2 I)^{-1}u.
$$

Use a linear solve. For the linear prior, $K_{ij}=4+z_i^\top z_j$. The hierarchical model adds $\mathbf{1}(g_i=g_j)(1+z_i^\top z_j)$, giving each format its own intercept and slopes with unit prior variances. An unseen format shares only the global component with training rows. The Gaussian process uses $4+\exp(-\|z_i-z_j\|^2/2)$.

The finite Bayesian neural network uses one hidden unit $h=\tanh(w^\top z+b)$, a Gaussian output weight with unit variance and the same intercept prior. Assign equal prior mass to each nonzero vector in $\{-1,0,1\}^d$ and each bias in $\{-1,0,1\}$. For each hidden configuration use $K=4\mathbf1\mathbf1^\top+hh^\top$. Average posterior means with weights proportional to the Gaussian marginal likelihood. Sign-reflected configurations give identical predictions, so the implementation evaluates one per pair. This is exact summation under a deliberately small prior. Tests compare it to full enumeration in weight space.

**Predictive uncertainty.** Leave both discovery panels out simultaneously. With 46 training rows at 40 °C, every three-feature fit recovers the two priority selections. For a fixed contrast $c$ of the two sample means, shared candidate weights cancel. The hierarchy includes the random effect for the new format and one future residual per unique candidate.

$$
V=100c^\top[K_{**}+\sigma^2 I-K_{*X}(K_{XX}+\sigma^2 I)^{-1}K_{X*}]c.
$$

| Joint holdout at 40 °C | Predicted gain, pp | 95% predictive interval, pp | Model probability of positive gain | Observed gain, pp |
|---|---:|---:|---:|---:|
| mAb-scFvbiAb | +13.34 | −28.84 to +55.53 | 73.2% | +31.44 |
| biscFv | +4.44 | −18.00 to +26.88 | 65.1% | +15.00 |

Both intervals include zero. Across residual SDs from 5 to 20 pp the respective probability ranges are 60.0–84.8% and 57.9–69.8%. They are model-dependent sensitivities, not calibrated success rates. The priority rule itself was chosen after outcome inspection. Changing the training split cannot remove that selection bias.

## Reproduce

With the project dependencies installed, run the following commands in a fresh checkout.

~~~bash
python -m unittest tests.test_auto tests.test_transfer
python -m research.v014.transfer --out local/thermal-replay
~~~

- [All 564 comparison rows](thermal/transfer.csv) report the candidate IDs, tie counts, outcome means and paired bounds relative to the reference. `base` holds out a format, `both` excludes both motivating formats, `pass` trains only on qualifiers, `all2` uses every complete two-input record, and `noise5` and `noise20` change the assumed residual SD. The suffix 2 or 3 counts inputs. Model scores are rounded to nine decimal places before tie enumeration. Blank monomer values indicate unresolved outcomes. The bounds let a missing outcome vary over 0–100 with the same value in both selections. Tied sets receive equal weight in the mean.
- [Predictive checks](thermal/contrast.csv) and [all nontrivial budgets](thermal/budget.csv) use the same input snapshot. The CSV rows are scenarios and methods, not independent experiments.
- [Source audit](STABILITY.md) and [derived Tm1 margins](stability/tm1.csv). Credit to Itzel Condado-Morales et al., *A comparative study of the developability of full-length antibodies, fragments, and bispecific formats reveals higher stability risks for engineered constructs*, mAbs (2024), [Dataset S2](https://doi.org/10.1080/19420862.2024.2403156), [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/). The additional column subtracts 60 °C from the measured Tm1 and preserves missing values. Derived data and result tables retain the noncommercial terms. No source workbooks, private records or model weights are required for this replay.
