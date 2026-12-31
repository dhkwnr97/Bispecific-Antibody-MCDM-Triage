# Bispecific Antibody MCDM Triage

**Which two antibodies would you advance, and could measurement variation change the shortlist?** Give the tool one CSV of comparable candidates. It screens the panel, ranks qualifiers and explains each selection in a local HTML report.

## When to use Antibody Triage

Use it after initial purification, when your team can afford to follow up only a few candidates from a comparable panel. It answers three questions. Which candidates clear both quality gates? Which ones fit the budget? Could plausible measurement variation change the last pick?

**In a seven-candidate case study, the revised shortlist retained 77.87% mean monomer area after one year at 40 °C, up from 46.43%.** Both shortlists used two slots. Across the four panels evaluated below, the mean gain was 11.61 percentage points. These results come from one retrospective study. They do not establish prospective shelf life, binding potency or clinical performance.

![One-year monomer area for the reference and thermal priority shortlists in four panels](docs/thermal_summary.svg)

## Start here · v1.0.0

Try [example.csv](https://github.com/dhkwnr97/Bispecific-Antibody-MCDM-Triage/releases/download/v1.0.0/example.csv) first. Choose the file for your app **once**. The same screening code runs in every package. There is no model menu.

| Where you work | Download | First step |
|---|---|---|
| ChatGPT with plugin import, Codex or Claude Code | [antibody-triage.zip](https://github.com/dhkwnr97/Bispecific-Antibody-MCDM-Triage/releases/download/v1.0.0/antibody-triage.zip) | In ChatGPT web, open Plugins and choose Add ZIP file if available. For coding clients see the [setup guide](docs/DESKTOP.md). |
| Claude Desktop | [antibody-triage.mcpb](https://github.com/dhkwnr97/Bispecific-Antibody-MCDM-Triage/releases/download/v1.0.0/antibody-triage.mcpb) | Install the extension, choose a dedicated folder and put the CSV there. |
| Terminal or local MCP client | [triage.pyz](https://github.com/dhkwnr97/Bispecific-Antibody-MCDM-Triage/releases/download/v1.0.0/triage.pyz) | Run `python triage.pyz --demo` in the download directory. |

> Use Antibody Triage on example.csv. Pick two candidates, explain whether the second pick could change, and give me the report and decision table.

**Expected answer** · Lead-B and Lead-C. The supplied measurement ranges allow Lead-D to replace Lead-C. Open `report.html` for the explanation, `decisions.csv` for every candidate and `COMPLETE.json` for the decision record and file hashes.

Use one UTF-8 CSV per comparable panel. Include a unique `candidate_id`, initial SEC monomer percentage (`sec_monomer_pct`, 0–100) and aggregation onset in °C (`tagg_C`). The first thermal transition (`tm1_C`) is optional. The runner needs Python 3.11+ in its execution environment and uses only the standard library. Client permissions and file access vary. [Setup, privacy and troubleshooting](docs/DESKTOP.md) · [SHA-256 checksums](https://github.com/dhkwnr97/Bispecific-Antibody-MCDM-Triage/releases/download/v1.0.0/SHA256SUMS.txt)

### Run the published measurements

Download [mAb-scFvbiAb.csv](examples/mAb-scFvbiAb.csv) and the CLI above. The CSV contains initial measurements only. It is adapted from [Condado-Morales et al., Dataset S2](https://doi.org/10.1080/19420862.2024.2403156) under [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/). Use your own approved measurements for commercial work.

~~~bash
python triage.pyz mAb-scFvbiAb.csv
~~~

The report selects **Var34 and Var33**. Compare them with the reference pair, Var31 and Var30. The latter two started with more monomer and higher aggregation onset, but their first thermal transitions were 54.23 and 49.58 °C. Var34 and Var33 reached 66.89 and 66.24 °C. This contrast explains why adjusting the original weights alone could not recover the better pair.

[Data companion](https://github.com/dhkwnr97/Bispecific-Antibody-MCDM-Triage/releases/download/v1.0.0/Antibody-Triage-data-v1.0.0.zip) · [Source register, transformations and reuse conditions](docs/DATA.md) · [Detailed numerical methods](docs/THERMAL.md)

Use the companion to run 11 panels covering 73 variants and compare the generated reports with the archived decisions. Open the follow-up table only after making a selection. A useful second exercise is the TNF panel. Only Var27 qualifies, so one slot stays empty.

For a source-level check, install the research dependencies and `pypdf==7.4.2`, set `AB_RAW` to the source collection, and run `python -m unittest research.v014.test_sources`. The optional adapters check the source digests. No PDF reader is required for the desktop packages.

## How thermal priority changed the shortlist

**At a budget of two, thermal priority increased the mean one-year monomer area by 11.61 percentage points at 40 °C across four panels.** The same comparison at 30 °C gave +1.67 points. Each panel has equal weight. The four panels include a control group and come from one retrospective study.

| Panel | Qualifiers | Original pair | Thermal pair | Reference | Thermal priority | Change at 40 °C |
|---|---:|---|---|---:|---:|---:|
| mAb-scFvbiAb | 4 | Var31, Var30 | Var34, Var33 | 46.43% | 77.87% | **+31.44 pp** |
| biscFv | 3 | Var47, Var45 | Var48, Var47 | 38.96% | 53.96% | **+15.00 pp** |
| scFv-scFv | 10 | Var64, Var69 | Same | 72.75% | 72.75% | 0.00 pp |
| HzATNP controls | 8 | Var5, Var7 | Same | 82.24% | 82.24% | 0.00 pp |
| Equal-panel mean | | | | **60.10%** | **71.71%** | **+11.61 pp** |

### The biological signal

Two candidates had higher initial purity and aggregation onset than both alternatives, yet gave the lowest mean monomer area of the six possible pairs after storage. No adjustment of positive weights could reverse that ordering. **Excess fragment area accounted for 83% of the gap from a random pair** in this panel.

The benchmark compares a rule using the first thermal transition (Tm1) with Bayesian regression, a hierarchical model, a Gaussian process and a small Bayesian neural network. When the two motivating formats were held out together, all four models recovered the same improved pairs at 40 °C with Tm1. None recovered the larger improvement from SEC and Tagg alone under the primary settings.

### What repeated measurements added

Among 160 GDPa4 triplicates, the median within-candidate Tm1 range was 0.12 °C, but the maximum was 6 °C. Two ranges crossed the 60 °C boundary. Each triplicate came from a single plate, so these ranges cannot establish between-plate reproducibility. This is why an ambiguous thermal band triggers a common SEC and Tagg ranking for the panel. The tool never looks up or imputes a missing Tm1.

Initial size-exclusion chromatography (SEC) captures purity. Aggregation onset (Tagg) describes when aggregation starts under thermal stress. Neither directly measures later fragmentation. The first thermal transition can flag a different liability. In the first panel, fragments accounted for 13.05 points and soluble aggregates for 2.67 points of the 15.72-point shortfall. These are relative chromatogram areas. They cannot identify a causal cleavage mechanism or absolute mass recovery.

### From measurements to a decision

1. Take the median of each supplied measurement. Keep candidates with SEC monomer $s_i\ge95$ percent and Tagg $t_i\ge60$ °C. Leave unfilled slots open.
2. Scale both margins to the targets of 100% and 80 °C. The reference gives them equal weight.

$$
S_i=\frac12\left[\min\left(1,\frac{s_i-95}{5}\right)+\min\left(1,\frac{t_i-60}{20}\right)\right].
$$

3. If all potential qualifiers have a resolved first transition, set $R_i=1$ when Tm1 is at least 60 °C and $R_i=0$ otherwise. If any Tm1 is missing or crosses the boundary, set $R_i=0$ for the entire panel. Rank by decreasing $(R_i,S_i)$, comparing the band first and then the score. Candidate ID makes exact ties reproducible.
4. Check each row at its least and most favorable measurement bounds, allowing every cutoff tie. Report whether membership is necessary, possible, excluded or unknown. A single observation stays fixed. These labels are conditional on the supplied ranges.
5. In the retrospective benchmark, hold the budget and eligible pool fixed. Compare observed mean monomer area of the chosen sets $A$ and $B$ in percentage points.

$$
\Delta=\frac{1}{k}\left(\sum_{i\in A}y_i-\sum_{i\in B}y_i\right),\qquad |A|=|B|=k.
$$

### Model comparison

| Mean gain over the reference at 40 °C | SEC and Tagg | With measured Tm1 |
|---|---:|---:|
| Bayesian linear shrinkage | +3.05 pp | +10.67 pp |
| Hierarchical Bayesian regression | −0.70 pp | +10.67 pp |
| Gaussian process | −1.51 pp | +9.91 pp |
| One-unit Bayesian neural network | −0.70 pp | +10.22 pp |
| Automatic rule | 0.00 pp | **+11.61 pp** |

The fitted models hold out the test format. The automatic rule has no fitted coefficients. Sorting by Tm1 alone matched both gains but changed the other two shortlists. The rule was designed after inspecting this study, so the held-out fits do not establish independent validation. Both hierarchical predictive intervals include zero.

<details>
<summary>Where screening and ranking differ</summary>

The original five-candidate TNF panel left a single qualifier. The +2.06 pp benefit over a uniform draw came entirely from screening. In a separate retrospective check on [Wilkinson et al.](https://doi.org/10.1371/journal.pone.0260954), the reference selected a pair averaging 94.00% monomer at day 14 versus 94.46% for a uniform pair. Only one of five [Kaur et al.](https://doi.org/10.1136/jitc-2024-011323) constructs qualified. Neither study was used to fit or validate the new thermal rule. Across 21 overlapping budgets at 40 °C, the rule improved nine, matched ten and decreased two by less than 0.20 pp.

</details>

### Try the automatic workflow

Run from the repository root with Python 3.13. The automatic command uses only the standard library.

~~~bash
python -m triage.auto examples/thermal.csv
~~~

Open the printed report path. The [synthetic example](examples/thermal.csv) selects Lead-B and Lead-C. Lead-B remains selected throughout the supplied ranges. Lead-D can replace Lead-C. The report includes a CSV decision table and a JSON record in the same directory.

For your own panel, provide `candidate_id`, `sec_monomer_pct` and `tagg_C`. Add `tm1_C` when measured. Separate repeats with `|` in one cell. The tool uses measured Tm1 only when all possible qualifiers have an unambiguous band. Otherwise it falls back to the reference for the entire panel and explains why. No model selection, sequence lookup or configuration file is required.

[Read the methods and limits](docs/THERMAL.md) · [Review every comparison](docs/thermal/transfer.csv) · [Check predictive uncertainty](docs/thermal/contrast.csv) · [Inspect the code](research/v014/transfer.py)

### Input and output contract

Use one UTF-8 CSV per comparable panel. Keep targets, assay protocol, format, formulation and purification stage consistent. Use one unique candidate ID per row. Leave unavailable measurements blank. No antibody sequences, PDB files or training data are required.

~~~csv
candidate_id,sec_monomer_pct,tagg_C,tm1_C
Lead-A,99.6,70,53|54|55
Lead-B,99.1,68,65|66|67
Lead-C,97.1|97.3|97.5,65,62
Lead-D,96.8|97.1|97.4,65,63
~~~

| Input | Unit | What happens if a value is missing? |
|---|---|---|
| `candidate_id` | Unique text | The file is rejected. |
| `sec_monomer_pct` | Initial SEC monomer, 0–100% | Required header. The row cannot qualify. |
| `tagg_C` | Aggregation onset, °C | Required header. The row cannot qualify. |
| `tm1_C` | First thermal transition, °C | Optional. The panel may revert to reference scoring. |

| File in the new run directory | What the user gets |
|---|---|
| `report.html` | Offline shortlist, slot explanations, alternatives and measurements worth checking |
| `decisions.csv` | Every candidate, screen status, measurement ranges, rank, membership and selection |
| `COMPLETE.json` | Applied rule, fallback reason, ignored columns, budget, selected IDs and SHA-256 checksums |

The tool supports experimental planning. It does not predict clinical efficacy. For the data source and reuse terms, see [Condado-Morales et al., Dataset S2](https://doi.org/10.1080/19420862.2024.2403156) and the [derived-data notice](docs/THERMAL.md#reproduce).

<details>
<summary>Earlier reference study · v0.13.1</summary>

## Does ranking beat a single measurement? · v0.13.1

The primary five-candidate panel leaves one qualifier. Both methods choose Var27. At 40 °C the selection exceeds a uniform one-slot draw by 2.06 percentage points in expected monomer area after a year. Screening accounts for the entire difference.

A second panel exposes a failure. Among four eligible mAb-scFvbiAb candidates, all three rankings choose the lowest-performing pair, 15.72 percentage points below the uniform expectation. The analysis keeps both findings visible.

[See the fixed-budget comparison](docs/BENCHMARK.md) · [Inspect every subset](docs/stability/subsets.csv) · [Check sensitivity to measurement error](docs/stability/envelope.csv)

~~~bash
python -m triage.benchmark --out local/benchmark
~~~

</details>

## One-year stability audit · v0.13.0

**One of five biparatopic TNF constructs qualified.** Var27 had 73.13% monomer by SEC area after a year at 40 °C. A second slot stayed open. Including three single-epitope controls would also select Var22. With one eligible candidate, this panel cannot distinguish ranking methods after screening.

[Read the evidence audit](docs/STABILITY.md) · [Inspect decisions](docs/stability/decisions.csv) · [Check endpoints](docs/stability/stability.csv)

Replay with Python 3.13 and the standard library from the repository root.

~~~bash
python -m triage.stability --out local/stability
~~~

## Try your own panel · v0.12.0

From the repository root with Python 3.13, run the following examples. The panel command uses only the standard library. Choose a fresh output directory for each run.

```bash
python -m triage.panel examples/codv.csv --profile full --objective absolute --out local/full
python -m triage.panel examples/codv.csv --profile reduced --objective absolute --out local/reduced
python -m triage.panel examples/quality.csv --profile custom --config examples/quality.json --out local/quality
```

| Same 11 IL-4 × IL-13 constructs | Pass | Fail | Unknown | Two available slots |
|---|---:|---:|---:|---|
| Full requirements | 0 | 8 | 3 | Both open |
| Explicitly reduced requirements | 3 | 8 | 0 | T1-12 and T1-14 |

The [source table](https://doi.org/10.1080/19420862.2016.1162932) lacks CE monomer percentages and paired conditional affinities. Eight rows already fail a known gate. The reduced policy asks only about yield, SEC aggregation and two separate binding measurements. Yield alone picks the same two among the three eligible candidates. This retrospective exercise tests transfer of the input and decision rules. The effect of uncertainty on predictive performance remains open.

**Start here** · [CSV templates, rules and mathematics](docs/PANELS.md) · [Evidence from eight papers](docs/PANEL_EVIDENCE.md) · [Full template](examples/full.csv) · [Column mapping](examples/quality.json)

The original Colab and historical commands below retain the HER2 × PD-L1 analysis. The general CSV command uses point estimates. The curve-level uncertainty bounds remain specific to the archived FIDA experiment.

## Original case study

**Ten HER2 × PD-L1 formats. Two follow-up slots. Which binding requirement should decide who gets them?**

A 5 nM ceiling selects **NHC-HER2 and CHC-HER2**. Preserving parental binding within twofold selects **NHC-PDL1 and CHC-PDL1**. No format meets both requirements. The change comes from the choice of reference, even with identical quality gates and equal weights.

[**Run in Google Colab**](https://colab.research.google.com/github/dhkwnr97/Bispecific-Antibody-MCDM-Triage/blob/main/notebooks/shortlist.ipynb) · [Preview the executed notebook](notebooks/shortlist.ipynb) · [Read the decision memo](docs/REVIEW.md) · [Check CI](https://github.com/dhkwnr97/Bispecific-Antibody-MCDM-Triage/actions/workflows/verify.yml)

![Four formats clear quality screening. Both HER2 scaffolds fall below 5 nM, while both PD-L1 scaffolds fall below twice their parental values.](docs/shortlists.svg)

**Try it.** In Colab, choose **Runtime → Run all**. In the last code cell, lower the absolute limit to 4 nM. Only CHC-HER2 remains under that rule. Now lower the SEC limit to 1% as well. Both slots stay open. The notebook uses derived summaries of published measurements and runs without downloads, package installation or a GPU. The full analysis also covers raw titrations, structural contacts and independent model evaluations.

## How much depends on the pairing of measurements? · v0.11.0

**NHC-HER2 passes the observed 5 nM gate. How stable is that call?** The archived titrations support a technical pass frequency of **88.55–89.60%** across every possible pairing of the resampled curves. With a twofold parental gate the same format spans **0–72.05%**. The source of sensitivity moves from the HER2 measurements to the PD-L1 measurements and their shared reference.

![Technical pass frequency ranges under unknown dependence, with product benchmarks and a fixed-parent sensitivity analysis](docs/bounds.svg)

**Read the figure.** Each range holds the individual curve distributions fixed. The diamond assumes independent curves while sharing the same parental value across both conditions of an arm. The thin gray mark substitutes the fitted parent for every draw. The dashed line is an example decision preference. The first two rows show the two formats meeting 5 nM in the original table. [All 36 scenarios](docs/results/bounds.csv) include the other formats, stricter and looser limits and fixed-reference controls.

### Reproduce the analysis

From a checkout with the [Python environment](#run-locally), run the following commands with fresh output directories.

```bash
python -m triage.study --out local/decision-study
python -m triage.dependence --out local/dependence
```

| Decision | What the analysis provides | What the result means |
|---|---|---|
| Eligibility | [Panel](docs/panel.csv) → observed gates. [72 arm summaries](docs/results/arms.csv) → candidate ranges. | A measurement clears a specified limit. The range describes sensitivity to how technical draws are paired. |
| Prioritization | [Possible pairs and minimax regret](docs/results/pairs.csv) under stated weights. | Compare only the formats that pass. A large uncertainty interval earns no extra points. |
| Experimental design | [Curve reassignment](docs/results/redraw.csv), fixed-parent comparison and [144 loss scenarios](docs/results/loss.csv). | Identify a consequential assumption to check. Predicting the benefit of a future experiment requires additional data. |

The second command writes `bounds.csv`, `loss.csv`, `bounds.svg` and a completion manifest. Pass `--raw "$TRIAGE_RAW"` to refit the 42 historical curves, reconstruct the arm summaries, verify their digest and emit the actual resampled pairing counts. Raw workbooks and intermediate count runs remain local. See the [derivation, tests and data requirements](docs/DEPENDENCE.md).

### Deriving the pass range

**1. Keep the shared parent.** For one format and one antigen, let $X,Y$ be the two apparent binding measurements, alone and with the other antigen present. A draw passes if both are at most $T$. Use $T=5$ nM for the absolute example or $T=2P$ with a common parental draw $P$ for the relative example. Keep quality measurements fixed. Each curve has $N=2000$ technical resamples.

**2. Count feasible matches.** Sort the threshold slots $T_1\le\cdots\le T_N$. Let $a_j$ and $b_j$ count values of $X$ and $Y$ that are at most $T_j$. The minimum and maximum numbers of slots where both pass are

$$
L=\max\left(0,\max_j(a_j+b_j-N-j+1)\right),\qquad
H=\min_j\left(N-j+\min(a_j,b_j)\right).
$$

The lower bound counts slots that cannot be covered by a failure. The upper bound counts slots that can be covered by two successes. Nested thresholds make both attainable. Under independent sampling of the three curves the benchmark is

$$
p_0=\frac{1}{N^3}\sum_{j=1}^{N}a_j b_j.
$$

The product is taken **inside** the sum. Multiplying two unconditional pass rates would lose the shared denominator. For the two distinct antigen blocks, the candidate needs both to pass. The sharp range and independent-block benchmark are

$$
\left[\frac{\max(0,L_1+L_2-N)}{N},\frac{\min(H_1,H_2)}{N}\right],
\qquad p_{0,1}p_{0,2}.
$$

These bounds apply to one candidate and one rule at a time. They are neither confidence intervals nor bounds on the whole shortlist.

**3. Distinguish a preference from a measurement.** For an illustrative prediction of whether a technical draw passes, assign loss $r$ to a false pass and 1 to a missed pass. Predicting pass costs $r(1-p)$ in expectation and predicting fail costs $p$. The break-even frequency is $r/(1+r)$. At $r=9$, both PD-L1 scaffolds exceed 90% throughout the twofold range. NHC-HER2 remains below 90% at 5 nM despite clearing the measured gate. Reporting that distinction leaves the measured shortlist intact.

## What changes a decision? · v0.10.0

**The source of uncertainty depends on the binding requirement.** At 5 nM the two slots depend entirely on eligibility. At 25 nM four formats qualify and the preferred pair depends on the trade-offs. This release separates the admission rule, the choice among eligible formats and the sensitivity of that choice to individual measurements.

[Download the offline decision atlas](https://raw.githubusercontent.com/dhkwnr97/Bispecific-Antibody-MCDM-Triage/main/docs/atlas.html) · [Methods and evidence](docs/STUDY.md) · [Paired contrasts](docs/results/contrasts.csv) · [Reproducibility checks](docs/results/uncertainty.csv)

Save the HTML file and open it locally. Try 23 and 25 nM at 2% SEC. Both settings admit the same four formats. In the earlier formula the eligibility limit also divided the binding score, shifting second place from CHC-HER2 to NHC-PDL1 at 24.176 nM. Freezing the scoring scales keeps NHC-PDL1 second at both limits. The limits illustrate how the algorithm responds to policy changes.

### Run the study

With the [local environment](#run-locally) installed, run the following command in the repository root. Choose an unused output directory.

```bash
python -m triage.study --out local/decision-010
```

| Question | Inputs and method | Outputs |
|---|---|---|
| Who qualifies? | [Ten derived rows](docs/panel.csv) with margins, observed-condition counts and worst binding values. Preserve missing evidence. Evaluate each requirement independently. | `eligibility.csv`, `counterfactuals.csv` |
| Who should go first? | Hold scoring scales fixed. Enumerate pairs. Solve for a common feasible weight vector and evaluate worst-case regret at the vertices. | `thresholds.csv`, `ranks.csv`, [`pairs.csv`](docs/results/pairs.csv) |
| Which observations deserve scrutiny? | Optional historical run with four titration workbooks, a separate complex-sizing workbook and the assay table. Refit, omit one concentration at a time, then perturb each curve across shared draws. | `refits.csv`, `contrasts.csv`, `directional_contrast.csv`, `sizing.csv`, `redraw.csv`, `uncertainty.csv` |

Every successful run writes `COMPLETE.json` with output hashes. The [historical instructions](docs/STUDY.md) explain the optional inputs and the external table checks. The original Colab and `python -m triage` retain the earlier scoring policy for reproducibility.

### What the measurements show

- **Binding context.** For NHC-HER2, apparent PD-L1 KD rises from 0.423 to 0.675 nM with HER2 present. The ratio is 1.595 (technical 95% interval 1.388–1.855). Nine of nine complete formats have a larger shift ratio in the PD-L1 labeling direction. Antigen identity and labeling direction remain confounded.
- **Preference uncertainty.** At 25 nM with each weight at least 0.1, only two pairs can be optimal. NHC-HER2 belongs to both. Removing the lower bound permits all six pairs. A grid win count and a minimax decision answer different questions.
- **Measurement sensitivity.** At 5 nM, reassigning the NHC-HER2 single-antigen HER2 draws changes the legacy shortlist in 18.50% of comparisons. At twice the parental value the largest rate is 10.83% for the shared PD-L1 sdAb-Fc parent. These rates do not predict the benefit of a new experiment.

### From a trace to a shortlist

**1. Fit and separate two sources of binding loss.** For concentration $x$, fit free and bound radii $a,b$ and apparent dissociation constant $K$ to the concentration means. A one-dimensional search over $h$ leaves an ordinary least-squares fit at each step.

$$
R(x)=a+(b-a)\frac{x}{x+h},\qquad K=h\,a/b.
$$

With the same labeled antigen, let $K_0$ be the single-antigen fit, $K_1$ the fit with the other antigen present and $P$ the matched parental fit. This identity separates the starting difference from the conditional shift.

$$
\log_2(K_1/P)=\log_2(K_0/P)+\log_2(K_1/K_0).
$$

For NHC-HER2 on PD-L1, the baseline ratio of 1.312 and the conditional ratio of 1.595 multiply to 2.092 before rounding. We report these terms separately to avoid counting the same loss twice. A change in apparent radius from a separate sizing run is supporting evidence.

**2. Admit before scoring.** Take the maximum $t_i$ across four measured conditions, either in nM or after dividing each condition by its matched parent. Eligibility requires complete measurements, all three quality checks and $t_i\le T$. A known failure takes precedence over any remaining unknowns. Missing evidence alone puts a candidate on hold.

**3. Fix the scale, then vary the preference.** Let $Y,C,S$ be yield in mg/L, CE monomer percent and SEC aggregate percent. Clip each coordinate to $[0,1]$. The illustrative scoring anchor $L$ is 25 nM or 3-fold even when the admission limit $T$ changes.

$$
u_i=\mathrm{clip}\left(\left[1-\frac{40}{Y_i},\frac{C_i-95}{5},1-\frac{S_i}{2},1-\frac{t_i}{L}\right],0,1\right).
$$

For two admitted formats in pair $A$, define $U_A=\sum_{i\in A}u_i$. Both slots count equally. A pair is possible if **one** weight vector makes it at least as good as every competing pair. We check feasibility with a linear program. The largest regret occurs at a vertex of the weight region because each competing difference is linear.

$$
W_f=\{w:\sum_j w_j=1,\ w_j\ge f\},\qquad
R(A)=\max_{w\in W_f}\max_B w^\top(U_B-U_A).
$$

At 25 nM with $f=0.1$, the two HER2 scaffolds win 43 of 84 grid settings. The NHC pair wins 41 but has smaller maximum regret (0.358 vs. 0.452). Use frequency for a declared distribution of preferences and regret for protection against its worst permitted choice. When fewer than two qualify, leave the unused slots open.

**4. Quantify disagreement.** Resample readings within each curve and concentration. Reuse a parental draw wherever that parent appears. Cross 2,000 technical draws with three limits and 84 weight vectors per policy. Let $p_s$ be the frequency of unordered shortlist $s$, including empty or partial sets.

$$
D=\Pr(S_1\ne S_2)=1-\sum_s p_s^2.
$$

Here $S_1,S_2$ are independent draws from that finite scenario distribution. At the 2-fold limit, two draws disagree 28.95% of the time. Functional ANOVA attributes 13.07 percentage points to measurement, 3.99 to weights and 11.89 to their interaction. This differs from matching a single published shortlist. No scenario frequency measures clinical success.

## Baseline decision rule · v0.9.0

[Madsen et al., mAbs (2023), Tables 1–3](https://doi.org/10.1080/19420862.2023.2189432) report measurements for two IgG scaffolds and five fusion layouts. This project reanalyzes those data using multi-criteria decision making (MCDM). The output is a shortlist for follow-up. The exploratory cutoffs do not establish product specifications or clinical efficacy.

1. **Define the panel.** The suffix names the IgG scaffold. The trastuzumab-derived HER2 scaffold carries KN035 against PD-L1. The atezolizumab-derived PD-L1 scaffold carries 2Rs15d against HER2. NHC and CHC denote the N- and C-termini of the heavy chain. NLC and CLC refer to the light chain. CHC-CLC uses both C-termini and also changes valency.
2. **Screen quality first.** Require yield ≥ 40 mg/L, capillary electrophoresis (CE) monomer ≥ 95% and size-exclusion chromatography (SEC) aggregates ≤ 2%. Four of ten formats pass. Require all four binding measurements. CHC-CLC-HER2 lacks two and also misses the quality gates.
3. **Compare two objectives.** For each antigen, evaluate apparent K<sub>D</sub> alone and in the presence of the other antigen. Use either the largest of the four values or the largest of the four ratios to the matched parental controls. Lower is better.
4. **Allocate up to two slots.** Rank the Pareto front first. Within each group, rank by the mean of four normalized margins, then by ID. At the default limits exactly two formats qualify per objective. The gates determine membership. Weights affect order and matter more when the limits relax.

| Decision question | Eligible formats | What changes? |
|---|---|---|
| Baseline · Is each arm within 2× of its parent? | NHC-PDL1, CHC-PDL1 | Both preserve parental binding despite a worst value above 15 nM. |
| What if the allowance rises to 3×? | NHC-PDL1, CHC-PDL1, NHC-HER2 | Three qualify for two slots. The equal-weight ranking keeps both PD-L1 formats. |
| Can every condition meet 5 nM? | NHC-HER2, CHC-HER2 | Both pass the common target. Neither passes the 2× rule. |
| Can every condition meet 4 nM? | CHC-HER2 | NHC-HER2 falls outside the limit at 4.5 nM. |
| Must both 5 nM and 2× hold? | None | Revisit the requirement before allocating either slot. |

**Why the reversal?** NHC-HER2 has an apparent K<sub>D</sub> of 0.7 nM in one PD-L1 condition. Its parent measures 0.3 nM, so the ratio reaches 2.33×. CHC-PDL1 reaches 22.3 nM against a 16.2 nM parent, only 1.38×. A small absolute value and a small loss from the parent answer different questions.

[Original relative sweep](legacy/results/sensitivity.csv) · [Absolute checks](legacy/results/absolute.csv) · [Scoring code](triage/decision.py) · [Threshold and weight tests](docs/VALIDATION.md)

## How stable is the shortlist? · v0.9.0

The earlier baseline varied decision thresholds and weights. This analysis also refits **42 flow-induced dispersion analysis (FIDA) curves** from four supplementary workbooks. Forty estimates were within 0.05 nM of the published table. Both refitted shortlists matched the original choices.

| Objective | Same two formats after resampling | Main change |
|---|---:|---|
| Absolute ≤ 5 nM | **1,774 / 2,000 · 88.7%** | CHC-HER2 alone in 226 draws |
| Relative ≤ 2× | **1,818 / 2,000 · 90.9%** | NHC-HER2 replaced CHC-PDL1 in 180 draws. CHC-PDL1 remained alone in two. |

The NHC-HER2 single-antigen HER2 titration spans **3.79–5.28 nM** between the 2.5th and 97.5th bootstrap percentiles. It crosses the decision boundary. For CHC-HER2, the narrower margin is the SEC aggregate value of 1.8% against a 2% ceiling.

Resampling varies readings within each concentration and reuses each parent estimate across related formats. Yield, CE and SEC stay fixed. These frequencies describe technical variation conditional on the observed data. Independent production lots remain untested. Centering on rounded table values changes relative pair retention to 99.5%, so the analysis keeps the unrounded refits primary.

[Aggregate counts](docs/repeatability.json) · [Refit code](triage/uncertainty.py) · [Assumptions and sensitivity](docs/VALIDATION.md)

## What else can inform the decision?

### Structural evidence

A 4.5 Å heavy-atom cutoff defines antigen contacts. Jaccard similarity divides the shared positions by the union. The [contact audit](triage/evidence.py) agrees with an independent grid search for all seven interfaces at 4.0, 4.5 and 5.0 Å.

| Comparison | Shared / union | Jaccard | Interpretation |
|---|---:|---:|---|
| Trastuzumab, 1N8Z vs 6OGE | 15 / 22 | 0.682 | Most contacts persist in the ternary structure. |
| Pertuzumab, 1S78 vs 6OGE | 24 / 27 and 24 / 28 | 0.889 and 0.857 | Both copies support a similar footprint. |
| Trastuzumab vs pertuzumab in 6OGE | 0 / 43 | 0.000 | The HER2 control resolves distinct surfaces. |
| Atezolizumab vs KN035, 5X8L vs 5JDS | 16 / 26 | 0.615 | Shared PD-L1 contacts motivate a competition test. |

6OGE is a HER2 control. The intact HER2 × PD-L1 construct is absent from this structural panel. Contact overlap alone cannot establish competition.

### Model checks against baselines

| Task | Baseline and result | Consequence for selection |
|---|---|---|
| [Masked H3 reconstruction](triage/structure.py) | A mean shape had lower median Cα RMSD than Extra Trees, 2.857 vs 3.153 Å on 89 loops. | Predicted coordinates stayed out of the score. |
| [Paired co-folding audit](legacy/results/benchmark.csv) | At DockQ > 0.23, AlphaFold 3 vs Protenix v2 reached 11/68 vs 8/68 on FoldBench Fv and 6/53 vs 2/53 on SAbDab2 Fv. | These are reanalyzed predictions from a no-template, no-MSA setting. We did not run either model. |
| [HER2 screening](triage/binding.py) | Logistic regression improved average precision from 0.451 for wild-type similarity to 0.839 on a random split. Its rank correlation with negative SPR K<sub>D</sub> was 0.182 on 153 selected fits. | A good binding classifier still gave weak affinity rankings. |
| [Developability transfer](triage/develop.py) | On 160 bispecifics, AC-SINS rank correlation was −0.032 for sequence ridge regression and 0.880 for the mean of measured parents. | The parent baseline needs extra measurements. The sequence model could not replace them. |

These tasks test separate datasets. Their predictions never fill missing assay values or change the ten-format panel.

## Technical architecture and file flow

The Python pipeline runs locally. Airflow and Nextflow exercise separate entry points into the same replay and decision code. The six arrivals simulate a laboratory feed from a fixed historical panel.

```mermaid
flowchart TD
    A["Assay panel"] --> B["Quality and binding gates"]
    A --> C["Six simulated arrivals"]
    C --> D["SQLite ledger"]
    D --> E["Compare final selections"]
    B --> E
    F["FIDA workbooks"] --> G["Refit and resample"]
    G --> H["Repeatability counts"]
    B --> H
    I["Coordinates and benchmark files"] --> J["Independent evidence checks"]
    J --> K["Review report"]
    H --> K
    E --> K
    E --> L["Parquet and DuckDB checks"]
    L --> M["Optional SeaweedFS archive"]
    K --> N["Optional MLflow tracking"]
    L --> N
```

| Input | Operation | Output to inspect |
|---|---|---|
| `assays.csv` · 4 references + 10 formats | Apply both policies, sweep 162 settings and vary weights | `absolute_policy.csv`, `relative_policy.csv`, `gate_grid.csv`, `weights.csv` |
| `FIDA_affinity*.xlsx` + reported values | Check curve coverage, refit and replay both policies | `fida_qc.csv`, `fida_refits.csv`, `repeatability.json` |
| Five mmCIF files | Map chains and compute contacts | `loops.csv`, `contacts.csv`, `epitopes.csv` |
| `splits.tar.gz` and four prediction archives | Mask H3 and pair benchmark IDs | `loops.npz` → `h3_holdout.csv`, plus `benchmark.csv` |
| HER2 split CSVs, SPR files, FLAb2 and GDPa4 | Test screening and property transfer | `kinetics.csv`, `flab_catalog.csv` and local prediction files |
| `replay/inbox/01.csv` through `06.csv` | Validate, quarantine, deduplicate and reconcile | `replay/ledger.sqlite` → `replay/timeline.json` → `events.parquet` |
| Verified metrics and event history | Render the report and record file hashes | `metrics.json`, `report.html`, `COMPLETE.json` |

### Where each tool earns its place

| Component | Implementation | Why it is used |
|---|---|---|
| Dependence audit | [NumPy and Python](triage/dependence.py), [SciPy and itertools](tests/test_dependence.py) | Binary searches count inclusive passes. Integer arithmetic handles tied thresholds and loss cutoffs. Exhaustive permutations and rectangular assignment independently test the bounds. |
| Decision study | Python 3.13, [NumPy](triage/study.py), SciPy HiGHS | Vectorized selection keeps a million scenarios tractable. Linear programming checks the full weight region between grid points. |
| Assay evidence | [openpyxl, NumPy and threadpoolctl](triage/measurement.py) | Read the archived workbook layout, profile the radius model and control BLAS threading during resampling. |
| Transfer audit | [SciPy statistics](triage/transfer_checks.py) | Spearman correlation compares ranks across different units. Purification stages, kinetic components and studies stay separate. |
| Interactive review | [HTML, SVG and JavaScript](docs/atlas.html), [Node.js](tests/check_atlas.cjs) | The offline page makes thresholds inspectable without a server. Node tests the actual page logic at boundaries. |
| Reproducibility | [uv and pinned Python packages](requirements.lock), unittest, Ruff, Git and [GitHub Actions](.github/workflows/verify.yml) | Run in an isolated environment, test identities and invariants, lint code and check the release alongside older workflows. |
| Earlier evidence modules | [Gemmi and SciPy](triage/evidence.py), [scikit-learn](triage/binding.py) | Coordinate contacts and predictive baselines test what auxiliary evidence can support. They do not determine eligibility. |
| Data integrity | [SQLite](triage/replay.py), [Polars or PyArrow, DuckDB](triage/operations.py) | Record each arrival once and query the resulting Parquet ledger independently of the writer. |
| Optional orchestration | [Airflow](dags/triage_replay.py), [Nextflow DSL2](main.nf), [MLflow and boto3](triage/operations.py) | Exercise scheduling, cache reuse, experiment tracking and a local S3-compatible SeaweedFS round trip. The local tracking entry point disables MLflow telemetry before import. These integrations are separate from the decision study. |

GitHub Actions checks the Python suite and the offline atlas, plus separate Airflow, Nextflow and SeaweedFS jobs. Git tags identify the source behind each release. The core study uses Python. The Colab notebook is a dependency-free walkthrough of the original rules. No R runtime, GPU, paid API or cloud scheduler is required.

### Databases and datasets

| Status | Resource | Purpose |
|---|---|---|
| Used | [Madsen et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC10038023/) | Published measurements and supplementary titrations for the primary decision |
| Used | [RCSB PDB](https://www.rcsb.org/) and [SAbDab2 ML](https://zenodo.org/records/23343734) | Structural controls, interface maps and masked loop evaluation |
| Used | [Co-folding benchmark](https://zenodo.org/records/22874923) | Paired DockQ analysis of archived predictions |
| Used | [Trastuzumab–HER2 data](https://github.com/lewis-chinery/Tz_her2_affinity_and_beyond) | Binding labels, submitted variants and SPR measurements |
| Used | [FLAb2](https://github.com/Graylab/FLAb) and [GDPa4](https://huggingface.co/datasets/ginkgo-datapoints/GDPa4) | Local catalog of 165 records in seven categories, Jain property baselines and transfer to bispecifics |
| Proposed | [Thera-SAbDab](https://opig.stats.ox.ac.uk/webapps/sabdab-sabpred/therasabdab/about/) | Check therapeutic reference domains and available structural representatives |
| Proposed | [UniProt](https://www.uniprot.org/) and [SIFTS](https://www.ebi.ac.uk/pdbe/docs/sifts/) | Replace panel-specific residue offsets with checked reference mappings before adding new targets |

### Additional tools to evaluate

| Priority | Tool | Question to answer before adoption |
|---|---|---|
| First | ANARCI or AbNumber | Can standardized numbering recover the curated loop windows and flag insertions? |
| First | PyMOL or ChimeraX | Does visual inspection confirm the chain assignments and cutoff-sensitive contacts? |
| Next | Therapeutic Antibody Profiler (TAP) | Do structural descriptors improve grouped developability estimates beyond simple composition? |
| Exploratory | ESM-2, ESM C and ESM3 | Do frozen representations improve held-out rankings after controlling for shared parents, compute cost and data access? |

These are prospective comparisons. None of these additional tools contributed to the reported results.

## Run locally

The synthetic pipeline produces a report without research downloads. Use a fresh output path for each run.

```bash
git clone https://github.com/dhkwnr97/Bispecific-Antibody-MCDM-Triage.git
cd Bispecific-Antibody-MCDM-Triage
uv venv --python 3.13
uv pip install -r requirements.lock
uv run --no-sync python -m unittest discover -v
uv run --no-sync python -m triage --out local/demo --track
uv run --no-sync python -m triage.explore --out local/explorer.html
```

Open `local/demo/report.html` or `local/explorer.html`. The synthetic example tests software behavior. Use the notebook above for the historical shortlist. The full historical analysis requires separately obtained source files and a matching transcription. The repository distributes code, derived decision inputs, contrast summaries and aggregate evidence. Source data, sequences and individual predictions remain local.

[Historical runbook](docs/RUNBOOK.md) · [Source attribution](legacy/SOURCES.md) · [Input hashes](docs/snapshot.json) · [Development record](docs/PLAN.md)
