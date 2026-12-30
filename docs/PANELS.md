# Use a candidate panel

Choose one study, one comparable measurement context and a fixed budget before looking at functional outcomes. Each row represents one candidate with one value per measurement. Separate studies, assay methods, batches with incompatible conditions and technical replicates before importing. Keep endpoint files separate. These examples are exploratory decision preferences, not manufacturing specifications.

## Run locally

Use Python 3.13 in the repository root. No package installation, network, GPU, scheduler or historical files are needed for these examples.

~~~bash
python -m triage.panel examples/full.csv --profile full --objective relative --budget 2 --out local/demo-relative
python -m triage.panel examples/codv.csv --profile reduced --objective absolute --budget 1 --out local/demo-one
python -m triage.panel examples/quality.csv --profile custom --config examples/quality.json --out local/demo-quality
~~~

The [synthetic full panel](../examples/full.csv) selects Demo1 and Demo4 under relative binding. Demo2 has a small absolute value but loses over twofold against a matched reference. Demo3 lacks one conditional measurement. The [quality example](../examples/quality.csv) shows how to rename headers without changing the original CSV.

| Profile | Required evidence | Binding objective |
|---|---|---|
| full | Yield, CE monomer, SEC aggregates, both single and both conditional affinities | absolute or relative |
| reduced | Yield, SEC aggregates and two single affinities | absolute or relative |
| binding | Two single affinities | absolute or relative |
| developability | Yield, CE monomer and SEC aggregates | Omit |
| custom | All quality metrics explicitly declared in the JSON rules | Omit |

Each binding profile needs target and assay labels. Relative binding also needs both matched parent identifiers and their single-target values. Missing evidence cannot switch profiles. No supported measurement column for the requested profile is an input error. An absent individual measurement remains unknown. An observed violation takes precedence over an unknown.

## Map a study

Use a UTF-8 CSV with a unique header and equal row widths. A blank cell denotes absence. Resolve source-specific codes such as nm, np, nonbinding, intervals or censored observations manually, retaining the source reason in a sidecar. Never substitute zero for missing affinity. Do not drop failed constructs to improve coverage.

| Field | Interpretation |
|---|---|
| candidate_id | Unique, case-sensitive text after trimming. Avoid control characters and spreadsheet formula prefixes. |
| target_a, target_b, assay | Constant ordered target labels and comparable assay label throughout the panel. The importer does not infer equivalence between SPR, BLI and FIDA. |
| yield_mg_L, ce_monomer_pct, sec_agg_pct | Concentration in mg/L and two percentages on a 0–100 scale. CE denotes capillary electrophoresis and SEC denotes size-exclusion chromatography. |
| kd_a_nM, kd_b_nM | Single-antigen dissociation constants. |
| kd_a_with_b_nM, kd_b_with_a_nM | Values for A with B present and B with A present. A general observation of simultaneous binding cannot fill either cell. |
| parent_a_id, parent_b_id | Explicit matched reference IDs. Repeated references on the same arm must agree after unit conversion. |
| parent_a_kd_nM, parent_b_kd_nM | Positive reference values. Supply their IDs whenever values are provided. Missing values are never borrowed from another row. |

Affinity headers can replace nM with pM, uM, µM or μM. Use one unit per column and one column per measurement. Conversion multiplies pM by 0.001 and micromolar values by 1,000. Use decimal points. The importer rejects nonfinite values, conflicting labels and duplicate headers. All recognized inputs undergo validation, including fields outside the selected score.

### How much customization is supported?

The [example JSON](../examples/quality.json) maps canonical names to source headers under **columns**. A mapping specifies meaning and unit. Check both against the source protocol. A header check can detect some conflicting labels, but cannot establish the meaning of arbitrary text. Unmapped extra columns appear in **ignored** and contribute no points. Keep outcomes out of the CSV even if they would be ignored. Unsupported affinity headers in the reserved namespace are rejected.

For **custom**, specify each required field as an array of three values in **rules**. They are the inclusive eligibility limit, the goal for full credit and a positive weight. Example limits in the repository illustrate the software only. A declared field cannot disappear from the denominator. There is no arbitrary formula evaluation.

| Direction | Supported custom fields |
|---|---|
| Higher is preferred | yield_mg_L, yield_mg, hek_titer_mg_L, ce_monomer_pct, sec_monomer_pct, tm1_C, fab_tm_C, tagg_C |
| Lower is preferred | sec_agg_pct, initial_hmwp_pct |

Keep recovered mass distinct from volumetric yield, CE distinct from SEC, and total aggregates distinct from the initial high-molecular-weight fraction. A new biological measurement needs a reviewed definition, unit, range, direction and tests before it can enter the registry. Avoid duplicate or strongly correlated criteria unless their joint weight is justified.

## Decision rule

Quality limits for standard profiles are $Y\ge40$ mg/L, $C\ge95$ percent and $A\le2$ percent for yield, CE monomer and SEC aggregates. Apply only the criteria in the chosen profile. Let $J$ index the required affinity conditions and $p(j)$ the corresponding single-antigen parent. The two binding questions use distinct gates.

$$
K=\max_{j\in J} K_j\le5\ \mathrm{nM},\qquad
R=\max_{j\in J}\frac{K_j}{P_{p(j)}}\le2.
$$

Check each observed term before reducing. The maximum over an incomplete subset can establish a failure, never a complete pass. For eligible rows only, include the applicable quality components and at most one binding component.

$$
u_Y=1-40/Y,\quad u_C=(C-95)/5,\quad u_A=1-A/2,\quad
u_K=1-K/25,\quad u_R=1-R/3.
$$

The absolute scale of 25 nM and the relative scale of 3 retain the [fixed scales](STUDY.md). Each standard component has unit weight. In custom mode a value $x_j$ has limit $l_j$ and goal $g_j$ on the preferred side of the limit. The same formula works in either direction for passing values.

$$
u_j=\min\left(1,\frac{x_j-l_j}{g_j-l_j}\right),\qquad
S=\frac{\sum_j w_j u_j}{\sum_j w_j}.
$$

The ranking uses exact fractions derived from decimal inputs. For an additive objective and a fixed number of available slots, taking the highest scores maximizes their sum. Scores are comparable only under the same profile, measurement context and policy. Exact ties use the candidate ID in Unicode order. Renaming a tied candidate can change a tie break. The historical Pareto, regret and curve analyses remain in their dedicated commands.

## Inspect the output

- **decisions.csv** records per-candidate status, failed and missing fields, the largest observed binding value or ratio, score, rank and selection. The displayed score is rounded to floating-point precision after selection. A partial maximum is diagnostic only.
- **COMPLETE.json** records context, declared mapping, profile, objective, configuration, input and output SHA-256 digests, counts, missingness, unscored columns, selected IDs, unused slots and any tie across the selection boundary. Numeric JSON decimals may be retained as strings to preserve precision.
- **complete / total** measures rows with every required value. **evaluable / total** counts known passes and failures, including known failures with other missing fields. Both denominators include every candidate.
- Use a new output directory. A failed run without a completion manifest must not be used as a result. Keep local data and generated reports outside version control.

See [evidence and limitations](PANEL_EVIDENCE.md) for independent-source checks and the limits of this release.
