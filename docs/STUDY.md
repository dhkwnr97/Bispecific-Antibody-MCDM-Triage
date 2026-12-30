# Auditing the three decisions

## Reproduction levels

Run from a source checkout with the environment in the [README](../README.md#run-locally). All commands require a new output directory. Keep the original sources read-only.

```bash
python -m triage.study --out local/public-study
python -m triage.study --raw "$TRIAGE_RAW" --out local/historical-study
python -m triage.study --raw "$TRIAGE_RAW" --external "$TRIAGE_EXTRACTS" --out local/transfer-study
node tests/check_atlas.cjs
```

1. The **public** run needs only [panel.csv](panel.csv). Each quality margin is positive on the passing side. The two worst-case summaries cover the observed conditions only. A passing maximum requires all four conditions. A single measured violation is already a failure. This reduction is specific to the [Madsen panel](https://doi.org/10.1080/19420862.2023.2189432).
2. The **historical** run also verifies the six local files in [study_inputs.csv](study_inputs.csv) against SHA-256 digests. It checks the reduced panel against the assay table and the original bootstrap set counts against [repeatability.json](repeatability.json). The spreadsheets and assay transcription are separate local inputs. The public command cannot reconstruct the titrations.
3. The **transfer** run additionally checks five byte-identical research transcriptions listed in [external_inputs.csv](external_inputs.csv). See the mapping below. These local files are excluded from the distribution. A fresh transcription needs a separate review and manifest. Published [summary statistics](results/external_checks.json) allow readers to inspect the conclusions without these files.

The [offline atlas](atlas.html) presents the historical summaries. The axes are the maximum permitted binding value (nM or parental fold) and SEC aggregates (%). Yield and CE stay fixed. The admission rule includes equality. The crossover in the original score is a ranking boundary within a region of constant eligibility. The [counterfactual table](results/counterfactuals.csv) reports the smallest nonnegative increase on each of those two axes needed to admit a given quality-screened format, then checks selection again. Changing a threshold is a policy scenario.

## Preferences after admission

A, B, C and D stand for NHC-HER2, CHC-HER2, NHC-PDL1 and CHC-PDL1. Pair codes denote unordered sets. The maximum caps (25 nM or 3-fold) define the two separate comparison pools in [pairs.csv](results/pairs.csv) and [ranks.csv](results/ranks.csv). Only eligible pairs enter regret. No penalty for a failed candidate or a vacant slot is assumed. The four utility components have fixed anchors and are clipped to the unit interval. The alternative binding component is $1-\log(t)/\log(L)$ with the same clipping and numerical values in nM or fold.

For any pair A, solve $(U_B-U_A)^T w\le0$ simultaneously for all B, subject to the weight floor and unit sum. Weak ties count as possible. A pair is necessary if optimal at every admissible weight, allowing ties. The vertices assign the floor to three components and the remainder to the fourth. The worst gap over the vertices is exact for a linear weighted sum, up to floating-point precision. Rank ranges enumerate feasible subsets of rivals placed above or below a format. Tied rivals may go either way.

The 84-point comparison uses all positive integer compositions of ten into four parts divided by ten. Each receives equal mass. A tie goes to the first enumerated pair. The grid is a sensitivity design. Its mass has no empirical interpretation as a distribution of stakeholder preferences. The continuous region also allows checking a zero floor. The same approach to uncertain preferences motivates [SMAA-2](https://doi.org/10.1287/opre.49.3.444.11220). Explicit enumeration keeps the results auditable on this small panel.

## Measurement and experimental design

Fit 42 flow-induced dispersion analysis (FIDA) curves. The profile fit gives equal weight to each concentration mean. The fitted apparent constant converts the half-response using the ratio of free to bound radii. Resample within each concentration of each curve independently, with replacement, using NumPy seed 37 and 2,000 draws. Within a draw, use the same denominator for every observation sharing that parental curve. The reported 2.5th and 97.5th percentiles summarize technical variation conditional on these data. They omit batch effects, quality uncertainty, systematic errors, model selection and between-run correlation.

There are 19 conditional shifts and nine complete [directional contrasts](results/directional_contrast.csv). Divide the PD-L1 shift by the HER2 shift. All nine point estimates exceed one, but four technical intervals include one. NHC-PDL1 gives 1.380 (0.976–2.060). This is an exploratory comparison with shared formats and labeling effects. Avoid claims of cooperativity or statistical significance. [Matched omission](results/matched_omission.csv) removes the same concentration from each condition where available. It probes leverage separately from resampling.

The fixed-scale replay crosses 2,000 technical draws, three thresholds (4, 5, 25 nM or 1.5, 2, 3 fold) and 84 weights, giving 504,000 scenarios per objective. Encode the selected set as a one-hot vector $Z$. Under the uniform product design, the contribution of factor set $J$ is

$$
V_J=\sum_s \operatorname{Var}(E[Z_s\mid X_J])-\sum_{\varnothing\ne I\subsetneq J}V_I.
$$

Summing the contributions recovers $1-\sum_s p_s^2$. These are population moments of the declared finite grid. The technical factor is the entire draw. Interactions are counted once. A joint redraw can change several candidates at once.

A separate [permutation diagnostic](results/redraw.csv) preserves the original Pareto-first policy, compares the vectorized implementation to the scalar replay and reassigns each curve across draws 32 times. The reported standard deviation describes shuffle variability. Large turnover identifies a measurement worth auditing. It does not estimate the gain from collecting it. That would require a predictive distribution for future observations, an update rule and a decision loss. Nonmonetary loss suffices for [expected value of sample information](https://doi.org/10.1177/0272989X20912402). Financial net benefit would additionally require costs.

## Transfer checks

Among eight HER2 × CD3 formats the rank correlation between worst BLI affinity and killing EC50 is 0.214. Only one of the best two overlaps. Among nine monoclonals the correlation of the first thermal transition with six-month monomer loss at 40 °C is 0.300, falling to 0.143 for IgG1 alone. The small, heterogeneous panels support retaining temperature as a separate diagnostic. Neither comparison calibrates a new score. Twelve values in an earlier same-group FIDA report fall within 0.1 nM of the current measurements. They are excluded from independent validation.

## Published data extracts

Accessed 2026-12-30. These five CSV files contain selected numeric observations extracted from public article tables or a figure. They are local research transcriptions. The publisher workbooks, individual traces and full texts are not included. Consult the source before redistributing any material. A checksum identifies the local extraction only. CSVs use decimal points, empty numeric fields for absent measurements, and original units unless the header specifies otherwise.

| File | Source and mapping | Appropriate test | Exclusions |
|---|---|---|---|
| PMC10324450.csv | [Loh et al., Tables 1–4](https://pmc.ncbi.nlm.nih.gov/articles/PMC10324450/). Eight HER2 × CD3 formats. Table 1 names are canonical. Count header rows in the table row indices. DSC rows 6–8 of Table 2 have punctuation differences, reconciled in format order by Fab/scFv content. The first row for each multirow format identifies its Table 3 measurement. Table 4 uses only the killing EC50 in nM. | Compare successive SEC stages, DSC and the gap between Octet binding and functional ranking. Track valency. | CEX recovery is a percentage, not expression yield. Flow IC50 differs from Octet KD. No dual-condition FIDA. BLI precision limits fine ranking. Functional outcomes were visible during curation, so this is retrospective. |
| PMC9036444.csv | [Two-in-One antibodies, Table 1, Figure 3 and adjacent text](https://pmc.ncbi.nlm.nih.gov/articles/PMC9036444/). EGFR × PD-L1. Three dual numeric rows plus two controls. The plus/minus terms are kept as printed without assuming a sampling law. A dash with explicit text indicating no binding is annotated separately. | Check controls, missingness, thermal data and aggregation. The sequential dual-binding observation relates specifically to oaHCP-LCE. | Do not infer infinite or zero KD. Do not treat five records as five independent bispecific leads. |
| PMC9724730.csv | [Emicizumab, Table 1 and Figure 3](https://pmc.ncbi.nlm.nih.gov/articles/PMC9724730/). One drug with five kinetic components. Columns count both left-hand headers. FIX in ternary mode has two components. The error is fitting error. | Challenge invalid reduction to one number and test unit handling. | No single scalar ternary FIX ratio. No pooling of micromolar and nanomolar values. |
| PMC5037989.csv | [A comparison of biophysical characterization techniques, Table 2 and storage methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC5037989/). Nine monoclonal antibodies. Positive monomer loss is the magnitude reported. 40 °C results are for six months. The 5 °C column is the reported change over the available storage interval, which varies by molecule. G1–6 also had a third transition at 83.2 °C. | Explore DSC versus monomer loss, fragmentation and high-molecular-weight species separately, including isotype stratification. | Different formulations, two IgG subclasses and no bispecifics. No universal thermal limit or common 5 °C rate. |
| PMC9558742.csv | [Madsen et al., Figure 2B, journal p. 13655](https://doi.org/10.1021/acs.analchem.2c02705). All six figure rows in visual order, including two monospecific references and one asymmetric KiH construct. [PDF](https://vbn.aau.dk/ws/files/626879533/madsen-et-al-2022-immobilization-free-binding-and-affinity-characterization-of-higher-order-bispecific-antibody.pdf#page=5). | Same-group positive control for schema and overlap. Symmetric rows 3–5 closely match CHC-PDL1, CLC-PDL1 and CHC-CLC-PDL1. | Exclude all six rows from independent validation. Similar data suggest possible reuse, but sample identity was not established. |

### Evaluation scope

These files contain 33 data rows of different types. Do not sum them as a sample size. The checks in `triage.transfer_checks` test reporting consistency, stage-specific purity totals, component counts, measurement overlap, and descriptive rank concordance. The five files cannot establish prospective performance. For a future untouched panel require candidate-level identities, assay method and units, linked comparators, batch and run identifiers, predeclared quality criteria, both directions with and without the other antigen, and a later endpoint with a blinded analysis plan. Keep all measurements derived from one parent family or reused material together. A genuinely independent evaluation should hold out a laboratory or study and document any remaining parent sharing.
