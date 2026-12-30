# Panel transfer and evidence audit

See the [follow-up audit](STABILITY.md) for the two image tables, the three single-epitope controls inside the biAb label and the one-year outcomes. The counts below describe the earlier release.

## What v0.12.0 establishes

The command can read different panels and report missing requirements without guessing an antibody's parent from its name. All measurements below come from previously published studies. Outcomes were visible during curation. This is a retrospective software and data-transfer check. Predictive superiority over a single metric, future lot performance and independent user usability remain untested.

## Source decisions

| Study | Material reviewed | Role and restriction |
|---|---|---|
| [Madsen et al., 2023](https://doi.org/10.1080/19420862.2023.2189432) | Tables 1–3, supplement, four FIDA titration workbooks and sizing workbook | Historical regression. Both decisions agree for all ten candidates. The two selected sets are unchanged. Additional thermal, SEC and Octet files are separate evidence. |
| [Steinmetz et al., 2016](https://doi.org/10.1080/19420862.2016.1162932) | Main Table 1 and image-based supplementary tables 1–2 | Independent source for a format transfer exercise. Supplementary rows include unproduced constructs and zeros. They are excluded from the numeric fixture until row identity, overlap and missing codes have been adjudicated. |
| [Benschop et al., 2019](https://doi.org/10.1080/19420862.2019.1624463) | Table 1, SPR central estimates in pM | Distinguish the bispecific precursor from monospecific references. The largest matched folds are 5 for the precursor and 7 for LY3090106. This arithmetic check omits reported uncertainty. Prescribing information is outside the panel. |
| [Condado-Morales et al., 2024](https://doi.org/10.1080/19420862.2024.2403156) | Supplementary information, S1 sequence inventory and S2 assay workbook | Assess portability of SEC monomer and aggregation onset. S2 reports yield in mg. Its diffusion interaction parameter in mL/g is unrelated to binding affinity. The biparatopic TNF subset addresses one antigen. |
| [Jain et al., 2017](https://doi.org/10.1073/pnas.1616408114) | Antibody list, sequence inventory and 12-assay workbook | Test HEK titer and Fab melting temperature on 137 antibodies. This is a monoclonal comparator. |
| [Mohan et al., 2022](https://doi.org/10.3390/pharmaceutics14071381) | EGFR × PD-L1 paper and supplementary blots | The reported production range and images cannot supply a per-candidate quantitative panel. No numeric import. |
| [Wang et al., 2025](https://doi.org/10.1016/j.biopha.2025.118583) | PD-1 × LAG-3 paper, figures 1–7 | Protein and cellular EC50 values and sequential signals have distinct meanings. The request-only underlying dataset is excluded. |
| [Rivera-Castro et al., 2026](https://doi.org/10.1016/j.jbiotec.2026.04.009) | Main paper, figures 3–7 and availability statement | Culture productivity, purity and ELISA signals are distinct measurements. No request-only data or estimated bar heights enter this release. |

The years above follow the papers. Local folder names are not bibliographic records. Workbook hashes identify the copies used in the checks. The original papers, sequences, workbook archives and local file paths are excluded from the release.

## A worked external panel

The [derived input](../examples/codv.csv) uses the 11 IL-4 × IL-13 CODV-Ig rows in [Steinmetz Table 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC4968095/). Start counting body rows at the IL-4 IgG1 control. Retain rows 3–5 and 8–15. Exclude Fab, DVD-Ig and other target pairs. T1-04 lists IL-13 first. Its two affinity values were reordered into IL-4 then IL-13. The controls are 7.8 and 81.8 pM. Do not count repeated controls as independent measurements.

| Policy | Complete | Evaluable | Pass / fail / unknown | Selected in rank order |
|---|---:|---:|---|---|
| Full, either objective | 0/11 | 8/11 | 0 / 8 / 3 | None |
| Reduced, absolute | 11/11 | 11/11 | 3 / 8 / 0 | T1-12, T1-14 |
| Reduced, relative | 11/11 | 11/11 | 3 / 8 / 0 | T1-12, T1-14 |

All rows lack CE and both conditional measurements in this extract. The reduced requirements must be chosen explicitly. T1-14 sits on the inclusive 2% aggregate limit. T1-13 ranks third. Yield alone selects the same pair in this eligible set. Only eight rows have both cellular readouts. Those readouts were excluded from scoring. No independent laboratory replication or gain over the yield baseline follows from these observations.

## Reproduce the checks

Run the public examples and the standard-library subset from the repository root.

~~~bash
python -S -m unittest tests.test_panel tests.test_panel_audit
python -S -m triage.panel_audit
~~~

The second command reports the Benschop ratio check. For optional data, use the repository's full environment and pass one or both source roots. The following example uses POSIX environment variables.

~~~bash
python -m triage.panel_audit --historical "$TRIAGE_RAW" --workbooks "$TRIAGE_PANEL_RAW"
~~~

- The historical root contains the archived assays.csv listed in [study_inputs.csv](study_inputs.csv). The separate curve replay accepts the original double-dot and revised single-dot Madsen folder names, checks the same workbooks and rejects ambiguous directories.
- The workbook root contains Dataset_S2_Assay_Results.xlsx and pnas.1616408114.sd03.xlsx directly or one directory below it. Each must occur once. The optional test uses TRIAGE_PANEL_RAW. The original assay test uses TRIAGE_RAW.
- In S2, use rows 3–75, column B as the ID and columns I and W for the [example quality policy](../examples/quality.json). Evaluate within each of ten distinct workbook labels. Of 73 records, 66 have both measurements. Among eight biAb records, four pass and four fail under the illustrative inclusive thresholds. Column V has 67 numeric one-year monomer measurements at 40 °C. Only its availability is counted. No flags or future measurements enter the selection.
- In Jain SD3, rows 2–138, columns A–C, 137/137 records have both HEK titer and Fab melting temperature. The illustrative limit and goal pairs are 40 and 100 mg/L, and 60 and 80 °C. This checks field handling only.

## Next independent assessment

Freeze the candidate population, reference mapping, measurement context, missingness rules, budget, utility and comparator before examining outcomes in a new, openly available study. Keep shared parental families, overlapping constructs and reused lots together. Record the selected IDs and hashes before joining outcomes. Compare a simple baseline on the same eligible set and report exclusions separately. If the endpoint is observed only for selected candidates, missed hits cannot be estimated without additional assumptions. The present studies are now development evidence. No author replies are required to run any released example.
