# Antibody Triage data companion · version 1.0.0

[Software and release files](https://github.com/dhkwnr97/Bispecific-Antibody-MCDM-Triage/releases/tag/v1.0.0) · [Full research record](https://github.com/dhkwnr97/Bispecific-Antibody-MCDM-Triage/tree/v1.0.0/docs)

## First run

Extract the data ZIP. From its root, run `python /path/to/triage.pyz panels/mAb-scFvbiAb.csv`. Alternatively, give that CSV to the plugin. Compare the result with `expected.csv` and only then open `followup.csv`. The supplied budget is two per panel. The reference selects Var31 and Var30. The thermal rule selects Var34 and Var33. Their one-year mean monomer areas at 40 °C are 46.43% and 77.87%, respectively. This is a retrospective comparison within a published study.

Only files under `panels/` are desktop inputs. They cover all 73 variants once. The ten source labels become eleven files because Var21–23 are single-epitope controls and Var24–28 are biparatopic TNF antibodies. These labels support replay and do not guarantee biological interchangeability. Controls are separate. A blank is unavailable. The scFv panel lacks Tagg and leaves both slots open.

## Source register and processing

Obtain originals from the linked publication or repository. Extract the named supplementary archive where applicable. The file inventory records source names, byte counts and SHA-256 fingerprints for the local research snapshot. Files listed as reviewed did not all contribute numerical results. The archive distributes curated tables and analysis summaries. Original articles, full supplementary archives, sequences, third-party collections and prediction archives remain with their providers.

| Source | Files and contents | Processing and distributed material |
|---|---|---|
| [Itzel Condado-Morales et al., mAbs 2024](https://doi.org/10.1080/19420862.2024.2403156) | KMAB_A_2403156_SM3056.zip, Dataset_S1_Sequence_Information.xlsx and Dataset_S2_Assay_Results.xlsx | S1 inventory only. From S2 rows 3–75 use B for ID, I for initial SEC monomer %, W for Tagg °C and D for Tm1 °C. Prefix IDs with Var. Preserve blanks. Separate one-year monomer, aggregate and fragment percentages from V/P/Q at 40 °C and U/R/S at 30 °C. See panels, followup, expected and thermal results. |
| [Madsen, Kristensen, Buell and Goletz, mAbs 2023](https://doi.org/10.1080/19420862.2023.2189432) | Tables 1–3, FIDA_complex_sizing.xlsx and four FIDA_affinity workbooks for HER2DY490 and PDL1DY490 with and without the other target | Standardize IDs and units for 10 constructs and four references in Madsen_assays.csv. Keep conditional and single-target affinities in nM. Fit titrations separately, then vary thresholds, pairing and weights. See results. SEC aggregate percentage cannot substitute for SEC monomer. |
| [Steinmetz et al.](https://doi.org/10.1080/19420862.2016.1162932) | kmab-08-05-1162932.pdf and supplementary s001.docx | Compare production, aggregation and binding. Audit image tables separately in stability/codv.json. |
| [Benschop et al.](https://doi.org/10.1080/19420862.2019.1624463) | kmab-11-06-1624463.pdf, Table 1 | Compare matched SPR central estimates in pM. See PANEL_EVIDENCE.md in the software documentation. |
| [Jain et al.](https://doi.org/10.1073/pnas.1616408114) | pnas.1616408114.sd01–03.xlsx | Review inventory and sequences. Use sd03 rows 2–138 to compare Fab melting temperature with the assay slope. See repeatability.json. |
| [Ginkgo GDPa4](https://huggingface.co/datasets/ginkgo-datapoints/GDPa4) | GDPa4.1_20260616.csv and .xlsx | Filter usable measurements and summarize high-confidence Tm1 triplicate ranges and SEC coverage. Aggregate statistics only in repeatability.json. |
| [Johansson et al.](https://doi.org/10.1080/19420862.2023.2215887) | Article PDF and kmab_a_2215887_sm8476.docx | Align variant rows to compare biophysical features in two conditions. See johansson.json. |
| [Tam et al.](https://doi.org/10.3390/antib6030012) | antibodies-06-00012.pdf and supplement | Compare release and week-zero measurements, tied pairs and reported ranges. See tam.json. |
| [Wilkinson et al.](https://doi.org/10.1371/journal.pone.0260954) | journal.pone.0260954.pdf | Compare the frozen reference with simple selectors at days 7 and 14, separately with and without the parent. See locked.json. |
| [Kaur et al.](https://doi.org/10.1136/jitc-2024-011323) | e011323.full.pdf, Table 1 | Count qualifiers across purification stages. Coverage only in locked.json. |
| [Mohan](https://doi.org/10.3390/pharmaceutics14071381), [Wang](https://doi.org/10.1016/j.biopha.2025.118583), [Rivera-Castro](https://doi.org/10.1016/j.jbiotec.2026.04.009) | pharmaceutics-14-01381-v3.pdf, S0753332225007772 and S0168165626001318 PDFs | Feasibility review only. No inferred bar heights or request-only measurements. |
| [Loh](https://pmc.ncbi.nlm.nih.gov/articles/PMC10324450/), [Two-in-One](https://pmc.ncbi.nlm.nih.gov/articles/PMC9036444/), [emicizumab](https://pmc.ncbi.nlm.nih.gov/articles/PMC9724730/), [biophysical techniques](https://pmc.ncbi.nlm.nih.gov/articles/PMC5037989/), [FIDA](https://pmc.ncbi.nlm.nih.gov/articles/PMC9558742/) | Five PMCID-named CSV transcriptions identified by external_inputs.csv | Compare processing stages, binding, kinetic components and functional ranks separately. See results/external_checks.json and the row-level mapping in STUDY.md in the repository. |
| [RCSB PDB](https://www.rcsb.org/), [SAbDab2 ML](https://zenodo.org/records/23343734) | 1N8Z, 1S78, 6OGE mmCIF and 5X8L, 5JDS from splits.tar.gz | Inspect antigen contacts and structural context. See legacy/SOURCES.md in the repository. No estimated Tm1. |
| [Co-folding benchmark](https://zenodo.org/records/22874923) | Four .tar.gz files in benchmark_sources.csv | Pair archived AF3 and Protenix v2 scores by target and summarize in benchmark.csv. No new structure prediction. |
| [HER2 affinity](https://github.com/lewis-chinery/Tz_her2_affinity_and_beyond), [FLAb](https://github.com/Graylab/FLAb) | train/val/test.csv, spr_submitted.csv, spr_results.xlsx, flab_metadata.csv and referenced tables | Preserve the supplied split, match SPR records and audit catalog coverage. Source fingerprints in snapshot.json. Reacquire from providers for model replay. |

## Scope and reuse

The processed companion is for noncommercial reuse under [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/). Credit the original authors listed above and the companion, retain attribution and indicate changes. The Condado-Morales and Madsen adaptations retain their original CC BY-NC 4.0 terms. The companion does not relicense provider files or software. Commercial users should use their own measurements and check relevant permissions.

The thermal study used 70 IDs after excluding Var21–23. The release restores the three controls in a separate input file. In the historical stability tables, margins subtract 95 percentage points from SEC and 60 °C from each thermal measurement. Nonmonomer area is 100 minus monomer percentage. The desktop files use original units. Never feed the margin tables, model comparisons or later outcomes into the automatic selector. See THERMAL.md, STABILITY.md and DEPENDENCE.md in the software repository for estimands and limitations.
