# Bispecific Antibody MCDM Triage

**Ten HER2 × PD-L1 formats. Two follow-up slots. Which binding requirement should decide who gets them?**

A 5 nM ceiling selects **NHC-HER2 and CHC-HER2**. Preserving parental binding within twofold selects **NHC-PDL1 and CHC-PDL1**. No format meets both requirements. The change comes from the choice of reference, even with identical quality gates and equal weights.

[**Run in Google Colab**](https://colab.research.google.com/github/dhkwnr97/Bispecific-Antibody-MCDM-Triage/blob/main/notebooks/shortlist.ipynb) · [Preview the executed notebook](notebooks/shortlist.ipynb) · [Read the decision memo](docs/REVIEW.md) · [Check CI](https://github.com/dhkwnr97/Bispecific-Antibody-MCDM-Triage/actions/workflows/verify.yml)

![Four formats clear quality screening. Both HER2 scaffolds fall below 5 nM, while both PD-L1 scaffolds fall below twice their parental values.](docs/shortlists.svg)

**Try it.** In Colab, choose **Runtime → Run all**. In the last code cell, lower the absolute limit to 4 nM. Only CHC-HER2 remains under that rule. Now lower the SEC limit to 1% as well. Both slots stay open. The notebook uses derived summaries of published measurements and runs without downloads, package installation or a GPU. The full analysis also covers raw titrations, structural contacts and independent model evaluations.

## From measurements to a decision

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

### Technical stack and tools used

| Layer | Tools | What ran |
|---|---|---|
| Analysis | Python 3.13, uv, NumPy, SciPy, openpyxl, Gemmi | Spreadsheet parsing, curve fitting, bootstrap replay and coordinate analysis |
| Learning | scikit-learn | Extra Trees, logistic regression and ridge regression with explicit baselines |
| Data checks | SQLite, Polars or PyArrow, Parquet, DuckDB | Transactional receipts and event reconciliation. The historical run used PyArrow and CI exercises Polars. |
| Scheduling | [Apache Airflow](dags/triage_replay.py) | Six dated DAG tests. Batch 3 was quarantined and batch 5 was a duplicate. Active rows progressed through 4, 9, 9, 11, 11 and 14. |
| Workflow | [Nextflow DSL2](main.nf) | Two policy tasks and one reconciliation task. The resume test requires all three cache hits. |
| Tracking and storage | [MLflow and SeaweedFS](triage/operations.py), boto3 | Local SQLite tracking with artifact checks. A separate loopback S3 test verifies two round trips of the synthetic event table. |
| Reproduction | [GitHub Actions](.github/workflows/verify.yml), unittest, Jupyter | Four isolated CI jobs, notebook output checks and additional local tests against the historical snapshot |

Airflow schedules work. The [ingestion code](triage/replay.py) enforces checksums, ordering and transaction rules. The project demonstrates a bounded replay on one host. It has no live instrument feed.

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

Open `local/demo/report.html` or `local/explorer.html`. The synthetic example tests software behavior. Use the notebook above for the historical shortlist. The full historical analysis requires separately obtained source files and a matching transcription. The repository distributes code, aggregate evidence and the reduced decision exercise. Source data, sequences and individual predictions remain local.

[Historical runbook](docs/RUNBOOK.md) · [Source attribution](legacy/SOURCES.md) · [Input hashes](docs/snapshot.json) · [Development record](docs/PLAN.md)
