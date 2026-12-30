# What survives an external data audit?

## One-year SEC outcomes

The [Condado-Morales et al. study](https://doi.org/10.1080/19420862.2024.2403156) describes 73 constructs, including nine anti-hapten controls. Figure 1 identifies Var21–23 as single-epitope controls within the eight records labeled biAb in Dataset S2. The primary comparison uses Var24–28, five biparatopic antibodies against one antigen, TNF. The eight-record sensitivity analysis overlaps this panel. Never add the two denominators. Other workbook labels provide descriptive checks within each label, with no pooled estimate.

We reused the [v0.12.0 quality policy](../examples/quality.json). Let $s$ denote initial SEC monomer (%) and $t$ denote aggregation onset (°C). Require $s\ge95$ and $t\ge60$. A known violation fails even when another value is missing. Remaining incomplete cases stay unknown. Select at most two passing rows by decreasing score, then ascending candidate ID.

$$
U=\frac12\left[\min\left(1,\frac{s-95}{5}\right)+\min\left(1,\frac{t-60}{20}\right)\right].
$$

Each candidate here cleared the temperature limit. Only Var27 cleared the SEC limit. Its score is 0.6125. No weight change can switch the winner while those gates stay fixed.

| Panel | Pass / total | Selected | Slots unused | One year, 40 °C | One year, 30 °C |
|---|---:|---|---:|---:|---:|
| Biparatopic TNF | 1 / 5 | Var27 | 1 | 73.13% | 93.73% |
| With controls | 4 / 8 | Var22, Var27 | 0 | 77.47% | 93.39% |

The endpoint is mean monomer percentage among the selected constructs, measured as relative SEC area after storage. The data cannot establish absolute mass recovery, improvement from baseline, clinical efficacy or independent replication. Including the control changes both the candidate pool and the number selected. Its higher mean at 40 °C cannot establish a selection benefit.

Across the 73 unique records, 66 have both early values and 67 have a one-year 40 °C measurement. The scFv label lacks all five onset measurements. The diAb label lacks a 40 °C outcome for one of two selections. Empty shortlists and incompletely measured shortlists both have blank means. Consult the selected and observed counts to tell them apart.

## Reproduction and provenance

~~~bash
python -S -m triage.stability --out local/stability
python -S -m unittest tests.test_stability
~~~

Run the public tests without optional source environment variables. For a fresh extraction with the project dependencies, supply a directory containing Dataset_S2_Assay_Results.xlsx directly or one level below. Set TRIAGE_PANEL_RAW to that directory to enable the workbook test. The pipeline checks the SHA-256 digest and reads the cached measurements.

~~~bash
python -m triage.stability --raw "$TRIAGE_PANEL_RAW" --out local/from-s2
~~~

- [Early data](stability/early.csv) preserve S2 rows 3–75, columns A and B, plus I minus 95 percentage points and W minus 60 °C. The adapter reverses those offsets and executes the same panel engine used for user CSVs.
- [Decisions](stability/decisions.csv) are written and hashed before opening the [endpoint file](stability/later.csv). Missing entries remain blank. Selection rejects extra input columns, missing IDs, duplicates and unexpected group membership.
- For observed values, the extractor checks that V + P + Q and U + R + S each equal 100 within $10^{-9}$ percentage points. It exports P + Q and R + S to six decimal places. Replay recovers each monomer percentage by subtraction from 100. Extra decimals support reproducibility and imply no additional assay precision.
- [Results](stability/stability.csv) and the [digest manifest](stability/manifest.json) allow a public replay. This separation prevents direct use of later columns in the ranker. The source was available during development. This is a retrospective analysis without blinding.

The derived S2 data and corresponding result tables in this directory credit Itzel Condado-Morales et al., *A comparative study of the developability of full-length antibodies, fragments, and bispecific formats reveals higher stability risks for engineered constructs*, mAbs (2024), [source and supplements](https://doi.org/10.1080/19420862.2024.2403156), [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/). Changes include column selection, centering, rounding, subgroup annotation and aggregation. Respect the noncommercial terms for those data. No source workbook or article is included.

## Steinmetz image tables

[Steinmetz et al.](https://doi.org/10.1080/19420862.2016.1162932) describe 150 all-glycine constructs. The three embedded Table 1 images contain 47, 50 and 48 visible records. We retain 145 rows. The difference of five cannot be resolved from these images. Five unproduced records are already inside the 145.

| Check | Finding |
|---|---|
| Format | 128 CODV-Ig and 17 CODV-Fab |
| Numeric yield | 140 rows, median 4 mg/L |
| Two positive binding measurements | 124 rows, median 5.7 pM for IL-4 and 60.1 pM for IL-13 |
| Ambiguous codes | 21 joint zero binding pairs, 15 zero aggregate values and one blank aggregate |
| Numeric yield, positive aggregate and both positive affinities | 123 rows |
| Yield at least 40 mg/L | Nine rows, all with aggregate above 2% |

The published columns identify IL-4 and IL-13 directly in Table 1 regardless of domain order. Joint zeros do not establish exceptionally strong binding. Zero aggregation can indicate a true zero or a placeholder, so the completeness calculation quarantines it. No high-yield record has that ambiguity. Main Table 1 and these images stay separate. Among the three main-table all-glycine Ig examples, T1-03 has no matching order, type and length tuple. T1-04 and T1-05 match those keys on image 3 rows 43 and 35, respectively, but both image rows say Fab. Similar values cannot settle identity.

Supplementary Table 2 has 15 rows across three target pairs. The affinity columns refer to positions in the printed order. Three records have two positive affinity measurements and two also have a TNF cellular measurement. Keep the three sets separate. Retain np (not produced), nm (not measured), na (not applicable), dashes and blanks as distinct codes. The local extract uses the contents within cell boundaries. The overprinted text at the border in row 6 is ambiguous and supplies no quantitative observation.

[Aggregate counts](stability/codv.json) are public. To inspect the row-level audit locally, use NumPy and Pillow with the original kmab-08-05-1162932-s001.docx. Set TRIAGE_STEINMETZ to its path for the optional round-trip test.

~~~bash
python -m triage.codv "$TRIAGE_STEINMETZ" --out local/codv
~~~

The decoder reads the first four embedded PNGs from the verified DOCX. It locates grid lines in the green channel, separates glyphs at blank columns and applies manually calibrated bitmap labels in encounter order. The second table uses manual format and order labels. This procedure is specific to the pinned file. Replaying the calibration checks reproducibility, while independent transcription would be needed to measure extraction error. The supplementary tables supply no new independent test of the earlier shortlist.
