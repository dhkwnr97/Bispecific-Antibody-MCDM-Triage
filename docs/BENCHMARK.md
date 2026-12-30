# What did ranking add at the same budget?

The primary screen selected **Var27**. Initial SEC monomer alone selected the same antibody. The entire 2.06 percentage point difference from a uniform one-slot draw came from screening. Once the gates left a single eligible antibody, no ranking rule could change that choice. This release retains the previous rules and reports a negative result in a secondary panel.

## Read the primary result

The [source audit](STABILITY.md) defines the five biparatopic TNF candidates, Var24–28. The endpoint is mean monomer percentage by relative SEC area after one year. Higher is better. We evaluate 40 °C first and show 30 °C as a sensitivity check on the same constructs.

| Policy over the five complete records | One slot | 40 °C | 30 °C |
|---|---|---:|---:|
| Quality gates and equal weights | Var27 | 73.13% | 93.73% |
| Highest initial SEC monomer | Var27 | 73.13% | 93.73% |
| Highest aggregation onset | Var26 | 71.97% | 88.29% |
| Uniform sampling, exact expectation | One of five | 71.07% | 89.56% |

The 40 °C differences from SEC, aggregation onset and the uniform expectation are 0.00, +1.16 and +2.06 percentage points. Exactly one of the five possible draws matches or exceeds the observed choice. This fraction describes this finite panel. It provides no population significance test.

**Using both slots changes the question.** There are ten distinct pairs. Without the gates, SEC chooses Var27 and Var28 (71.90% at 40 °C) and aggregation onset chooses Var26 and Var27 (72.55%). The latter is the best observed pair at 40 °C. Uniform sampling averages 71.07% again. The screened policy leaves its second slot empty. We report no two-slot performance for it and assign no monetary value to the unused slot.

## Where the rule fails

- **mAb-scFvbiAb.** Four of seven records pass. The multi-criteria policy picks Var31 and Var30. Both single-metric rules pick the same pair after gating. Their 40 °C mean is 46.43%, the lowest of the six eligible pairs. The four eligible candidates average 62.15%, a difference of −15.72 percentage points. At 30 °C the difference is −1.39 points. The failure is shared by all three rankings. Two of the seven outcomes at 40 °C are missing, so comparison against a uniform draw from all seven spans −28.20 to +0.37 points.
- **biscFv.** The chosen pair averages 38.96% at 40 °C. It trails uniform sampling within the three qualifiers by 7.05 points. Aggregation onset alone selects a different pair with a 15.00 point advantage over the multi-criteria choice.
- **Control inclusion.** Pooling Var21–23 with Var24–28 produces an apparent 8.11 point advantage over SEC with ID-based tie breaking. The two SEC cutoff choices give a range from 0.00 to 8.11 points. A control is in the multi-criteria pair. This sensitivity analysis overlaps the primary panel.
- **Missing outcomes.** The two eligible diAb records must both be selected, so the paired difference within that pool is exactly zero even though Var61 lacks a 40 °C result. The absolute mean remains unknown. The scFv label has no eligible candidates and stays in the [coverage report](stability/stability.csv).

These labels cover different formats and include controls and related constructs. There is no pooled success rate. A study with multiple eligible candidates, outcome-independent rule selection and new measured outcomes is still needed to test whether uncertainty-aware ranking improves selection.

## Statistical contract

Let $C$ be the set with complete early measurements, $E\subseteq C$ the passing set, $k=\min(2,|E|)$ and $S$ the selected set. Every direct comparison uses exactly $k>0$ selections. Single-metric policies sort raw measurements in descending order, breaking ties by ascending ID. All score-equivalent choices at the cutoff also enter a separate sensitivity range. The complete pool measures the combined effect of screening and ranking. The eligible pool isolates ranking. A capacity row shows two-slot alternatives only when the screened policy underfills and at least two complete candidates exist.

For a pool $P$, a uniform draw without replacement gives every subset of size $k$ the same probability. Each record is included with probability $k/|P|$. Its expected contribution to the selected mean is therefore $y_i/|P|$. We check this identity against exhaustive enumeration using rational arithmetic. With complete outcomes the observed contrast decomposes as

$$
\bar y_S-\bar y_C=(\bar y_E-\bar y_C)+(\bar y_S-\bar y_E).
$$

The first term measures screening and the second measures ranking. These are descriptive differences. Their interpretation depends on the chosen gates and panel.

For a contrast of two means, let $w_i=\mathbf{1}(i\in A)/|A|-\mathbf{1}(i\in B)/|B|$. The uniform expectation uses the full pool for $B$. With observed indices $O$ and missing indices $M$, a monomer percentage can range from 0 to 100. The sharp lower and upper bounds under those restrictions alone are

$$
L=\sum_{i\in O}w_i y_i+100\sum_{i\in M}\min(w_i,0),\qquad
H=\sum_{i\in O}w_i y_i+100\sum_{i\in M}\max(w_i,0).
$$

A shared missing outcome cancels when its two weights agree. Bound the contrast directly, as adding independently calculated worst cases can count the same unobserved value twice. These are identification bounds. There is no sampling confidence level. For tie sensitivity take the smallest lower bound and largest upper bound across every allowed pair of tied resolutions.

## Sensitivity to early measurement error

Allow the true initial SEC and aggregation onset to differ from the recorded values by at most $d_s$ percentage points and $d_t$ °C per antibody. Allow every combination within those limits, capping SEC at 100%. The gates and utility are monotone. An antibody has its best chance when its own values are high and all others are low. Reverse those choices for its worst case. Test both corners with the original budget and tie rule.

- Var27 stays selected for every perturbation with $d_s\le4.6$ and $d_t\le6.1$. Both limits are inclusive. A larger radius on either axis can make it fail.
- Var28 can fill the second slot once $d_s$ reaches 1.1, since its measured SEC is 93.9%. That boundary gives no probability of clearing the gate.

These radii are hypothetical stress tests. The study does not supply a calibrated measurement-error distribution for this decision. Individual possibilities need not occur together. The test suite also checks a larger stress scenario against all $2^{10}$ corner assignments.

## Reproduce and inspect

Run from the repository root with Python 3.13. No network access, GPU or study files are needed for the public replay.

~~~bash
python -S -m triage.benchmark --out local/benchmark
python -S -m unittest tests.test_benchmark
~~~

Leave TRIAGE_PANEL_RAW unset for the standard-library tests. The [optional source test](../tests/test_benchmark.py) uses openpyxl and the original workbook to check every subset interval against columns V and U, independently of the transformed component sums. Two rounding steps allow a tolerance of 0.00000101 percentage points.

| Artifact | How to read it |
|---|---|
| [benchmark.csv](stability/benchmark.csv) | 44 rows by panel, pool and temperature. The k column gives the number drawn. Each policy has ID-tiebroken selections and a count of cutoff options. The vs columns subtract the comparator from the multi-criteria mean. The ties columns include all cutoff choices. The match_or_beat count is blank for incomplete pools or missing reference policies. |
| [subsets.csv](stability/subsets.csv) | 796 subset records, including repeated memberships across temperatures and pools. The lo and hi columns report the mean bounds in percent. These rows are dependent. |
| [envelope.csv](stability/envelope.csv) | Membership for each of five constructs at 30 radius combinations. Always, possible and never refer to selection within the specified rectangle. |
| [benchmark.json](stability/benchmark.json) | Frozen input digests, output checksums and zero-selection exclusions. |

All derived S2 results retain the [attribution and noncommercial source terms](STABILITY.md#reproduction-and-provenance) of [Condado-Morales et al.](https://doi.org/10.1080/19420862.2024.2403156). This comparison uses already inspected outcomes. The exact calculations describe the released data at their stored precision.
