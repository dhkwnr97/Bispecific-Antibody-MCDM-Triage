# Validation record · v0.9.0

## Selection from reported measurements

Each candidate needs yield ≥ 40 mg/L, capillary electrophoresis (CE) monomer ≥ 95%, size-exclusion chromatography (SEC) aggregates ≤ 2% and four positive apparent dissociation constants. The four conditions are labeled PD-L1 alone or with HER2 and labeled HER2 alone or with PD-L1. The absolute rule limits the maximum to 5 nM. The relative rule divides each value by its corresponding single-antigen parent measurement and limits the largest ratio to 2. Both rules run independently. These exploratory thresholds have no status as manufacturing specifications.

For eligible rows the four margins are 1 − minimum yield / observed yield, (CE − minimum CE) / (100 − minimum CE), 1 − SEC / maximum SEC and 1 − binding metric / binding limit. Higher is better. A candidate dominates another if it matches or exceeds every margin and improves at least one. The nondominated group comes first. Within each group the weighted mean determines order, then the identifier resolves ties. The budget is a ceiling of two. At the defaults, the gates alone determine membership.

| Stress test | Result |
|---|---|
| Yield 30, 40, 60 mg/L × CE 90, 95, 97% × SEC 1, 2, 3% × absolute 4, 5, 25 nM or relative 1.5, 2, 3× | 81 settings per objective. The historical run matched all 81 original relative sets and six original absolute sets. The notebook matched eligibility and selection order for all 162 new settings. |
| Four positive integer weights summing to ten | Across 84 settings, NHC-HER2 ranked first 52 times and CHC-HER2 32 times at 5 nM. NHC-PDL1 ranked first 69 times and CHC-PDL1 15 times at 2×. |
| Relax the limit to 25 nM | NHC-HER2 occupied one slot in all 84 settings. CHC-HER2 took the other 43 times and NHC-PDL1 41 times. |
| Relax the limit to 3× | Three formats qualified. NHC-PDL1, CHC-PDL1 and NHC-HER2 occupied 83, 53 and 32 slots respectively across the 84 settings. |

Grid counts describe changes in preferences and thresholds. Measurement variation requires a different analysis.

## Refit the FIDA data

[Flow-induced dispersion analysis (FIDA) workbooks and reference implementation](../legacy/SOURCES.md) provide the response data and model definition. The [parser](../triage/evidence.py) pairs each curve name with its concentration and apparent hydrodynamic radius columns. The [refit](../triage/uncertainty.py) checks that each of the 42 observed candidate or parent fields maps to exactly one curve. The two absent PD-L1 curves for CHC-CLC-HER2 remain absent.

At concentration $x$ in nM, let $a$ and $b$ denote the free and bound radii and $K$ the apparent dissociation constant. The local 1:1 model is

$$
R(x)=\frac{K+x}{K/a+x/b}=a+(b-a)\frac{x}{x+h},\qquad h=Kb/a.
$$

The fit gives each concentration mean equal weight, including the zero control where present. The workbook's plotting interval is separate from its data filter. For each of 1,501 log-spaced half-response values from 0.001 to 2,000 nM, profile out the intercept and amplitude by least squares. Interpolate around the optimum in log space and recover $K=ha/b$. Boundary optima, nonpositive radii and nonincreasing responses stop the run. A direct three-parameter SciPy nonlinear fit differed by less than 0.00023 nM on all 42 curves. Agreement between solvers checks the implementation of this model. Multivalency still limits mechanistic interpretation.

**Agreement with Table 3.** Forty of 42 refits fell within 0.05 nM of the published values. The largest absolute difference was 0.0676 nM. The median larger-to-smaller ratio was 1.0056. Both point-estimate shortlists matched the published-value analysis.

## Propagate technical variation

Resample readings with replacement within each curve and concentration, keeping the observed group sizes. Refit every curve in each of 2,000 draws with NumPy seed 37. Use one draw per parent across all candidates that share it. Hold yield, CE and SEC fixed and rerun the original decision code. Compare unordered shortlists with the published-value pair. The [aggregate output](repeatability.json) records every distinct set.

| Policy | Same pair | Other outcomes |
|---|---:|---|
| Absolute, 5 nM | 1,774 / 2,000 (88.7%) | CHC-HER2 alone in 226 draws |
| Relative, 2× | 1,818 / 2,000 (90.9%) | NHC-PDL1 with NHC-HER2 in 180 draws, CHC-PDL1 alone in 2 |

The NHC-HER2 single-antigen HER2 refit is 4.454 nM. Its 2.5th and 97.5th bootstrap percentiles are 3.794 and 5.281 nM, spanning the 5 nM limit. For the relative rule, the PD-L1 comparison is close to the boundary. Using unrounded estimates gives approximately 0.675 / 0.323 = 2.09, compared with 0.7 / 0.3 = 2.33 from the table.

**Sensitivity to centering.** Multiplying each reported value by its draw-to-refit ratio retains the original pairs in 1,734 absolute and 1,990 relative draws. The difference is especially large for the relative rule. This exercise changes the center of every curve and cannot attribute the entire change to rounding one parent.

Readings at a given concentration are treated as exchangeable. Curves and levels are resampled independently, apart from reuse of parent estimates. Singleton groups have no estimated within-group variation. Shared run effects, independent production lots, other assays, model misspecification and biological variability remain unresolved. These are conditional resampling frequencies. They cannot establish the probability of clinical success.

## Independent challenges for model use

| Question and evaluation | Baseline | Observed result and decision |
|---|---|---|
| Can a model reconstruct a masked 13-residue H3 loop? | Mean shape, median Cα RMSD 2.857 Å | Extra Trees reached 3.153 Å. Implausible adjacent spacing occurred in 83/89 predictions. Exclude the predicted geometry. |
| Can published co-folding predictions recover an interface? | Paired complex IDs and strict DockQ > 0.23 | AlphaFold 3 vs Protenix v2 reached 11/68 vs 8/68 for FoldBench Fv and 6/53 vs 2/53 for SAbDab2 Fv. [Paired counts](../legacy/results/benchmark.csv) apply to the selected no-template, no-MSA archives only. |
| Does a HER2 binding classifier generalize to affinity ranking? | Wild-type similarity gave average precision 0.451 and AUROC 0.641. Test prevalence was 0.328. | Logistic regression gave 0.839 and 0.902. Spearman correlation with negative SPR K_D was only 0.182 on 153 selected fits. Keep classification separate from affinity. |
| Do sequence features predict properties in Jain data? | Training median on five grouped folds, 137 pairs in 136 groups | Ridge vs median MAE was 8.004 vs 6.678 nm for AC-SINS, 1.072 vs 1.080 minutes for HIC and 4.577 vs 4.704 °C for Fab melting temperature. Gains varied by endpoint. |
| Does AC-SINS ranking transfer to 160 GDPa4 bispecifics? | Median MAE 12.181 nm. The mean of two measured parents reached 5.753 nm and rank correlation 0.880. | Sequence ridge MAE was 10.884 nm, yet rank correlation was −0.032. The measured comparator has extra experimental information. Exclude sequence predictions from selection. |

### Evaluation boundaries

- **Contacts.** Compare a spatial index with a separate grid implementation across seven interfaces and three cutoffs. All 21 sets agreed. For the pinned files, use HER2 label positions plus 22 and PD-L1 author positions. The 39 chain-specific loop windows are local definitions. Avoid transferring them to new chains.
- **H3.** From 1,511 records, select one representative per unique loop, split by hash and filter for overlap. The 444 representatives yielded 349 training, 89 test and six excluded loops. Enforce a minimum test-to-training Hamming distance of three. Use 128 trees, seed 37 and a minimum leaf size of two. Flag adjacent Cα spacings more than 0.4 Å from 3.8 Å. Sequence separation cannot guarantee lineage independence.
- **Binding.** Use the supplied random split of 367,042 training and 78,652 each validation and test examples. Check overlap and labels. Encode the ten variable positions with one-hot indicators. Of 768 SPR submissions, 190 had numeric fits, 462 were N/A, 102 were I.C. and 14 were missing. Check clone identity and kinetics, then filter for sequence overlap, repeat loops, length and design group. Selection of measurable cases limits inference.
- **Developability.** Group pairs connected by either chain. Standardize composition, chain length and charge-count features and fix ridge strength at 100. Exclude 49 training pairs with similar parents, leaving 88. The 0.95 SequenceMatcher cutoff is a heuristic. Jain means and GDPa4 PBS medians differ in protocol and summary. The 160 bispecifics reuse 65 parents. Dropping one parent at a time gave correlations from −0.071 to 0.091. This range describes sensitivity only.
