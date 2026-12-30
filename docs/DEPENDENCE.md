# Dependence audit for the HER2 × PD-L1 panel

## Question and evidence

For a single format, how much can its technical pass frequency vary if we only know each curve's empirical distribution? The [historical study](STUDY.md) fixes an independent resampling scheme across curves. Identity of a shared reference is preserved within each draw. The present audit varies the pairing of curves while retaining each marginal distribution. It isolates one assumption within the resampling model.

The four quality-screened formats each have two labeled antigens and two binding conditions per antigen. The limits are 4, 5 or 25 nM and 1.5, 2 or 3 times the matched parental affinity. For each fold limit a second analysis freezes the parent at the all-readings refit. This changes the threshold distribution and serves as a diagnostic. A frozen result need not lie inside the range for a variable parent.

| Example | Original resampled pairing | Independent benchmark | Range over all pairings | Fixed-parent range |
|---|---:|---:|---:|---:|
| NHC-HER2 at 5 nM | 88.70% | 88.66% | 88.55–89.60% | Inapplicable |
| NHC-HER2 at 2× | 29.55% | 29.76% | 0–72.05% | 22.55–22.55% |
| NHC-PDL1 at 2× | 99.90% | 99.80% | 97.95–100% | 99.85–99.85% |
| CHC-PDL1 at 2× | 100% | 100.00% | 99.90–100% | 100–100% |
| NHC-PDL1 at 1.5× | 50.40% | 49.64% | 0–93.65% | 48.35–57.45% |

Numbers are rounded for display. CHC-PDL1's twofold product benchmark is 0.99999825. The original resampled pairing uses one realized panel of 2,000 bootstrap draws. The product benchmark averages over all combinations of the finite marginals under independent curves, conditional on using a common threshold for both conditions. The difference between the two reflects pairing. Neither quantity is a prediction for another laboratory.

## Computation and proof

Fix one antigen and sort the $N$ threshold slots from smallest to largest. A slot can receive exactly one value from each of two length-$N$ vectors $X,Y$. Each measurement is used once per pairing. The absolute threshold is constant. The relative threshold is a scalar multiple of one parent value shared by both conditions. Write $a_j$ and $b_j$ for the counts of values at most the threshold in slot $j$, indexed from one. Equal measurements pass. The possible passing sets grow with the threshold. The possible failing sets shrink.

**Maximum.** Of the first $j$ slots, at most $\min(a_j,b_j)$ can pass. All remaining $N-j$ slots might pass. Taking the smallest such upper bound gives $H$. Assign the $H$ smallest observations of each vector in ascending order to the last $H$ slots. At slot $j=N-H+k$, both counts are at least $k$ by construction. Both assigned observations therefore pass. Fill the remaining slots arbitrarily. This attains the upper bound.

**Minimum.** To make a slot fail, assign one witness strictly above its threshold from either vector. Each witness can cover one slot. In suffix $j,\ldots,N$ the total pool of distinct eligible witnesses is $2N-a_j-b_j$. At least

$$
(N-j+1)-(2N-a_j-b_j)=a_j+b_j-N-j+1
$$

slots in that suffix must pass. Take the largest such deficit or zero, whichever is greater, as $L$. To attain it, process the largest thresholds first. Assign one unused failure witness whenever possible. Every previously assigned witness qualifies for the current threshold. A new uncovered slot therefore occurs only when the current suffix deficit exceeds the previous maximum. The number of uncovered slots ends at $L$. Complete each vector's unused positions separately. The lower bound rules out any additional failures among uncovered slots.

The count inequalities also bound mixtures of pairings. The constructions already attain the two extrema with permutations. [Extremal dependence and rearrangements](https://arxiv.org/abs/1512.03232) provide broader context. The proof here relies on the nested pass sets of this particular assay rule.

**Between antigens.** The two antigen blocks within a format have distinct reference curves. Align their successful slots for maximum overlap and place them as far apart as possible for minimum overlap. This gives the intersection bounds in the [README](../README.md#deriving-the-pass-range). Changing an entire block's order preserves its internal pairing. The extrema for different candidates, different thresholds or different rules may require incompatible pairings. Combining their endpoints to simulate a panel would discard shared references.

**Computation.** NumPy sorts each vector and uses right-sided binary search. Consecutive identical count pairs are represented by a run length. On such a run the lower constraint is largest at its first slot and the upper constraint smallest at its last slot. The benchmark sums the run length times $a_j b_j$ and divides by $N^3$. The complete algorithm uses $O(N\log N)$ time and $O(N)$ memory per block. No correlation coefficient is fitted.

## What a loss ratio can decide

This is an illustrative binary prediction for a resampled pass event. Let $p$ range from $l$ to $h$. The loss of a false pass is $r$ units and that of a missed pass is one unit. A correct prediction costs zero. Under ties the pass label wins. A label is robust when it minimizes expected loss throughout the interval. Otherwise the result is unresolved. Maximum regret relative to the better label at each fixed $p$ is

$$
R_{\mathrm{pass}}=\max(0,r-(1+r)l),\qquad
R_{\mathrm{fail}}=\max(0,(1+r)h-r).
$$

At the twofold gate with equal losses, NHC-HER2 is unresolved. Its worst regrets are 1 for pass and 0.441 for fail. With a fourfold penalty for a false pass the cutoff becomes 80%, above its entire range. These labels neither replace measured gates nor change the two-slot ranking. [Loss scenarios](results/loss.csv) cover ratios of 1, 4, 9 and 19. The ratios illustrate preferences and have no currency units.

## Reproduction and checks

- The public command `python -m triage.dependence --out local/bounds` verifies the digest of [arms.csv](results/arms.csv) and reconstructs all 36 candidate intervals, all 144 loss rows and the chart. The three values per arm are lower frequency, independent benchmark and upper frequency. The script converts endpoints to integer counts before testing loss ties.
- The historical command `python -m triage.dependence --raw "$TRIAGE_RAW" --out local/bounds-full` verifies the [historical inputs](study_inputs.csv), refits curves, checks every original pairing against its bounds and reconstructs the arm file byte for byte. Its additional outputs are `arms.csv` and `paired.csv`. Only aggregate summaries are distributed.
- [Unit tests](../tests/test_dependence.py) compare the formulas against all permutations in 50 seeded small problems, including repeated values. An independent rectangular assignment check uses SciPy on 80 further problems. With the local archive the suite also compares all 72 arm scenarios against slotwise greedy matching. The public tests cover malformed inputs, equality, a shared denominator, monotonicity across caps and output consistency.

## What remains unidentified

The [primary study](https://doi.org/10.1080/19420862.2023.2189432) and [earlier FIDA report](https://doi.org/10.1021/acs.analchem.2c02705) do not give us a verified independent repeat panel for this purpose. A [comparison of EGFR × PD-L1 formats](https://doi.org/10.3390/pharmaceutics14071381) uses surface plasmon resonance. Its measurement process cannot supply the missing run-level distribution for FIDA. We found no matched public series linking separate run days, preparation batches, controls and these same four conditions with a later blinded endpoint.

For a future [expected value of sample information](https://doi.org/10.1177/0272989X20912402) analysis, a useful record links format, antigen, condition, parent, batch, run date, concentration, replicate identity and response. A separate outcome table should identify what was learned later. Repeated readings of one preparation cannot by themselves estimate between-preparation variation. A calibrated predictive distribution, update rule and agreed decision loss are still needed. The utility may be nonmonetary. Costs are needed to evaluate financial net benefit.

For a descriptive 1.0 release, retain the shared-parent calculation, the fixed-parent comparison and explicit limitations. Require independent validation before claiming prospective performance or recommending a specific experiment by expected benefit.
