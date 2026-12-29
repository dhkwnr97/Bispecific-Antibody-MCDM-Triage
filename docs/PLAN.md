# Development record

The central question is how to allocate two follow-up slots when a common binding target and retention of parent binding favor different formats.

| Stage | Decision and evidence |
|---|---|
| 0.1 | Freeze the measurements, references and [baseline eligibility sets](../legacy/results/absolute.csv). |
| 0.2 | Check 21 contact sets with two independent methods and map 42 titrations to assay fields. |
| 0.3 | Compare masked loop prediction with a mean shape. Audit paired co-folding scores. Retain structures as context. |
| 0.4 | Compare a binding classifier with wild-type similarity, then check the scores against SPR. Keep affinity gates measurement-based. |
| 0.5 | Inventory FLAb2 and validate three properties with shared-chain groups. |
| 0.6 | Evaluate transfer to bispecifics. Keep parent measurements as a separate comparator. |
| 0.7 | Compare two policies under a fixed budget and sweep thresholds and weights. Reconcile staged arrivals with batch decisions. |
| 0.8 | Verify orchestration, archives and run tracking. Generate a local review page and a separate interactive explorer. |
| 0.9 | Refit titrations, replay technical variation and cross-check a portable notebook against all 162 threshold settings. |

## Next evidence needed

Independent production lots would allow a separate estimate of between-lot variation. Preserve lot, run, sample and replicate identifiers. Predefine the primary policy and a comparison with the current baseline before evaluating an independent panel. New models should enter the decision process only after a held-out comparison demonstrates useful gains at the same review budget.
