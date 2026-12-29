# Decision memo for the HER2 × PD-L1 panel

**If the requirement is an apparent dissociation constant at or below 5 nM in every condition, reserve the two follow-up slots for NHC-HER2 and CHC-HER2.** If the requirement is to retain parental binding within a factor of two, reserve them for NHC-PDL1 and CHC-PDL1. A requirement to meet both leaves both slots open.

## Why these decisions differ

The suffix identifies the IgG scaffold. The HER2 scaffold carries the PD-L1 binder KN035. The PD-L1 scaffold carries the HER2 binder 2Rs15d. The reference for each arm follows the binding domain. This matters because the reported HER2 single-domain Fc reference is 16.2 nM and the PD-L1 single-domain Fc reference is 0.3 nM.

| Format | Observation | Implication |
|---|---|---|
| NHC-HER2 | The worst value is 4.5 nM. One PD-L1 condition gives 0.7 nM against a 0.3 nM parent. | A format can clear 5 nM while exceeding twice its parent value. The absolute decision is sensitive to the HER2 titration. |
| CHC-HER2 | The worst value is 2.9 nM. The SEC aggregate peak is 1.8%. | Tightening SEC to 1% removes it despite its binding margin. |
| NHC-PDL1 | The maximum ratio is 1.44×. The worst absolute value is 17.9 nM. | Retention is compatible with a weak absolute value. |
| CHC-PDL1 | The largest ratio is 22.3 / 16.2, or 1.38×. | The HER2 reference explains why the relative rule accepts it. |

The other six formats miss at least one common quality threshold. CHC-CLC-HER2 also lacks two binding values. CHC-CLC changes valency, so the panel cannot isolate a causal effect of fusion site.

## Evidence still needed

Check assembly and aggregate levels in independent lots. Review whether simultaneous binding persists across assay orientations and suitable parent controls. The structural comparison covers individual interfaces. It cannot establish simultaneous engagement by an intact bispecific. None of the results measures clinical benefit or safety.

[Source records](../legacy/SOURCES.md) · [Technical repeatability](VALIDATION.md) · [Run the decision exercise](../notebooks/shortlist.ipynb)
