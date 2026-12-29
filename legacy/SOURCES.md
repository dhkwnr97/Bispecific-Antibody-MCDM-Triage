# Sources and reuse

This independent reanalysis uses published measurements, deposited coordinates and previously generated model predictions. The public examples contain derived summaries. Consult each provider for the terms that apply to its files.

| Input | Source and transformation |
|---|---|
| `assays.csv` | Madsen, Kristensen, Buell and Goletz, *mAbs* 15, 2189432 (2023). [Tables 1–3](https://pmc.ncbi.nlm.nih.gov/articles/PMC10038023/) provide the published measurements. We standardized IDs and units for ten constructs and four references. The notebook contains quality margins and worst-case binding summaries. |
| Four FIDA workbooks | [Supplementary material](https://doi.org/10.1080/19420862.2023.2189432). The analysis independently implements the 1:1 radius model and local averaging described in the [authors' analysis code, version 3.3.0](https://github.com/andreasvisbech/Plotly_data_analysis/blob/3.3.0/plot_it_scripts/scatter_module_v2.py). |
| HER2 coordinates | Original PDBx/mmCIF files for [1N8Z](https://www.rcsb.org/structure/1N8Z), [1S78](https://www.rcsb.org/structure/1S78) and [6OGE](https://www.rcsb.org/structure/6OGE). See the [wwPDB data policy](https://www.rcsb.org/pages/usage-policy). |
| PD-L1 coordinates | Oxford Protein Informatics Group, [SAbDab2 ML v0.3.0](https://zenodo.org/records/23343734), [paper](https://doi.org/10.1093/nar/gkag1091), [terms](https://sabdab.opig.stats.ox.ac.uk/downloads), [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The local snapshot renames `splits_final/pdb_00005x8l_G_L.cif` and `splits_final/pdb_00005jds_B_+.cif` from `splits.tar.gz` to `5X8L.cif` and `5JDS.cif`. The corresponding PDB records are [5X8L](https://www.rcsb.org/structure/5X8L) and [5JDS](https://www.rcsb.org/structure/5JDS). |
| `results/benchmark.csv` | [Co-folding study](https://doi.org/10.1080/19420862.2026.2760737), [archived predictions](https://zenodo.org/records/22874923) and [author code](https://gitlab.doc.ic.ac.uk/sormanni-lab/cofolding-benchmarking). We paired IDs and aggregated the authors' scores from four archives. |

[Checksums](checksums.txt) identify the exact local files, including the standardized CSV. The CSV digest applies to that transcription only. [Archive checksums](results/benchmark_sources.csv) and the [extended manifest](../docs/snapshot.json) identify the remaining files. See the [runbook](../docs/RUNBOOK.md) for the binding and developability datasets. No blanket license for third-party data or model weights is implied.
