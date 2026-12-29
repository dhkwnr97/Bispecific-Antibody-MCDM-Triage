# Reproduce the analysis

Choose a scope before installing dependencies. [The portable notebook](../notebooks/shortlist.ipynb) contains all inputs for the decision exercise. The synthetic command in the [README](../README.md) exercises the pipeline and storage without source data. Only the historical workflow requires the full snapshot.

## Historical input contract

Set `TRIAGE_RAW` and `TRIAGE_SHARED` to separate read-only input roots. Output must go to a fresh directory outside both roots. The [snapshot](snapshot.json), [six baseline hashes](../legacy/checksums.txt) and [four archive hashes](../legacy/results/benchmark_sources.csv) identify the exact files. New provider versions may have different hashes.

| Root | Relative path | Origin |
|---|---|---|
| RAW | `assays.csv` and `1N8Z.cif`, `1S78.cif`, `6OGE.cif`, `5X8L.cif`, `5JDS.cif` | [Provenance and transformations](../legacy/SOURCES.md) |
| RAW | `Madsen.et.al..2023.mAbs/Raw_data/FIDA_affinity*.xlsx` | Four [supplementary workbooks](https://doi.org/10.1080/19420862.2023.2189432) with Plotly and Data sheets |
| RAW | `Tz_her2_affinity_and_beyond/data` | Three [fixed split CSV files](https://github.com/lewis-chinery/Tz_her2_affinity_and_beyond), SPR submissions and results |
| RAW | `FLAb2/data` | [FLAb](https://github.com/Graylab/FLAb) metadata and the referenced files. The run validates the complete catalog digest. |
| RAW | `GDPa4/GDPa4.1_20260616.csv` | [GDPa4](https://huggingface.co/datasets/ginkgo-datapoints/GDPa4) under the provider's access terms |
| SHARED | `SAbDab2_v0.3.0/splits.tar.gz` | [SAbDab2 ML](https://zenodo.org/records/23343734) |
| SHARED | `zenodo_22874923` | [Four precomputed prediction archives](https://zenodo.org/records/22874923) |

The standardized 14-row assay transcription is local. [The schema and identifiers](../triage/decision.py) define its columns. To inspect the expected layout, generate a fictional panel with `python -m triage.flow fixture local/example.csv`. Use UTF-8, empty fields for missing measurements and the original numerical precision. Never substitute this example for the historical input. A new transcription with different bytes requires an independently reviewed manifest. This repository does not distribute raw files, sequences or individual predictions.

## Run the pinned analysis

From the checkout, install the [locked dependencies](../requirements.lock) as shown in the README. In a POSIX shell with both variables defined, run the following commands.

```bash
uv run --no-sync python -m unittest discover -v
uv run --no-sync python -m triage --raw "$TRIAGE_RAW" --shared "$TRIAGE_SHARED" --out local/history --track
uv run --no-sync python -m triage.explore --assays "$TRIAGE_RAW/assays.csv" --out local/history/explorer.html
```

In PowerShell use `$env:TRIAGE_RAW` and `$env:TRIAGE_SHARED`. The historical classifier uses the locked scikit-learn version. That version warns that the liblinear solver is deprecated. Recheck the fixed split and SPR metrics before changing solvers.

Open `report.html` for decisions and `explorer.html` for 810 precomputed combinations of settings and preferences. Inspect `metrics.json` and compare `repeatability.json` with the [reference counts](repeatability.json). The pipeline writes `COMPLETE.json` after successful verification. Its file hashes exclude the MLflow store and SQLite files. The separately generated explorer is outside that manifest.

## Replay six arrivals

The fixture starts from a fixed panel. The replay sees accepted rows only up to each logical date. The active counts are 4, 9, 9, 11, 11 and 14. Arrival 3 contains a synthetic 101% CE value. Arrival 5 repeats arrival 4. Both leave the active panel unchanged. These dates simulate deliveries, so they cannot measure prospective performance.

The SQLite ledger pins a SHA-256 digest for each delivery. Changed bytes or a skipped sequence stop ingestion. A retry of the same receipt returns its recorded event. Invalid or conflicting rows quarantine the batch. Records and decisions commit together. The implementation assumes one host and a fixed panel. A live deployment would also need sample, run and lot identifiers, access controls and an approval workflow.

## Verify each integration separately

Run each script from a clean Linux checkout in a separate environment. The [workflow](../.github/workflows/verify.yml) creates four independent jobs.

| Command | Evidence |
|---|---|
| `bash ci/check.sh python` | Runs tests, including notebook output checks, MLflow metric and artifact retrieval, and Polars → Parquet → DuckDB reconciliation. Historical tests require local inputs. |
| `bash ci/check.sh airflow` | Tests the Airflow 3.1.5 DAG on six logical dates. Each date resolves to one batch, including retries. This is a bounded DAG test without a live scheduler or instrument feed. |
| `bash ci/check.sh nextflow` | Runs two policy tasks and a reconciliation task with Nextflow 25.10.2. Requires three cache hits on resume and a matching `verified.json`. |
| `bash ci/check.sh seaweed` | Starts a disposable SeaweedFS 4.27 container on loopback. Writes and retrieves the synthetic Parquet timeline twice and checks content hashes. |

For Nextflow, set `PYTHONPATH` to the checkout and run `nextflow run main.nf --panel PATH --outdir local/nf` with a verified panel. Choose a fresh `local/NAME` on each run, including when using `-resume`.

The optional `--track` flag stores parameters, metrics and three artifacts in local MLflow backed by SQLite. The optional `--seaweed` flag requires boto3, a local S3 endpoint at 127.0.0.1 on port 8333 and environment variables `AWS_ACCESS_KEY_ID`, `AWS_SECRET_ACCESS_KEY` and `S3_BUCKET`. Only the derived event table travels through this integration. Keep credentials and generated artifacts outside version control.
