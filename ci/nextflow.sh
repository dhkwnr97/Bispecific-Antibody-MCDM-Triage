#!/usr/bin/env bash
set -euo pipefail
export PYTHONDONTWRITEBYTECODE=1
export NXF_VER=25.10.2
export NXF_ANSI_LOG=false
python -m pip install nextflow==26.10.5
python -m triage.flow fixture local/demo.csv
nextflow run main.nf --panel local/demo.csv --outdir local/nf
nextflow run main.nf --panel local/demo.csv --outdir local/nf-resume -resume -with-trace local/resume.tsv
python - <<'PY'
import csv,json
from pathlib import Path
rows=list(csv.DictReader(Path('local/resume.tsv').open(),delimiter='\t'))
assert len(rows)==3 and all(r['status']=='CACHED' for r in rows),rows
assert json.loads(Path('local/nf/verified.json').read_text())['matched']
PY
