#!/usr/bin/env bash
set -euo pipefail
export PYTHONPATH="$PWD"
export AIRFLOW_HOME="$PWD/local/af"
export AIRFLOW__CORE__DAGS_FOLDER="$PWD/dags"
export AIRFLOW__CORE__LOAD_EXAMPLES=False
export AIRFLOW__CORE__EXECUTOR=LocalExecutor
export TRIAGE_INBOX_ROOT="$PWD/local/arrivals"
python -m pip install 'apache-airflow==3.1.5' --constraint https://raw.githubusercontent.com/apache/airflow/constraints-3.1.5/constraints-3.13.txt
python -c 'from pathlib import Path; from triage import decision,replay; replay.prepare(Path("local/arrivals"),decision.demo())'
airflow db migrate
for day in 01 02 03 04 05 06; do
  airflow dags test triage_replay "2025-01-${day}T00:00:00+00:00"
done
python - <<'PY'
from pathlib import Path
from triage import replay
p=Path('local/arrivals')
assert len(replay.history(p))==6
print(replay.finish(p))
PY
