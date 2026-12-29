#!/usr/bin/env bash
set -euo pipefail
export PYTHONPATH="$PWD"
case "$1" in
  python)
    python -m pip install numpy scipy scikit-learn gemmi openpyxl duckdb pyarrow polars mlflow-skinny sqlalchemy alembic pandas
    python -m unittest discover -v
    ;;
  airflow|nextflow|seaweed)
    bash "ci/$1.sh"
    ;;
  *) exit 1 ;;
esac
