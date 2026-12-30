#!/usr/bin/env bash
set -euo pipefail
export PYTHONPATH="$PWD"
case "$1" in
  python)
    python -m pip install numpy scipy scikit-learn gemmi openpyxl duckdb pyarrow polars==2.2.0 mlflow-skinny sqlalchemy alembic pandas
    python -m unittest discover -v
    node tests/check_atlas.cjs
    ;;
  airflow|nextflow|seaweed)
    bash "ci/$1.sh"
    ;;
  *) exit 1 ;;
esac
