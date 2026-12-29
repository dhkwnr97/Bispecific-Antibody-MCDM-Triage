#!/usr/bin/env bash
set -euo pipefail
python -m pip install 'boto3==1.45.9'
export AWS_ACCESS_KEY_ID=disposable
export AWS_SECRET_ACCESS_KEY="$(openssl rand -hex 18)"
export S3_BUCKET=triage-ci
container=$(docker run -d -p 127.0.0.1:8333:8333 -e AWS_ACCESS_KEY_ID -e AWS_SECRET_ACCESS_KEY -e S3_BUCKET chrislusf/seaweedfs:4.27 mini -dir=/data)
trap 'docker rm -f "$container" >/dev/null' EXIT
for n in {1..40}; do
  if curl -s -o /dev/null http://127.0.0.1:8333/; then break; fi
  sleep 2
done
python - <<'PY'
from pathlib import Path
from triage import flow,decision,operations
out=Path('local')
flow.simulate(decision.demo(),out)
path=out/'replay/timeline.json'
key=operations.seaweed(path)
assert key==operations.seaweed(path)
print('Two verified S3 round trips',key)
PY
