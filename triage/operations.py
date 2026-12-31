"""Local tracking and explicit, opt-in archival of derived evidence."""

import hashlib
import json
import os
from contextlib import closing
from pathlib import Path


def columnar(out):
    import duckdb

    rows = json.loads((out / "replay/timeline.json").read_text(encoding="utf8"))
    rows = [
        {**r, "selected": "|".join(r["selected"]), "relative": "|".join(r["relative"])}
        for r in rows
    ]
    path = out / "events.parquet"
    try:
        import polars as pl
    except ImportError:
        import pyarrow as pa
        import pyarrow.parquet as pq

        pq.write_table(pa.Table.from_pylist(rows), path)
        engine = "pyarrow"
    else:
        pl.DataFrame(rows).write_parquet(path)
        engine = "polars"
    with duckdb.connect() as db:
        n, uniq, accepted, active = db.execute(
            """select count(*),count(distinct batch),
              count(*) filter (where status='accepted'),max(active) from read_parquet(?)""",
            [str(path)],
        ).fetchone()
    if (n, uniq, accepted, active) != (6, 6, 4, 14):
        raise ValueError("Invalid replay table")
    return dict(engine=engine, batches=n, accepted=accepted, active=active)


def track(out, params, metrics, files):
    # Keep opt-in tracking local, including in the synthetic smoke test.
    os.environ["MLFLOW_DISABLE_TELEMETRY"] = "true"
    from mlflow.tracking import MlflowClient

    base = out.resolve() / "mlflow"
    base.mkdir(exist_ok=True)
    client = MlflowClient(tracking_uri="sqlite:///" + (base / "runs.sqlite").as_posix())
    name = "Bispecific Antibody MCDM Triage"
    experiment = client.get_experiment_by_name(name)
    eid = (
        experiment.experiment_id
        if experiment
        else client.create_experiment(
            name, artifact_location=(base / "artifacts").as_uri()
        )
    )
    rid = client.create_run(eid, run_name="v0.14.0").info.run_id
    try:
        for k, v in params.items():
            client.log_param(rid, k, v)
        for k, v in metrics.items():
            client.log_metric(rid, k, float(v))
        for f in files:
            client.log_artifact(rid, str(f.resolve()))
        paths = {a.path for a in client.list_artifacts(rid)}
        if paths != {f.name for f in files}:
            raise ValueError("Missing tracking artifact")
        data = client.get_run(rid).data
        if data.metrics != metrics or data.params != {
            k: str(v) for k, v in params.items()
        }:
            raise ValueError("Tracking mismatch")
    except Exception:
        client.set_terminated(rid, status="FAILED")
        raise
    client.set_terminated(rid, status="FINISHED")
    return dict(
        id=rid,
        status=client.get_run(rid).info.status,
        metrics=data.metrics,
        artifacts=sorted(paths),
    )


def archive(client, bucket, path):
    content = path.read_bytes()
    digest = hashlib.sha256(content).hexdigest()
    key = f"triage/sha256/{digest}/{path.name}"
    try:
        client.put_object(Bucket=bucket, Key=key, Body=content, IfNoneMatch="*")
    except Exception as exc:
        if (
            getattr(exc, "response", {})
            .get("ResponseMetadata", {})
            .get("HTTPStatusCode")
            != 412
        ):
            raise
    with closing(client.get_object(Bucket=bucket, Key=key)["Body"]) as stream:
        if hashlib.sha256(stream.read()).hexdigest() != digest:
            raise ValueError("S3 readback mismatch")
    return key


def seaweed(path):
    import boto3
    from botocore.config import Config

    client = boto3.client(
        "s3",
        endpoint_url="http://127.0.0.1:8333",
        region_name="us-east-1",
        aws_access_key_id=os.environ["AWS_ACCESS_KEY_ID"],
        aws_secret_access_key=os.environ["AWS_SECRET_ACCESS_KEY"],
        config=Config(
            s3={"addressing_style": "path"},
            request_checksum_calculation="when_required",
        ),
    )
    return archive(client, os.environ["S3_BUCKET"], Path(path))
