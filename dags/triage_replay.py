"""Bounded daily replay, one dated delivery at a time. Single-host shared volume."""

from datetime import datetime, timedelta, timezone

from airflow.sdk import dag, get_current_context, task

START = datetime(2025, 1, 1, tzinfo=timezone.utc)


@dag(
    dag_id="triage_replay",
    schedule=timedelta(days=1),
    start_date=START,
    end_date=START + timedelta(days=5),
    catchup=True,
    max_active_runs=1,
    tags=["simulated", "historical"],
)
def triage_replay():
    @task(retries=1, retry_delay=timedelta(seconds=5))
    def ingest_interval():
        import os
        from pathlib import Path

        from triage.replay import ingest

        instant = get_current_context()["logical_date"]
        seq = (instant.date() - START.date()).days + 1
        event = ingest(Path(os.environ["TRIAGE_INBOX_ROOT"]), seq)
        return {k: event[k] for k in ("batch", "status", "active")}

    @task
    def reconcile(event):
        import os
        from pathlib import Path

        from triage.replay import history, verify_receipt

        verify_receipt(Path(os.environ["TRIAGE_INBOX_ROOT"]), event["batch"])

        e = history(Path(os.environ["TRIAGE_INBOX_ROOT"]))[event["batch"] - 1]
        expected = [
            "accepted",
            "accepted",
            "quarantined",
            "accepted",
            "duplicate",
            "accepted",
        ]
        if (
            e["status"] != expected[e["batch"] - 1]
            or e["active"] != [4, 9, 9, 11, 11, 14][e["batch"] - 1]
        ):
            raise ValueError("Unexpected outcome for replay interval")
        return event

    reconcile(ingest_interval())


replay_dag = triage_replay()
