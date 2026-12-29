"""An ordered historical replay. One immutable transaction per delivery."""

import csv
import hashlib
import io
import json
import sqlite3
from collections import Counter
from contextlib import closing

from .decision import FIELDS, IDS, evaluate, parse
from .io import dump, output_path, save, sha


def prepare(root, rows):
    if set(parse(rows)) != set(IDS):
        raise ValueError("Incomplete panel")
    by_id = {r["id"]: r for r in rows}
    ordered = [by_id[k] for k in IDS]
    inbox = output_path(root / "inbox")
    if output_path(root / "ledger.sqlite").exists():
        raise FileExistsError("Existing replay")
    inbox.mkdir(parents=True, exist_ok=False)
    # Simulated QC incident, followed by the original data and an exact resend.
    invalid = [{**ordered[9], "ce_monomer_pct": "101"}]
    batches = [
        ordered[:4],
        ordered[4:9],
        invalid,
        ordered[9:11],
        ordered[9:11],
        ordered[11:],
    ]
    for i, rows_i in enumerate(batches, 1):
        save(inbox / f"{i:02d}.csv", rows_i)
    with closing(sqlite3.connect(output_path(root / "ledger.sqlite"))) as db, db:
        db.execute(
            "create table manifest (seq integer primary key, expected text not null)"
        )
        db.executemany(
            "insert into manifest values(?,?)",
            [(i, sha(inbox / f"{i:02d}.csv")) for i in range(1, 7)],
        )
        db.execute(
            "create table events (seq integer primary key, digest text not null, event text not null)"
        )
        db.execute(
            "create table records (id text primary key, seq integer not null, payload text not null)"
        )


def history(root):
    with closing(sqlite3.connect(output_path(root / "ledger.sqlite"))) as db:
        return [
            json.loads(x[0])
            for x in db.execute("select event from events order by seq")
        ]


def ingest(root, seq):
    if seq not in range(1, 7):
        raise ValueError("batch index")
    payload = (root / "inbox" / f"{seq:02d}.csv").read_bytes()
    digest = hashlib.sha256(payload).hexdigest()
    with (
        closing(sqlite3.connect(output_path(root / "ledger.sqlite"), timeout=30)) as db,
        db,
    ):
        db.execute("begin immediate")
        previous = db.execute(
            "select digest,event from events where seq=?", (seq,)
        ).fetchone()
        if previous:
            if previous[0] != digest:
                raise ValueError("Previously processed input changed")
            return json.loads(previous[1])
        if seq != db.execute("select count(*)+1 from events").fetchone()[0]:
            raise ValueError("Out of order")
        active = {
            k: json.loads(v) for k, v in db.execute("select id,payload from records")
        }
        reason = ""
        try:
            table = csv.DictReader(
                io.StringIO(payload.decode("utf-8-sig")), strict=True
            )
            if table.fieldnames != FIELDS:
                raise ValueError("header")
            new = list(table)
            if not new:
                raise ValueError("empty")
            parse(new)
            if any(r["id"] in active and active[r["id"]] != r for r in new):
                raise ValueError("conflicting record")
            expected = db.execute(
                "select expected from manifest where seq=?", (seq,)
            ).fetchone()
            if expected != (digest,):
                raise ValueError("source mismatch")
            inserts = [r for r in new if r["id"] not in active]
        except (ValueError, csv.Error) as exc:
            reason = (
                str(exc)
                if str(exc)
                in ("header", "empty", "conflicting record", "source mismatch")
                else "schema or range"
            )
            status = "quarantined"
        else:
            status = "accepted" if inserts else "duplicate"
            for r in inserts:
                active[r["id"]] = r
                db.execute(
                    "insert into records values(?,?,?)", (r["id"], seq, json.dumps(r))
                )
        event = dict(
            batch=seq,
            status=status,
            reason=reason,
            sha256=digest,
            active=len(active),
            simulated=True,
            selected=evaluate(active.values())["selected"],
            relative=evaluate(active.values(), "relative")["selected"],
        )
        db.execute("insert into events values(?,?,?)", (seq, digest, json.dumps(event)))
        return event


def verify_receipt(root, seq):
    with closing(sqlite3.connect(output_path(root / "ledger.sqlite"))) as db:
        pair = db.execute(
            "select expected,digest from manifest join events using(seq) where seq=?",
            (seq,),
        ).fetchone()
    if (
        not pair
        or pair[0] != pair[1]
        or pair[0] != sha(root / "inbox" / f"{seq:02d}.csv")
    ):
        raise ValueError("Delivery does not match prepared snapshot")


def advance(root):
    i = len(history(root)) + 1
    return ingest(root, i) if i <= 6 else None


def finish(root):
    events = [ingest(root, k) for k in range(1, 7)]
    for e in events:
        verify_receipt(root, e["batch"])
    counts = dict(Counter(e["status"] for e in events))
    if [e["status"] for e in events] != [
        "accepted",
        "accepted",
        "quarantined",
        "accepted",
        "duplicate",
        "accepted",
    ] or events[-1]["active"] != 14:
        raise ValueError("unexpected replay outcome")
    result = dict(
        counts=counts,
        active=events[-1]["active"],
        selected=events[-1]["selected"],
        relative=events[-1]["relative"],
    )
    dump(root / "timeline.json", events)
    return result
