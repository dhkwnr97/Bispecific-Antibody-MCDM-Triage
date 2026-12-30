import csv
import hashlib
import json
import os
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
AA = "ACDEFGHIKLMNPQRSTVWY"


def snapshot_path(root, name):
    """Resolve either spelling of the study directory without changing pinned hashes."""
    folders = ("Madsen.et.al..2023.mAbs", "Madsen.et.al.2023.mAbs")
    path = Path(name)
    if path.parts[0] not in folders:
        return root / path
    matches = [root / d for d in folders if (root / d).is_dir()]
    if len(matches) > 1:
        raise ValueError("Ambiguous Madsen folders. Supply a snapshot with only one.")
    return matches[0].joinpath(*path.parts[1:]) if matches else root / path


def output_path(path, *inputs):
    target = Path(path).resolve()
    parts = [segment.casefold() for segment in target.parts]
    blocked = {("adclens", "data"), ("data", "raw")}
    roots = [*inputs, os.getenv("TRIAGE_RAW"), os.getenv("TRIAGE_SHARED")]
    if (
        "adclens_data" in parts
        or blocked.intersection(zip(parts, parts[1:]))
        or any(target.is_relative_to(Path(p).resolve()) for p in roots if p)
    ):
        raise ValueError("Read-only source")
    return target


def sha(path):
    with Path(path).open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def read(path):
    with Path(path).open(encoding="utf-8-sig", newline="") as f:
        table = csv.DictReader(f, strict=True)
        if not table.fieldnames or len(set(table.fieldnames)) != len(table.fieldnames):
            raise ValueError("Missing or duplicate column names")
        return list(table)


def save(path, rows, *, exclusive=False):
    path = output_path(path)
    rows = list(rows)
    if not rows:
        raise ValueError(f"No rows for {path.name}")
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("x" if exclusive else "w", encoding="utf8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def dump(path, obj):
    path = output_path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(
        json.dumps(obj, ensure_ascii=False, allow_nan=False, sort_keys=True, indent=2)
        + "\n",
        encoding="utf8",
    )


def checked(path, expected):
    if sha(path) != expected:
        raise ValueError("Snapshot mismatch: " + path.name)
    return path
