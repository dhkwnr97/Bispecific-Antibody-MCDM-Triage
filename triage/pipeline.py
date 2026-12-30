"""Run in a new directory. COMPLETE.json is written only after successful verification."""

import argparse
import json
import platform
from importlib.metadata import PackageNotFoundError, version
from pathlib import Path

from . import decision, flow, operations
from .io import ROOT, checked, dump, output_path, read, sha, snapshot_path


def environment():
    result = {"python": platform.python_version()}
    for pkg in (
        "numpy",
        "scipy",
        "scikit-learn",
        "gemmi",
        "openpyxl",
        "pyarrow",
        "duckdb",
        "polars",
        "mlflow-skinny",
        "boto3",
    ):
        try:
            result[pkg] = version(pkg)
        except PackageNotFoundError:
            pass
    return result


def science(out, raw, shared, metrics):
    from . import binding, develop, evidence, structure, uncertainty

    snapshot = ROOT / "docs/snapshot.json"
    spec = json.loads(snapshot.read_text(encoding="utf8"))
    for key, root in [("raw", raw), ("shared", shared)]:
        for name, digest in spec[key].items():
            checked(snapshot_path(root, name), digest)
    metrics["snapshot_sha256"] = sha(snapshot)
    metrics["evidence"] = evidence.run(raw, out)
    fida = read(out / "fida_qc.csv")
    if len(fida) != 42 or any(r["status"] != "observed" for r in fida):
        raise ValueError("FIDA coverage")
    metrics["evidence"]["curves"] = len(fida)
    print("v0.2.0 contacts and assays checked", flush=True)
    source = shared / "SAbDab2_v0.3.0/splits.tar.gz"
    structure.extract(source, out / "loops.npz")
    metrics["h3"] = structure.fit(out / "loops.npz", out)
    metrics["paired"] = structure.benchmark(shared, out)
    print("v0.3.0 masked H3 and paired DockQ checked", flush=True)
    metrics["binding"] = binding.run(raw, out)
    print("v0.4.0 fixed split and SPR checked", flush=True)
    metrics["flab"] = develop.flab(raw, out)
    checked(out / "flab_catalog.csv", spec["catalog"])
    print("v0.5.0 catalog and grouped folds checked", flush=True)
    metrics["transfer"] = develop.transfer(raw, out)
    print("v0.6.0 transfer challenge checked", flush=True)
    rows = read(raw / "assays.csv")
    metrics["repeatability"] = uncertainty.run(raw, out, rows)
    return rows


def run(out, raw=None, shared=None, track=False, seaweed=False):
    from .report import render

    if (raw is None) != (shared is None):
        raise ValueError("Supply both input roots or neither")
    out = output_path(out, raw, shared)
    out.mkdir(parents=True, exist_ok=False)
    m = {
        "version": "0.12.0",
        "source": "historical" if raw else "synthetic",
        "environment": environment(),
    }
    rows = science(out, raw, shared, m) if raw else decision.demo()
    m["decision"] = decision.analyze(rows, out, frozen=bool(raw))
    m["replay"] = flow.simulate(rows, out)
    for mode, k in [("absolute", "selected"), ("relative", "relative")]:
        if m["decision"][mode]["selected"] != m["replay"][k]:
            raise ValueError("Static and incremental decisions differ")
    m["storage"] = operations.columnar(out)
    print("v0.7.0 two policies and replay reconciled", flush=True)
    dump(out / "metrics.json", m)
    render(out, m)
    status = {"source": m["source"], "tracking": None, "seaweed": None}
    if track:
        measures = {
            "active": 14,
            "legacy_checks": m["decision"]["legacy_checked"],
            "grid": m["decision"]["grid"],
        }
        if raw:
            measures.update(
                absolute_matches=m["repeatability"]["absolute"]["matching"],
                relative_matches=m["repeatability"]["relative"]["matching"],
                h3_median=m["h3"]["median_A"],
                test_ap=m["binding"]["test"]["logistic"]["ap"],
                transfer_rho=m["transfer"]["ridge"]["rho"],
            )
        params = {
            "source": m["source"],
            "version": m["version"],
            "weights": "equal",
            "slots": 2,
            "absolute_nM": 5,
            "relative_fold": 2,
            "seed": 37,
            "snapshot": m.get("snapshot_sha256", "synthetic"),
        }
        status["tracking"] = operations.track(
            out,
            params,
            measures,
            [out / "metrics.json", out / "report.html", out / "events.parquet"],
        )
    if seaweed:
        status["seaweed"] = operations.seaweed(out / "events.parquet")
    status["sha256"] = {
        p.relative_to(out).as_posix(): sha(p)
        for p in sorted(out.rglob("*"))
        if p.is_file()
        and "mlflow" not in p.relative_to(out).parts
        and p.suffix != ".sqlite"
    }
    dump(out / "COMPLETE.json", status)
    print("v0.12.0 report and checksums ready", flush=True)
    return m


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--raw", type=Path)
    parser.add_argument("--shared", type=Path)
    parser.add_argument("--track", action="store_true")
    parser.add_argument("--seaweed", action="store_true")
    args = parser.parse_args()
    print(run(**vars(args))["decision"])
