"""Small stateless process entry points for Nextflow and CI."""

import argparse
import json
from pathlib import Path

from . import decision, replay
from .io import dump, read, save


def policy(rows, out, mode):
    dump(
        out / (mode + ".json"),
        dict(mode=mode, selected=decision.evaluate(rows, mode)["selected"]),
    )


def simulate(rows, out):
    root = out / "replay"
    replay.prepare(root, rows)
    result = replay.finish(root)
    if replay.finish(root) != result:
        raise ValueError("Retry changed result")
    return result


def combine(rows, out, absolute, relative):
    inputs = [json.loads(p.read_text()) for p in [absolute, relative]]
    if [x["mode"] for x in inputs] != ["absolute", "relative"]:
        raise ValueError("Reversed policies")
    result = simulate(rows, out)
    if [x["selected"] for x in inputs] != [result["selected"], result["relative"]]:
        raise ValueError("Replay mismatch")
    dump(out / "verified.json", dict(matched=True, simulated=True, **result))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("action", choices=["fixture", "absolute", "relative", "verify"])
    parser.add_argument("panel", type=Path)
    args = parser.parse_args()
    if args.action == "fixture":
        save(args.panel, decision.demo(), exclusive=True)
    elif args.action == "verify":
        combine(
            read(args.panel), Path("."), Path("absolute.json"), Path("relative.json")
        )
    else:
        policy(read(args.panel), Path("."), args.action)
