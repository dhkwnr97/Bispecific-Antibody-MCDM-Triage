"""Score one comparable candidate panel without study-specific identifiers."""

import argparse
import csv
import json
import re
from collections import Counter
from decimal import Decimal
from fractions import Fraction
from pathlib import Path

from .io import dump, output_path, read, save, sha

# Canonical input names specify the measurand and unit. Directions are fixed.
HIGH = {
    "yield_mg_L",
    "yield_mg",
    "hek_titer_mg_L",
    "ce_monomer_pct",
    "sec_monomer_pct",
    "tm1_C",
    "fab_tm_C",
    "tagg_C",
}
LOW = {"sec_agg_pct", "initial_hmwp_pct"}
QUALITY = {
    "yield_mg_L": (40, None, 1),
    "ce_monomer_pct": (95, 100, 1),
    "sec_agg_pct": (2, 0, 1),
}
PROFILES = ("full", "binding", "developability", "reduced", "custom")
CONTEXT = ("target_a", "target_b", "assay")
SINGLE = ("kd_a", "kd_b")
DUAL = SINGLE + ("kd_a_with_b", "kd_b_with_a")
PARENT = ("parent_a_kd", "parent_b_kd")
FACTORS = {"pM": Fraction(1, 1000), "nM": 1, "uM": 1000, "µM": 1000, "μM": 1000}
BINDING = {
    f"{key}_{unit}": (key, scale)
    for key in DUAL + PARENT
    for unit, scale in FACTORS.items()
}
IDS = {"candidate_id", "parent_a_id", "parent_b_id", *CONTEXT}
FIELDS = HIGH | LOW | IDS | BINDING.keys()


def require(ok, message):
    if not ok:
        raise ValueError(message)


def number(raw, label):
    """Parse finite, bounded decimal strings without binary rounding at a gate."""
    token = str(raw).strip()
    require(
        len(token) <= 64
        and re.fullmatch(
            r"[+-]?(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[Ee][+-]?[0-9]{1,3})?", token
        ),
        f"{label}: expected a finite decimal",
    )
    d = Decimal(token)
    require(abs(d.adjusted()) <= 100, f"{label}: exponent outside supported range")
    return Fraction(d)


def measure(key, raw, label):
    value = number(raw, label)
    if key in BINDING:
        require(value > 0, f"{label}: KD must be positive")
        return value * BINDING[key][1]
    if key.endswith("_pct"):
        require(0 <= value <= 100, f"{label}: percentage outside [0,100]")
    elif not key.endswith("_C"):
        require(value >= 0, f"{label}: negative quantity")
    return value


def policy(profile, objective, config):
    require(profile in PROFILES, "Choose a supported profile")
    require(
        isinstance(config, dict) and not config.keys() - {"columns", "rules"},
        "Unexpected configuration",
    )
    if profile in ("full", "binding", "reduced"):
        require(
            objective in ("absolute", "relative"),
            "Specify --objective absolute or relative",
        )
    else:
        require(objective is None, "This profile does not use a binding objective")
    if profile != "custom":
        require("rules" not in config, "Only custom accepts rules")
        rules = dict(QUALITY)
        if profile == "binding":
            rules.clear()
        if profile == "reduced":
            del rules["ce_monomer_pct"]
        return rules
    spec = config.get("rules")
    require(isinstance(spec, dict) and spec, "Custom needs a nonempty rules object")
    rules = {}
    for key, row in sorted(spec.items()):
        require(
            key in HIGH | LOW and isinstance(row, list) and len(row) == 3,
            f"{key}: use a supported metric and [limit, goal, weight]",
        )
        limit, goal = (measure(key, v, key) for v in row[:2])
        weight = number(row[2], key)
        require(
            weight > 0 and (goal > limit if key in HIGH else goal < limit),
            f"{key}: invalid direction or weight",
        )
        rules[key] = (limit, goal, weight)
    return rules


def mapping(headers, aliases):
    require(
        isinstance(aliases, dict) and aliases.keys() <= FIELDS,
        "Unknown canonical column",
    )
    require(
        all(isinstance(k, str) and k.strip() for k in headers),
        "Empty or extra CSV header",
    )
    require(
        all(isinstance(v, str) and v in headers for v in aliases.values()),
        "Mapped source column missing",
    )
    names = {k: k for k in headers & FIELDS}
    for dest, src in aliases.items():
        # An alias may clarify an unlabeled field but cannot override stated units.
        units = re.findall(
            r"(?<![a-zA-Z])(?:[fpnumµμ]M|M|mg/L|mg|g/L|%|°C)(?![a-zA-Z])", src
        )
        if dest not in IDS:
            expected = (
                dest.rsplit("_", 1)[-1]
                if dest in BINDING
                else (
                    "%"
                    if dest.endswith("_pct")
                    else "°C"
                    if dest.endswith("_C")
                    else "mg"
                    if dest == "yield_mg"
                    else "mg/L"
                )
            )
            for unit in units:
                require(
                    unit == expected
                    or (
                        unit in FACTORS
                        and expected in FACTORS
                        and FACTORS[unit] == FACTORS[expected]
                    ),
                    f"Unit conflict between {src} and {dest}",
                )
        require(
            src == dest or (dest not in names and src not in FIELDS),
            f"Ambiguous mapping for {dest}",
        )
        names[dest] = src
    require(len(set(names.values())) == len(names), "Source column mapped twice")
    require("candidate_id" in names, "Missing candidate_id")
    seen = set()
    for name in headers - set(names.values()):
        require(
            not name.startswith(("kd_", "parent_a_kd", "parent_b_kd")),
            f"Unsupported affinity field {name}",
        )
    for name in names.keys() & BINDING.keys():
        key, _ = BINDING[name]
        require(key not in seen, f"Multiple units for {key}")
        seen.add(key)
    return names


def observations(rows, names, binding):
    records = {}
    parents = {}
    context = None
    for line, row in enumerate(rows, 2):
        require(
            row.keys() == rows[0].keys()
            and all(isinstance(v, str) for v in row.values()),
            f"Record {line}: ragged CSV",
        )
        record = {}
        for key, src in names.items():
            raw = row[src].strip()
            if key in IDS:
                require(
                    not re.search(r"[\x00-\x1f]", raw),
                    f"Record {line}: invalid identifier",
                )
                record[key] = raw
            elif raw:
                target = BINDING[key][0] if key in BINDING else key
                record[target] = measure(key, raw, f"Record {line}, {src}")
        name = record["candidate_id"]
        require(
            name and name[0] not in "=+-@" and name not in records,
            f"Record {line}: missing, unsafe or duplicate candidate_id",
        )
        group = tuple(record.get(k, "") for k in CONTEXT)
        if binding:
            require(
                all(group) and group[0] != group[1],
                f"Record {line}: specify distinct targets and assay",
            )
        if context is None:
            context = group
        require(
            group == context,
            "Split mixed targets or assay methods into separate panels",
        )
        for i, arm in enumerate("ab"):
            ref = record.get(f"parent_{arm}_id")
            value = record.get(PARENT[i])
            if value is not None:
                require(
                    ref and ref != name,
                    f"Record {line}: missing or self-referencing parent {arm}",
                )
                require(
                    parents.setdefault((arm, ref), value) == value,
                    f"Record {line}: conflicting parent {arm} KD",
                )
        records[name] = record
    return records, dict(zip(CONTEXT, context, strict=True))


def assess(r, rules, profile, objective):
    missing = []
    failed = []
    components = {}
    for key, (limit, goal, weight) in rules.items():
        value = r.get(key)
        if value is None:
            missing.append(key)
        elif value < limit if key in HIGH else value > limit:
            failed.append(key)
        else:
            # The original yield margin is asymptotic. Custom goals are linear.
            utility = (
                1 - limit / value
                if goal is None
                else min(1, (value - limit) / (goal - limit))
            )
            components[key] = (utility, weight)
    peak = None
    if objective:
        relative = objective == "relative"
        observed = []
        for j, key in enumerate(DUAL if profile == "full" else SINGLE):
            value = r.get(key)
            parent = PARENT[j % 2]
            if value is None:
                missing.append(key)
            if relative and parent not in r:
                missing.append(parent)
                continue
            if value is None:
                continue
            point = value / r[parent] if relative else value
            observed.append(point)
            if point > (2 if relative else 5):
                failed.append(key)
        if observed:
            peak = max(observed)
            components[objective] = (1 - peak / (3 if relative else 25), 1)
    status = "fail" if failed else "unknown" if missing else "pass"
    score = None
    if status == "pass":
        score = sum(u * w for u, w in components.values()) / sum(
            w for u, w in components.values()
        )
    return dict(
        candidate_id=r["candidate_id"],
        status=status,
        failed="|".join(failed),
        missing="|".join(dict.fromkeys(missing)),
        max_observed=float(peak) if peak is not None else None,
        score=score,
    )


def evaluate(rows, profile, objective=None, *, budget=2, config=None):
    """Rank eligible rows only. Equal scores break by Unicode candidate ID."""
    require(type(budget) is int and budget > 0, "Budget must be a positive integer")
    require(rows, "Empty panel")
    config = {} if config is None else config
    rules = policy(profile, objective, config)
    names = mapping(set(rows[0]), config.get("columns", {}))
    active = set(rules)
    if objective:
        active.update(DUAL if profile == "full" else SINGLE)
        if objective == "relative":
            active.update(PARENT)
            active.update(("parent_a_id", "parent_b_id"))
    used = {k for k in names if (BINDING[k][0] if k in BINDING else k) in active}
    require(used - IDS, "No requested measurement columns found")
    records, context = observations(rows, names, objective is not None)
    results = [assess(records[k], rules, profile, objective) for k in sorted(records)]
    passing = sorted(
        (r for r in results if r["status"] == "pass"), key=lambda r: -r["score"]
    )
    ranks = {r["candidate_id"]: i for i, r in enumerate(passing, 1)}
    selected = list(ranks)[:budget]
    tie = (
        len(passing) > budget
        and passing[budget - 1]["score"] == passing[budget]["score"]
    )
    for r in results:
        rank = ranks.get(r["candidate_id"])
        r.update(rank=rank, selected=rank is not None and rank <= budget)
        if rank is not None:
            r["score"] = float(r["score"])
    counts = Counter(r["status"] for r in results)
    missing_counts = Counter(
        field for r in results for field in r["missing"].split("|") if field
    )
    ignored = sorted(
        set(rows[0])
        - {names[k] for k in used | ({"candidate_id", *CONTEXT} & names.keys())}
    )
    return dict(
        profile=profile,
        objective=objective,
        budget=budget,
        selected=selected,
        unused=budget - len(selected),
        boundary_tie=tie,
        context=context,
        counts={s: counts[s] for s in ("pass", "fail", "unknown")},
        missing_counts=dict(missing_counts),
        observed_unit={"relative": "fold", "absolute": "nM", None: None}[objective],
        complete=sum(not r["missing"] for r in results),
        total=len(results),
        evaluable=len(results) - counts["unknown"],
        columns=names,
        ignored=ignored,
        config=config,
        rows=results,
    )


def unique(pairs):
    data = dict(pairs)
    require(len(data) == len(pairs), "Duplicate configuration key")
    return data


def run(source, out, profile, objective=None, *, budget=2, config_path=None):
    out = output_path(out, source, config_path)
    digest = sha(source)
    config = {}
    if config_path:
        config = json.loads(
            Path(config_path).read_text(encoding="utf-8-sig"),
            object_pairs_hook=unique,
            parse_float=str,
        )
        require(isinstance(config, dict), "Configuration must be an object")
    result = evaluate(read(source), profile, objective, budget=budget, config=config)
    require(sha(source) == digest, "Input changed during analysis")
    out.mkdir(parents=True, exist_ok=False)
    path = out / "decisions.csv"
    save(path, result.pop("rows"), exclusive=True)
    result.update(version="0.14.1", input_sha256=digest, decisions_sha256=sha(path))
    dump(out / "COMPLETE.json", result)
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("csv", type=Path)
    parser.add_argument("--profile", required=True, choices=PROFILES)
    parser.add_argument("--objective", choices=("relative", "absolute"))
    parser.add_argument("--budget", type=int, default=2)
    parser.add_argument(
        "--config", type=Path, help="JSON column aliases and optional custom rules"
    )
    parser.add_argument("--out", type=Path, required=True, help="A new directory")
    args = parser.parse_args()
    try:
        result = run(
            args.csv,
            args.out,
            args.profile,
            args.objective,
            budget=args.budget,
            config_path=args.config,
        )
    except (OSError, ValueError, csv.Error) as e:
        parser.error(str(e))
    print(
        json.dumps(
            {
                k: result[k]
                for k in ("counts", "selected", "unused", "boundary_tie", "ignored")
            }
        )
    )


if __name__ == "__main__":
    main()
