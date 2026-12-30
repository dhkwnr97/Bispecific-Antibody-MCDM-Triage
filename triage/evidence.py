"""Sequence and contact audit scoped to five pinned coordinate files."""

import math
import re
from collections import defaultdict

import gemmi
from openpyxl import load_workbook
from scipy.spatial import cKDTree

from legacy import review

from .io import ROOT, checked, read, save, snapshot_path

# Explicit sequence windows for these chains only. Do not transfer offsets to other antibodies.
LIGHT = [(27, 32), (50, 52), (89, 97)]
WINDOWS = {
    "T": [LIGHT, [(26, 33), (51, 58), (97, 109)]],
    "P": [LIGHT, [(26, 33), (51, 58), (97, 108)]],
    "Atezo": [LIGHT, [(26, 33), (51, 58), (97, 107)]],
    "KN035": [[(28, 35), (53, 60), (99, 119)]],
}


def validate(key, value):
    if (
        not math.isfinite(value)
        or (key.endswith("_pct") and not 0 <= value <= 100)
        or (key.endswith("_nM") and value <= 0)
        or (key == "yield_mg_L" and value < 0)
    ):
        raise ValueError(key)


def verify(raw):
    for line in (ROOT / "legacy/checksums.txt").read_text().splitlines():
        h, name = line.split()
        checked(raw / name, h)
    rows = read(raw / "assays.csv")
    for r in rows:
        for k, v in r.items():
            if k != "id" and v:
                validate(k, float(v))
    review.DATA = raw
    return rows


def coords(p):
    block = gemmi.cif.read_file(str(p)).sole_block()
    atoms = defaultdict(list)
    seq = defaultdict(dict)
    fields = "group_PDB label_asym_id label_seq_id auth_seq_id label_comp_id type_symbol label_alt_id occupancy pdbx_PDB_model_num Cartn_x Cartn_y Cartn_z"
    for r in block.find("_atom_site.", fields.split()):
        group, chain, i, auth, res, elem, alt, occ, model, x, y, z = r
        if (
            group != "ATOM"
            or elem in {"H", "D"}
            or model != "1"
            or alt not in {".", "A"}
            or float(occ) <= 0
        ):
            continue
        seq[chain][int(i)] = gemmi.find_tabulated_residue(res).one_letter_code
        atoms[chain].append((int(i), int(auth), (float(x), float(y), float(z))))
    return atoms, {
        k: "".join(d.get(i, "-") for i in range(1, max(d) + 1)) for k, d in seq.items()
    }


def curves(raw):
    for p in sorted(
        snapshot_path(raw, "Madsen.et.al.2023.mAbs/Raw_data").glob(
            "FIDA_affinity*.xlsx"
        )
    ):
        wb = load_workbook(p, read_only=True, data_only=True)
        try:
            names = [
                r[0]
                for r in wb["Plotly"].iter_rows(min_row=2, values_only=True)
                if r[0]
            ]
            data = list(wb["Data"].iter_rows(min_row=3, values_only=True))
            for i, name in enumerate(names):
                points = []
                for row in data:
                    if 2 * i + 1 >= len(row):
                        continue
                    x, y = row[2 * i : 2 * i + 2]
                    m = re.search(r"\[([0-9.,]+)\s*nM\]", str(x))
                    if m and y is not None:
                        points.append(
                            (
                                float(m[1].replace(",", ".")),
                                float(str(y).replace(",", ".")),
                            )
                        )
                yield p.name, name, points
        finally:
            wb.close()


def fida(raw, out):
    records = [
        dict(
            file=file,
            curve=name,
            points=len(points),
            concentrations=len(set(x for x, y in points)),
            status="observed" if points else "unparsed",
        )
        for file, name, points in curves(raw)
    ]
    save(out / "fida_qc.csv", records)
    return len({r["file"] for r in records})


def run(raw, out):
    rows = verify(raw)
    expected = review.interfaces()
    loops, contacts, chains = [], [], []
    data = {p: coords(raw / (p + ".cif")) for p in sorted({t[:4] for t in expected})}
    for tag, (ag, fab) in review.PAIRS.items():
        pdb = tag[:4]
        atoms, seq = data[pdb]
        agent = tag.split("_")[1].rstrip("12")
        tree = cKDTree([a[2] for a in atoms[ag]])
        epi = {c: set() for c in review.CUTS}
        for chain, regions in zip(fab, WINDOWS[agent], strict=True):
            role = "H" if chain == fab[-1] else "L"
            s = seq[chain]
            chains.append(dict(tag=tag, chain=chain, role=role, observed_sequence=s))
            labels = {}
            for j, (lo, hi) in enumerate(regions, 1):
                loop = s[lo - 1 : hi]
                if len(loop) != hi - lo + 1 or "-" in loop:
                    raise ValueError("Incomplete CDR window")
                labels.update({k: role + str(j) for k in range(lo, lo + len(loop))})
                loops.append(
                    dict(
                        tag=tag,
                        chain=chain,
                        loop=role + str(j),
                        label_start=lo,
                        label_end=lo + len(loop) - 1,
                        sequence=loop,
                    )
                )
            mind = {}
            for i, _, xyz in atoms[chain]:
                for ix in tree.query_ball_point(xyz, 5.0):
                    pos, auth, q = atoms[ag][ix]
                    key = (i, auth if pdb in review.PD else pos + 22)
                    mind[key] = min(mind.get(key, math.inf), math.dist(xyz, q))
            for (i, pos), d in sorted(mind.items()):
                for c in epi:
                    if d <= c:
                        epi[c].add(pos)
                contacts.append(
                    dict(
                        tag=tag,
                        chain=chain,
                        label_seq_id=i,
                        region=labels.get(i, "outside_window"),
                        antigen_position=pos,
                        numbering="auth" if pdb in review.PD else "P04626",
                        distance_A=round(d, 5),
                    )
                )
        if epi != expected[tag]:
            raise ValueError("Footprint disagreement " + tag)
    save(out / "loops.csv", loops)
    save(out / "contacts.csv", contacts)
    save(out / "chains.csv", chains)
    save(
        out / "epitopes.csv",
        [
            dict(tag=t, cut_A=c, count=len(s), positions="|".join(map(str, sorted(s))))
            for t, cs in expected.items()
            for c, s in cs.items()
        ],
    )
    return dict(
        pairs=len(expected),
        loops=len(loops),
        assays=len(rows),
        fida_files=fida(raw, out),
    )
