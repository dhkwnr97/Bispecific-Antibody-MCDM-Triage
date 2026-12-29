"""Offline reanalysis of published data. Python standard library only."""
import argparse
import csv
import hashlib
import io
import itertools
import math
import tarfile
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parent
DATA = ROOT / "data"
OUT = ROOT / "results"
# label_asym_id, not auth_asym_id. Each listed HER2 label_seq_id starts at P04626:23.
PAIRS = {"1N8Z_T": ("C","AB"), "1S78_P1": ("A","CD"), "1S78_P2": ("B","EF"),
         "6OGE_P": ("A","BC"), "6OGE_T": ("A","DE"),
         "5X8L_Atezo": ("D","EF"), "5JDS_KN035": ("B","A")}
PD = {"5X8L", "5JDS"}
CUTS = (4, 4.5, 5)


def sha(path):
    with path.open("rb") as fh:
        h = hashlib.sha256()
        for block in iter(lambda: fh.read(1048576), b""):
            h.update(block)
        return h.hexdigest()


def save(name, rows):
    with (OUT / name).open("w", encoding="utf8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def screen(fold=2, sec=2, min_yield=40, ce=95):
    with (DATA / "assays.csv").open(encoding="utf8") as fh:
        records = list(csv.DictReader(fh))
    rows = {x["id"]: {k: float(v) if v else None for k,v in x.items() if k != "id"}
            for x in records}
    if len(records) != 14 or len(rows) != 14:
        raise ValueError("Unexpected panel or duplicate identifier")
    out = {}
    for name, x in rows.items():
        if name.startswith(("PDL1","HER2")):
            continue
        pd, her = (("PDL1","HER2-sdFc") if name.endswith("PDL1") else ("PDL1-sdFc","HER2"))
        values = [x[k] for k in ("pd_alone_nM","pd_with_her_nM","her_alone_nM","her_with_pd_nM")]
        base = [rows[pd]["pd_alone_nM"]]*2 + [rows[her]["her_alone_nM"]]*2
        flags = []
        for field, bad in [("yield_mg_L",lambda v:v<min_yield),
                           ("ce_monomer_pct",lambda v:v<ce), ("sec_agg_pct",lambda v:v>sec)]:
            if x[field] is None or bad(x[field]):
                flags.append(field)
        worst = None
        if None in values:
            flags.append("incomplete")
        else:
            if not all(math.isfinite(v) and v>0 for v in values+base):
                raise ValueError(name)
            worst = max(a/b for a,b in zip(values,base))
            if worst > fold:
                flags.append("relative_KD")
        out[name] = dict(id=name, **x, pd_reference=pd, her_reference=her,
                         worst_fold=round(worst,6) if worst is not None else None,
                         flags="|".join(flags) or "pass")
    return out


def passed(fold, sec=2, **kwargs):
    return [k for k,v in screen(fold,sec,**kwargs).items() if v["flags"]=="pass"]


def absolute(limit):
    # Same analytical quality criteria, replace parental comparison by an absolute KD cap.
    return [k for k,x in screen(fold=math.inf).items() if x["flags"]=="pass"
            and max(v for field,v in x.items() if field.endswith("_nM")) <= limit]


def read_atoms(pdb):
    # Deliberately narrow reader for the five frozen PDBx files only.
    fields, chains = [], defaultdict(list)
    with (DATA / (pdb+".cif")).open(encoding="utf8") as fh:
        for line in fh:
            if line.startswith("_atom_site."):
                fields.append(line.strip().split(".",1)[1])
            if not line.startswith("ATOM "):
                continue
            row = dict(zip(fields, line.split(), strict=True))
            if (row["pdbx_PDB_model_num"] != "1" or row["label_alt_id"] not in {".","A"}
                    or row["type_symbol"] in {"H","D"} or float(row["occupancy"]) <= 0):
                continue
            xyz = tuple(float(row["Cartn_"+a]) for a in "xyz")
            pos = int(row["auth_seq_id"]) if pdb in PD else int(row["label_seq_id"]) + 22
            chains[row["label_asym_id"]].append((pos,xyz))
    return chains


def grid(p):
    return tuple(math.floor(v/5) for v in p)


def interfaces():
    structures = {p:read_atoms(p) for p in {tag[:4] for tag in PAIRS}}
    all_sets = {}
    for tag, (ag,fab) in PAIRS.items():
        chains = structures[tag[:4]]
        bins = defaultdict(list)
        for chain in fab:
            for _,xyz in chains[chain]:
                bins[grid(xyz)].append(xyz)
        sets = {c:set() for c in CUTS}
        for pos,p in chains[ag]:
            cells = itertools.product(*(range(i-1,i+2) for i in grid(p)))
            for cell in cells:
                for q in bins.get(cell,()):
                    d = math.dist(p,q)
                    for c in CUTS:
                        if d <= c:
                            sets[c].add(pos)
        if not sets[4.5]:
            raise ValueError("Chain or coordinate mismatch: "+tag)
        all_sets[tag] = sets
    return all_sets


def paired(a,b,cut):
    if a.keys() != b.keys() or not a:
        raise ValueError("Require identical nonempty ID sets")
    left = {k for k in a if a[k] > cut}
    right = {k for k in b if b[k] > cut}
    return dict(cut_gt=cut,n=len(a),af=len(left),pt=len(right),both=len(left & right),
                af_only=len(left-right),pt_only=len(right-left),neither=len(a)-len(left|right))


def benchmark(folder):
    results, inputs = [], []
    for dataset in ("foldbench_fv","sabdab2_fv"):
        models = []
        for config in ("c04_af3_notpl_nomsa","c09_protenix2_notpl_nomsa"):
            file = folder / (dataset+"__"+config+".tar.gz")
            inputs.append(dict(file=file.name, sha256=sha(file)))
            scores = {}
            with tarfile.open(file, "r|gz", bufsize=1048576) as archive:
                for item in archive:
                    if item.name != dataset+"/"+config+"/summary.csv":
                        continue
                    for row in csv.DictReader(io.StringIO(archive.extractfile(item).read().decode("utf8"))):
                        key = row["id"]
                        score = float(row["dockq_predicted_vs_true"])
                        if key in scores or not key or not 0 <= score <= 1:
                            raise ValueError("Duplicate ID or invalid DockQ")
                        scores[key] = score
                    break
            models.append(scores)
        for threshold in (0.23,0.49,0.80):
            results.append(dict(dataset=dataset, **paired(*models,threshold)))
    save("benchmark.csv",results)
    save("benchmark_sources.csv",inputs)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--archives",type=Path,help="Optional Zenodo 22874923 archive directory")
    args = parser.parse_args()
    OUT.mkdir(exist_ok=True)
    for line in (ROOT/"checksums.txt").read_text().splitlines():
        expected, name = line.split()
        if sha(DATA/name) != expected:
            raise ValueError("Input changed: "+name)
    save("decisions.csv", list(screen().values()))
    sensitivity = []
    for fold, sec, ce, y in itertools.product((1.5,2,3),(1,2,3),(90,95,97),(30,40,60)):
        chosen = passed(fold,sec,ce=ce,min_yield=y)
        sensitivity.append(dict(max_fold=fold,max_sec=sec,min_ce=ce,min_yield=y,
                                count=len(chosen),ids="|".join(chosen)))
    save("sensitivity.csv",sensitivity)
    save("absolute.csv",[dict(max_nM=t, ids="|".join(absolute(t))) for t in (3,4,5,10,20,25)])
    z = interfaces()
    save("footprints.csv",[dict(tag=t,angstrom=c,n=len(s),
                                numbering="PDL1_auth" if t[:4] in PD else "P04626",
                                positions="|".join(map(str,sorted(s))))
                           for t,by_cut in z.items() for c,s in by_cut.items()])
    contrasts = [("1N8Z_T","6OGE_T"),("1S78_P1","6OGE_P"),("1S78_P2","6OGE_P"),
                 ("1S78_P1","1S78_P2"),("6OGE_T","6OGE_P"),("5X8L_Atezo","5JDS_KN035")]
    save("overlap.csv",[dict(first=a,second=b,angstrom=c,shared=len(z[a][c]&z[b][c]),
                             union=len(z[a][c]|z[b][c]),
                             jaccard=round(len(z[a][c]&z[b][c])/len(z[a][c]|z[b][c]),4))
                        for a,b in contrasts for c in CUTS])
    if args.archives:
        benchmark(args.archives)
    print("Review shortlist:",", ".join(passed(2)))
    print("Benchmark:", "recomputed" if args.archives else "stored reference only")


if __name__ == "__main__":
    main()
