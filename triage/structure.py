"""Conditional H3 C-alpha reconstruction. Neither docking nor full-chain folding."""

import hashlib
import re
import tarfile

import numpy as np
from sklearn.ensemble import ExtraTreesRegressor

from legacy import review

from .io import AA, ROOT, checked, read, save

# Use only ungapped 13-residue heavy loops between conserved anchors.
PAT = re.compile(
    rb"(?m)^ATOM +\d+ +C +CA +[.A] +([A-Z]{3}) +\S+ +\d+ +(\d+) +\S+ +([-\d.]+) +([-\d.]+) +([-\d.]+) +([\d.]+) +\S+ +\S+ +\S+ +(\S+) +1 *\r?$"
)
MAP = dict(
    zip(
        b"ALA CYS ASP GLU PHE GLY HIS ILE LYS LEU MET ASN PRO GLN ARG SER THR VAL TRP TYR".split(),
        AA,
    )
)


def frame(p):
    # Basis depends only on flanking framework coordinates. Mask loop before inference.
    q = p - p[1]
    if not np.isfinite(q).all() or np.linalg.norm(q[-1]) < 1e-6:
        raise ValueError("Degenerate anchors")
    x = q[-1] / np.linalg.norm(q[-1])
    z = np.cross(x, q[0])
    if np.linalg.norm(z) < 1e-6:
        raise ValueError("Degenerate anchors")
    z /= np.linalg.norm(z)
    return q[2:-1] @ np.stack([x, np.cross(z, x), z], axis=1)


def rms(a, b):
    return float(np.sqrt(np.mean(np.sum((a - b) ** 2, axis=-1))))


def distant(seq, train):
    return all(sum(x != y for x, y in zip(seq, t, strict=True)) >= 3 for t in train)


def loops(archive):
    with tarfile.open(archive, "r|gz", bufsize=1024 * 1024) as tf:
        for member in tf:
            if not member.name.endswith(".cif") or not member.isfile():
                continue
            name = member.name.split("/")[-1]
            fields = name.removesuffix(".cif").split("_")
            if len(fields) != 4 or fields[2] == "+":
                continue
            heavy = fields[2].encode()
            buf = tf.extractfile(member).read()
            # SAbDab2 split files have the frozen _atom_site field order.
            records = {
                int(i): (MAP.get(a, "-"), (float(x), float(y), float(z)))
                for a, i, x, y, z, occ, c in PAT.findall(buf)
                if c == heavy and float(occ) > 0 and int(i) < 165
            }
            s = "".join(records.get(i, ("-",))[0] for i in range(165))
            m = re.search(r"C([" + AA + "]{13})WG", s[85:135])
            if not m:
                continue
            k = m.start() + 85
            if k - 1 not in records:
                continue
            p = np.array([records[j][1] for j in range(k - 1, k + 15)])
            if np.any(np.linalg.norm(np.diff(p, axis=0), axis=1) > 4.5):
                continue
            yield fields[1][-4:].upper(), name, m[1], frame(p)


def extract(archive, dest):
    rows = list(loops(archive))
    if len(rows) < 50:
        raise ValueError(f"Insufficient loops ({len(rows)})")
    pdb, files, seq, xyz = zip(*rows)
    np.savez_compressed(dest, pdb=pdb, files=files, seq=seq, xyz=xyz)
    return len(rows)


def fit(src, out):
    with np.load(src, allow_pickle=False) as data:
        table = list(
            zip(
                data["pdb"].tolist(),
                data["files"].tolist(),
                data["seq"].tolist(),
                data["xyz"],
            )
        )
    ref = {s for pid, key, s, y in table if pid == "1N8Z"}
    if len(ref) != 1:
        raise ValueError("Unresolved reference")
    wt = ref.pop()
    uniq = {}
    for pid, key, s, y in sorted(table, key=lambda r: r[1]):
        if s not in uniq or pid == "1N8Z":
            uniq[s] = (pid, key, y)

    def hold(s):
        return s == wt or int(hashlib.sha256(s.encode()).hexdigest()[:8], 16) % 5 == 0

    ids = {p for s, (p, _, _) in uniq.items() if hold(s)}
    train = [
        s
        for s, (p, _, _) in uniq.items()
        if not hold(s) and p not in ids and distant(s, [wt])
    ]
    test = [s for s in uniq if hold(s) and distant(s, train)]
    if len(train) < 25 or len(test) < 5:
        raise ValueError("Undersized H3 holdout")

    def x(seqs):
        return np.array([[int(a == b) for a in s for b in AA] for s in seqs])

    y = np.array([uniq[s][2] for s in train])
    model = ExtraTreesRegressor(
        n_estimators=128, min_samples_leaf=2, random_state=37, n_jobs=1
    )
    model.fit(x(train), y.reshape(len(y), -1))
    pred = model.predict(x(test)).reshape(-1, 13, 3)
    errors = []
    for s, yp in zip(test, pred):
        pid, key, yt = uniq[s]
        errors.append(
            dict(
                entry=key,
                ca_rmsd_A=rms(yp, yt),
                mean_shape_A=rms(y.mean(axis=0), yt),
                is_trastuzumab_loop=(s == wt),
                nonphysical_steps=int(
                    (abs(np.linalg.norm(np.diff(yp, axis=0), axis=1) - 3.8) > 0.4).sum()
                ),
            )
        )
    save(out / "h3_holdout.csv", errors)
    save(
        out / "h3_split.csv",
        [
            dict(
                entry=uniq[s][1],
                role="train" if s in train else "test" if s in test else "excluded",
            )
            for s in uniq
        ],
    )
    np.savez_compressed(
        out / "h3_predictions.npz",
        predicted=pred,
        observed=np.array([uniq[s][2] for s in test]),
    )
    return dict(
        eligible=len(table),
        unique=len(uniq),
        train=len(train),
        test=len(test),
        median_A=float(np.median([e["ca_rmsd_A"] for e in errors])),
        baseline_A=float(np.median([e["mean_shape_A"] for e in errors])),
        implausible=sum(e["nonphysical_steps"] > 0 for e in errors),
        wt=next((e for e in errors if e["is_trastuzumab_loop"]), None),
    )


def benchmark(shared, out):
    folder = shared / "zenodo_22874923"
    for row in read(ROOT / "legacy/results/benchmark_sources.csv"):
        checked(folder / row["file"], row["sha256"])
    out.mkdir(parents=True, exist_ok=True)
    review.OUT = out
    review.benchmark(folder)
    if read(out / "benchmark.csv") != read(ROOT / "legacy/results/benchmark.csv"):
        raise ValueError("Paired reference changed")
    return read(out / "benchmark.csv")
