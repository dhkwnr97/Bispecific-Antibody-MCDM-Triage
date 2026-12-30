"""Read only the calibrated Steinmetz supplement. Export row data locally."""

import argparse
from collections import Counter
from io import BytesIO
from pathlib import Path
from statistics import median
from zipfile import ZipFile

from .io import checked, dump, output_path, save
from .panel import require

DIGEST = "7e3fc46df5d8ca218d961247e9f78f61fa1ebae591f408a6b57e98ea581b9919"
# Manual labels for distinct glyph bitmaps in first-encounter order. Each table
# has its own resolution. Changing the scan invalidates the entire dictionary.
LABELS = (
    "12882.41.72873615466093095340759npna432671400.0589np29327751549816863na",
    "2.457983na16.13405na260nmnp-a7ma-9",
)


def groups(mask):
    """Half-open intervals of consecutive ink pixels."""
    import numpy as np

    b = np.nonzero(mask)[0]
    return [
        (int(a[0]), int(a[-1]) + 1)
        for a in np.split(b, np.where(np.diff(b) > 1)[0] + 1)
        if len(a)
    ]


def chars(cell):
    import numpy as np

    ink = cell < 119
    for left, right in groups(ink.any(axis=0)):
        rows = np.nonzero(ink[:, left:right].any(axis=1))[0]
        yield cell[rows[0] : rows[-1] + 1, left:right]


def grid(archive, page):
    import numpy as np
    from PIL import Image

    with Image.open(BytesIO(archive.read(f"word/media/image{page}.tmp"))) as image:
        green = np.asarray(image.convert("RGB"))[:, :, 1]
    x = groups((green[155:1090] < 50).sum(0) > 900)
    y = groups((green[:, x[0][0] : x[-1][-1]] < 50).mean(1) > 0.85)
    # Skip the window border and, on the first image of each table, its header.
    y = y[2 if page in (1, 4) else 1 :]
    require(
        len(x) == (15 if page == 4 else 12)
        and len(y) - 1 == (47, 50, 48, 15)[page - 1],
        "Unexpected grid",
    )
    for a, b in zip(y, y[1:]):
        yield [
            list(chars(green[a[1] + 1 : b[0] - 1, left[1] + 1 : right[0] - 1]))
            for left, right in zip(x, x[1:])
        ]


def decode(archive, table):
    labels = LABELS[table - 1]
    seen = {}

    def lookup(bitmap):
        index = seen.setdefault((bitmap.shape, bitmap.tobytes()), len(seen))
        require(index < len(labels), "Unrecognized glyph")
        return labels[index]

    for page in [1, 2, 3] if table == 1 else [4]:
        for row, cells in enumerate(grid(archive, page), 1):
            fields = [
                "".join(map(lookup, cell)) for cell in cells[2 if table == 1 else 7 :]
            ]
            record = dict(image=page, row=row)
            if table == 1:
                record["format"] = {7: "Ig", 8: "Fab"}[len(cells[0])]
                record["first"] = {7: "IL4", 5: "IL13"}[cells[1][2].shape[1]]
                keys = "type l1 l2 l3 l4 yield_mg_L aggregate il4 il13"
            else:
                # Table 2 uses positional KDs. Keep the printed order.
                block, offset = divmod(row - 1, 5)
                pair = [("IL1b", "TNFa"), ("EGFR", "IGF1R(2)"), ("HER2", "IGF1R(1)")][
                    block
                ]
                record["order"] = "/".join(
                    pair[::-1] if offset == 1 or (offset == 4 and block != 1) else pair
                )
                record["format"] = [
                    "CODV-Ig",
                    "CODV-Ig",
                    "CODV-Fab",
                    "DVD-Ig",
                    "CODV-Ig",
                ][offset]
                keys = "yield_mg_L aggregate kd1 kd2 il4_ic50 il13_ic50 tnf_ic50"
            record.update(zip(keys.split(), fields, strict=True))
            yield record
    require(len(seen) == len(labels), "Missing glyphs")


def summarize(first, second):
    pairs = [r for r in first if min(float(r["il4"]), float(r["il13"])) > 0]
    produced = [r for r in first if r["yield_mg_L"] != "np"]
    high = [r for r in produced if float(r["yield_mg_L"]) >= 40]
    # Main Table 1 Ig rows with all-glycine linkers. Never merge on numbers.
    conflicts = []
    absent = []
    for name, order, signature in [
        ("T1-03", "IL4", "1 7 5 1 2"),
        ("T1-04", "IL13", "2 1 2 0 0"),
        ("T1-05", "IL4", "3 1 2 2 4"),
    ]:
        matches = [
            r
            for r in first
            if r["first"] == order
            and [r[k] for k in ("type", "l1", "l2", "l3", "l4")] == signature.split()
        ]
        if not matches:
            absent.append(name)
        elif all(r["format"] != "Ig" for r in matches):
            conflicts.append(name)
    t1 = dict(
        rows=len(first),
        page_rows=[sum(r["image"] == i for r in first) for i in range(1, 4)],
        formats=Counter(r["format"] for r in first),
        not_produced=len(first) - len(produced),
        joint_zero_kd=sum(r["il4"] == r["il13"] == "0.0" for r in first),
        positive_pairs=len(pairs),
        positive_aggregate_with_yield_and_pair=sum(
            r["yield_mg_L"] != "np" and float(r["aggregate"] or 0) > 0 for r in pairs
        ),
        zero_aggregate=sum(r["aggregate"] == "0.0" for r in first),
        blank_aggregate=sum(not r["aggregate"] for r in first),
        median_yield_mg_L=median(float(r["yield_mg_L"]) for r in produced),
        median_pM={k: median(float(r[k]) for r in pairs) for k in ("il4", "il13")},
        high_yield=len(high),
        high_yield_low_aggregate=sum(0 < float(r["aggregate"] or 0) <= 2 for r in high),
        high_yield_unresolved=sum(not float(r["aggregate"] or 0) for r in high),
        format_conflicts=conflicts,
        absent=absent,
    )
    both = [
        r
        for r in second
        if all(
            r[k] not in ("nm", "na", "-") and float(r[k]) > 0 for k in ("kd1", "kd2")
        )
    ]
    return dict(
        source_sha256=DIGEST,
        table1=t1,
        table2=dict(
            rows=len(second),
            positive_pairs=len(both),
            with_pair_and_tnf_ic50=sum(r["tnf_ic50"].isdigit() for r in both),
            not_produced=sum(r["yield_mg_L"] == "np" for r in second),
        ),
    )


def extract(docx, out):
    out = output_path(out, docx.parent)
    with ZipFile(checked(docx, DIGEST)) as archive:
        a, b = [list(decode(archive, n)) for n in (1, 2)]
    result = summarize(a, b)
    save(out / "table1.csv", a)
    save(out / "table2.csv", b)
    dump(out / "codv.json", result)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("docx", type=Path)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    extract(args.docx, args.out)
