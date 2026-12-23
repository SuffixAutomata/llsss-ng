"""How much of the later archive falls into a small, early work list?

Each row in transfer.csv is a single comparison at a fixed depth within
one series. Columns ending in _family give equal weight to each ancestor
with at least one later tip. No label participates in scoring.
"""
import sys
import csv
from pathlib import Path
import numpy as np
from data import archive, bounds, cohorts, histories
from ranking import rank


def mid(x):
    _, i, n = np.unique(x, return_inverse=True, return_counts=True)
    return ((np.cumsum(n) - .5*n)/len(x))[i]


def signals(x, b, old):
    n = np.minimum(b["visited"], 24)
    has = n >= 8
    logn = b["entropy"][:, 2]/np.maximum(1, n)
    product = mid(x["product"])
    # Compute the rank of the path evidence among those with a path.
    # If missing, use only the contemporaneous product rank.
    inv = product.copy()
    if np.any(has):
        inv[has] = mid(logn[has])
    yield "product", product
    yield "path", inv
    yield "blend", (product + inv) / 2
    yield "has_path", has.astype(np.uint8)
    if old is not None:
        past = old["past"][:, 3]
        prev = mid(past["uncertainty"] / np.maximum(1, past["n"]))
        yield "past", prev
        yield "past_blend", (product + inv + prev) / 3


def transfer(f, writer):
    a, b = archive(f), bounds(f)
    old = histories() if f == "E20" else None
    assert len(a) == len(b) and np.all(b["visited"] == b["attempted"])
    assert np.array_equal(b["visited"], np.maximum(1, a["bound"]) - 1)
    if old is not None:
        for k, s in [("entropy","uncertainty"),("population","population"),
                     ("extent","extent"),("changes","changes")]:
            assert np.array_equal(old["future"][s], b[k])
        assert np.array_equal(old["visited"], b["visited"])
    j = 0
    for h, rows in cohorts(a):
        i, j = j, j+len(rows)
        if len(rows) < 5000 or not ((rows["remaining"] >= 64).any() or rows["reference"].any()):
            continue
        v = b["visited"][i:j]
        for group, z in [("all", slice(None)), ("short", v < 8), ("path8", v >= 8), ("path24", v >= 24)]:
            x = rows[z]
            yes, ref = x["remaining"] >= 64, x["reference"] != 0
            if not (yes.any() or ref.any()):
                continue
            hits = np.flatnonzero(yes | ref)
            y = yes[hits]
            target = ref[hits]
            families, fam, counts = np.unique(x["a64"][yes], return_inverse=True, return_counts=True)
            weight = 1 / counts[fam]
            for label, s in signals(x, b[i:j][z], None if old is None else old[i:j][z]):
                pct, take = rank(s, hits)
                writer.writerow([f,h,group,label,len(x),yes.sum(),len(families),
                                 *[k[y].sum() for k in take],*[np.dot(k[y],weight) for k in take],
                                 pct[target][0] if target.any() else "",
                                 *[k[target][0] if target.any() else "" for k in take]])


if __name__ == "__main__":
    with (Path(sys.argv[1])/"transfer.csv").open("w") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow("series depth group score n positive families hit1 hit10 hit50 "
                        "hit1_family hit10_family hit50_family ref_rank ref1 ref10 ref50".split())
        for family in ("E20", "O21", "O25"):
            transfer(family, writer)
