"""Rank saved jobs using only counts on their own disclosed paths."""
from pathlib import Path
import csv
import sys

import numpy as np
from data import ROOT, archive, bounds, cohorts
from ranking import rank

SCALE = 4096
TOTALS = np.dtype([(k, "<i4") for k in "volume rate entropy loss domain lists first last".split()])
VOLUME = np.dtype([(k,"<u4") for k in "id visited stop".split()]
                  + [(k,"<i4") for k in "volume rate entropy first".split()]
                  + [(k,TOTALS) for k in ("at8","at24")])
assert VOLUME.itemsize == 92


def volume(series):
    return np.memmap(ROOT/(series+".volume"), mode="r", dtype=VOLUME)


def signals(x, b, scores, length):
    # Same comparison population for every score. In the zero-length
    # groups measure the job before reading any of its trajectory.
    yield "product", x["product"]
    yield "first", scores["first"]
    yield "volume", scores["volume"]
    yield "rate", scores["rate"]
    yield "entropy", scores["entropy"]
    if not length:
        return
    yield "inverse", b["entropy"][:,length//8-1]
    s = scores["at"+str(length)]
    yield "projected",s["domain"]
    yield "lists_mean",s["lists"]
    yield "first_mean",s["first"]
    yield "volume_mean",s["volume"]
    yield "rate_mean",s["rate"]
    yield "entropy_mean",s["entropy"]
    yield "last",s["last"]
    yield "probability",-s["loss"]
    yield "surprise",s["loss"]
    yield "lift",s["domain"]-s["loss"]
    yield "growth",s["last"]-scores["volume"]+s["loss"]


def analyze(series,writer):
    x, b, v = archive(series),bounds(series),volume(series)
    assert np.array_equal(x["id"],v["id"])
    assert not v["stop"].any()
    assert np.array_equal(np.minimum(b["visited"],24),v["visited"])
    assert np.all(v["volume"]>=0)
    for n in (8,24):
        s = v["at"+str(n)]
        assert np.all(s["entropy"]<=s["domain"]) and np.all(s["entropy"]>=0)
        assert np.all(s["loss"]>=0) and np.all(s["volume"]>=s["loss"])
    offset=0
    for h,rows in cohorts(x):
        i,offset=offset,offset+len(rows)
        if len(rows)<5000 or not ((rows["remaining"]>=64).any() or rows["reference"].any()):
            continue
        block = v[i:offset]
        for group, length, mask in [("all",0,slice(None)),("short",0,block["visited"]<8),
                                    ("path8",8,block["visited"]>=8),("path24",24,block["visited"]>=24)]:
            a = rows[mask]
            ref,yes = a["reference"]>0,a["remaining"]>=64
            if not (ref.any() or yes.any()):
                continue
            ids = np.flatnonzero(ref|yes)
            target,valid=ref[ids],yes[ids]
            families,index,sizes = np.unique(a["a64"][yes],return_inverse=True,return_counts=True)
            weights = 1/sizes[index]
            for name,values in signals(a,b[i:offset][mask],block[mask],length):
                pct,take = rank(values,ids)
                writer.writerow([series,h,group,name,len(a),yes.sum(),len(families),
                                 *[k[valid].sum() for k in take],
                                 *[np.dot(k[valid],weights) for k in take],
                                 pct[target][0] if target.any() else "",
                                 *[k[target][0] if target.any() else "" for k in take]])


if __name__=="__main__":
    with (Path(sys.argv[1])/"motion.csv").open("w") as stream:
        writer = csv.writer(stream,lineterminator="\n")
        writer.writerow("series depth group score n positive families hit1 hit10 hit50 "
                        "hit1_family hit10_family hit50_family ref_rank ref1 ref10 ref50".split())
        for tag in ("E20","O21","O25"):
            analyze(tag,writer)
