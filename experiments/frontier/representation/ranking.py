"""Quantile ranks and a deliberately incomplete family representation.

Compare only same-depth archived tips. Scores never read the later
archive label. Positive labels are descendants in the saved trees.
"""
from data import archive, cohorts, histories, TAGS, arrays
from pathlib import Path
import csv
import sys
import numpy as np


def marks(rows, hist=None):
    yield "log_product", np.log2(rows["product"].astype(float))
    yield "sum_lists", rows["sizes"].sum(axis=1)
    yield "nonsingleton", (rows["sizes"] > 1).sum(axis=1)
    for k in ("live", "extent", "occupied", "changes", "outside"):
        yield "low_"+k, -rows[k].astype(np.int32)
    yield "bound", rows["bound"]
    for k in ("a4", "a8", "a16", "a24", "a64"):
        ids = rows[k].copy()
        ns = np.diff(np.r_[0, np.flatnonzero(np.diff(ids))+1, len(rows)])
        yield "siblings_"+k, np.repeat(ns, ns)
    if hist is None:
        return
    yield "cycles", rows["cycles"]
    for side, lengths in [("past", [8, 16, 32, 64]), ("future", [8, 16, 24, 39])]:
        for i, length in enumerate(lengths):
            x = hist[side][:, i]
            denom = x["n"].astype(float)
            for k in ["population", "changes", "extent", "uncertainty", "projected"]:
                if side == "past" and k == "projected":
                    continue
                sign = 1 if k in ("uncertainty", "projected") else -1
                # No recorded bound gives no positive evidence. Rank it last.
                val = np.full(len(x), -10000.)
                np.divide(x[k], denom, where=denom>0, out=val)
                if sign == -1:
                    val[denom>0] *= -1
                yield f"{side}{length}_{k}", val


def rank(scores, indices, cuts=(.01, .1, .5)):
    # Midrank in [0,1], best direction is always up. At a tied cutoff
    # use expected retention with uniform choice within the tie.
    order = np.sort(scores)
    lo = np.searchsorted(order, scores[indices])
    hi = np.searchsorted(order, scores[indices], side="right")
    n = len(scores)
    pct = (lo + hi) / (2*n)
    chance = [np.clip((hi - (1-c)*n)/(hi-lo), 0, 1) for c in cuts]
    return pct, chance


def summary(writer, series, h, label, scores, positive, late, ref):
    indices = np.flatnonzero(positive | (late>0) | ref)
    z = positive[indices]
    weights = late[indices]
    y = ref[indices]
    pct, chance = rank(scores, indices)
    mean = lambda x: x.mean() if len(x) else ""
    weighted = lambda x: np.average(x, weights=weights) if weights.sum() else ""
    writer.writerow([series, h, label, len(scores), int(z.sum()), int((weights>0).sum()), int(weights.sum()),
                     mean(pct[z]), weighted(pct), mean(pct[y]), *[v[z].sum() for v in chance],
                     *[weighted(v) for v in chance], *[mean(v[y]) for v in chance]])


def beam(writer, series, h, x, scores, positive, late, ref):
    # Rows at a common depth are in lexical order. Choose a single
    # representative in each class sharing a common ancestor.
    for k in ("a4", "a8", "a16", "a24", "a64"):
        starts = np.r_[0, np.flatnonzero(np.diff(x[k]))+1]
        sizes = np.diff(np.r_[starts, len(x)])
        for label, val in scores.items():
            best = np.maximum.reduceat(val, starts)
            win = val == np.repeat(best, sizes)
            weight = win / np.repeat(np.add.reduceat(win.astype(int), starts), sizes)
            writer.writerow([series,h,k,len(x),len(starts),label,int(positive.sum()),int(late.sum()),
                             float(weight[positive].sum()),float(np.sum(late*weight)),
                             float(weight[ref].sum()) if ref.any() else ""])


def analyze(out):
    with (out/"rank.csv").open("w") as rs, (out/"beam.csv").open("w") as bs:
        r = csv.writer(rs, lineterminator="\n")
        b = csv.writer(bs, lineterminator="\n")
        r.writerow("series depth score roots positive final_ancestors final_tips rank_positive rank_final rank_ship "
                   "positive1 positive10 positive50 final1 final10 final50 ship1 ship10 ship50".split())
        b.writerow("series depth ancestor roots classes score positive final_tips "
                   "selected_positive selected_final ship_probability".split())
        for f in ("E20", "O25", "O21"):
            data = archive(f)
            hist = histories() if f == "E20" else None
            cursor = 0
            for h, x in cohorts(data):
                a = hist[cursor:cursor+len(x)] if hist is not None else None
                cursor += len(x)
                if len(x)<5000:
                    continue
                positive = x["remaining"]>=64
                late = x["final"].copy()
                late[~positive] = 0
                ref = x["reference"]!=0
                if not (positive.any() or ref.any()):
                    continue
                print(f, h, len(x), "recorded +64", int(positive.sum()), flush=True)
                keep = {"uniform": np.zeros(len(x), np.uint8)}
                for name, scores in marks(x, a):
                    summary(r, f, h, name, scores, positive, late, ref)
                    if name in ("log_product", "low_live", "cycles", "low_extent", "past64_uncertainty",
                                "past64_extent", "future39_projected", "future39_extent"):
                        keep[name] = scores
                beam(b, f, h, x, keep, positive, late, ref)
            if hist is not None:
                assert cursor == len(hist)
    with (out/"scores.csv").open("w") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow("family name n confirmed caps choices rate_per_million q01 q10 q50 q90 q99 "
                        "reference_rank reference_value".split())
        for f in TAGS:
            t, a, ref = arrays(f)
            live = t["kept"] > t["cap"]
            for name, scores in (("cycles",a["cycles"]), ("product",a["product"]),
                                 ("sizes",a["sizes"].sum(axis=1)), ("nontrivial",5-a["fixed"])):
                pct, _ = rank(scores, np.flatnonzero(ref))
                for tag,z in [("all",np.ones(len(t),bool)), ("live", live), ("singleton", scores==1)]:
                    if z.sum()==0:
                        continue
                    work = int(t["cost"][z].sum())
                    qty = int(live[z].sum())
                    writer.writerow([f, name+"_"+tag, z.sum(), qty, int(t["cap"][z].sum()), work,
                                     qty*1e6/work, *np.quantile(scores[z],[.01,.1,.5,.9,.99]),
                                     pct[0] if len(pct) else "", scores[ref][0] if len(pct) else ""])


if __name__ == "__main__":
    analyze(Path(sys.argv[1]))
