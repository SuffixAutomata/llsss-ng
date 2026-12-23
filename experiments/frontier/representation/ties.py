"""No random tie break. Interval propagation for repeated selection on antichains."""
from pathlib import Path
import csv
import sys
import numpy as np
from data import ROOT, archive, bounds, cohorts
from lineage import BANDS, links
from transfer import signals


def stage_rank(x, scores, key):
    if key.startswith("max_"):
        ids = x[key.split("_")[1]]
        start = np.r_[0,np.flatnonzero(ids[1:] != ids[:-1])+1]
        size = np.diff(np.r_[start,len(ids)])
        priority = np.maximum.reduceat(scores["path"],start)
    else:
        start = np.arange(len(x))
        size = np.ones(len(x),np.int32)
        priority = scores[key]
    _, label = np.unique(-priority, return_inverse=True)
    return start,size,label


def replay(f, index, results, desc):
    x, b = archive(f), bounds(f)
    cuts = np.r_[np.searchsorted(x["depth"],BANDS[f]),len(x)]
    anc = links(index/(f+".bin"),x)
    assert f in ("E20","O21")   # each cohort is an antichain
    goal = x[cuts[-2]:]
    ref = np.flatnonzero(goal["reference"])
    years = []
    for i, h in enumerate(BANDS[f][:-1]):
        l,r,t = cuts[i:i+3]
        a = x[l:r]
        scores = {k:[] for k in ("path","product","blend")}
        pos = l
        for _, block in cohorts(a):
            q = pos+len(block)
            for k, vals in signals(block,b[pos:q],None):
                if k in scores:
                    scores[k].append(vals)
            pos = q
        parent = anc[r:t]-l
        assert parent.min()>=0 and parent.max()<len(a)
        # The youngest at most 24 rows back always lies beyond
        # the previous band, so whole families fall out together.
        if i:
            assert a["depth"][0] - x[l-1]["depth"] > 24
        years.append((a,{k:np.concatenate(v) for k,v in scores.items()},parent))
        productive = np.flatnonzero(a["final"])
        mass = a["final"][productive].astype(np.int64)
        assert mass.sum()==len(goal)
        desc.writerow([f,h,len(a),len(mass),mass.sum(),mass.max(),int((mass**2).sum()),
                       int(a["final"][a["reference"]!=0].sum())])
    for key in ("product","path","blend","max_a4","max_a8","max_a16","max_a24"):
        print("  ",f,key,file=sys.stderr,flush=True)
        order = []
        for i, (a,scores,parent) in enumerate(years):
            start, size, group = stage_rank(a,scores,key)
            if i:
                old = years[i-1][2]
                assert np.array_equal(np.repeat(old[start],size),old)
            # Each child points directly to its predecessor group.
            group_of = np.repeat(np.arange(len(start),dtype=np.int32),size)
            order.append((start,size,group,group_of[parent]))
        for pct in (1,5,10,20,25,33,50,75,100):
            for mode in ("fixed","refill"):
                if f=="O21" and mode=="refill":
                    continue
                lo = hi = np.ones(cuts[1],bool)
                for i,(start,size,group,child) in enumerate(order):
                    n = len(lo)
                    quota = n*pct//100
                    assert len(hi)==n==size.sum()
                    # Sum all possible groups with >= this score and
                    # all inevitable groups with strictly better scores.
                    low = lo[start]
                    high = hi[start]
                    if mode=="fixed":
                        integral = np.cumsum(np.bincount(group,weights=size))
                        worst = integral[group]
                        best = np.r_[0,integral][group]+size
                    else:
                        worst = np.cumsum(np.bincount(group,weights=size*high))[group]
                        certain = np.cumsum(np.bincount(group,weights=size*low))
                        best = np.r_[0,certain][group]+size
                    low = low & (worst<=quota)
                    high = high & (best<=quota)
                    assert not (low & ~high).any()
                    lo, hi = low[child], high[child]
                active = years[-1][0]["final"]>0
                parent = years[-1][2]
                assert np.array_equal(np.bincount(parent,minlength=len(active)),years[-1][0]["final"])
                nlo = np.count_nonzero(np.bincount(parent[lo]))
                nhi = np.count_nonzero(np.bincount(parent[hi]))
                results.writerow([f,key,pct,mode,len(goal),lo.sum(),hi.sum(),lo[ref].sum(),hi[ref].sum(),
                                  active.sum(),nlo,nhi])


if __name__ == "__main__":
    d = Path(sys.argv[1])
    with ((d/"ties.csv").open("w") as fs, (d/"concentration.csv").open("w") as gs):
        counts, mass = [csv.writer(x,lineterminator="\n") for x in (fs,gs)]
        counts.writerow("series policy percent mode final certain possible ref_certain ref_possible "
                        "parents parents_certain parents_possible".split())
        mass.writerow("series band tips productive final largest sum_squares reference".split())
        for label in ("E20","O21"):
            replay(label,Path(sys.argv[2]) if len(sys.argv)>2 else ROOT/"index",counts,mass)
