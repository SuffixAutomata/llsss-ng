"""Separate prioritizing a breadth job from prioritizing its descendants."""
from pathlib import Path
import csv
import sys

import numpy as np

from data import ROOT, archive, bounds, cohorts
from motion import volume
from transfer import mid, signals
from lineage import ordering, BANDS, links


MODES = "equal_all count_all equal count square blocks steep".split()
ROADS = np.dtype([("id","<u4"),("owner","<u4"),("end","<u4"),("limit","u1",(3,7)),("hint","u1",3)])


def roads(f,index):
    x = archive(f)
    paths = np.memmap(ROOT/(f+".roads"),dtype=ROADS,mode="r")
    assert np.array_equal(x["id"],paths["id"])
    z = np.r_[np.searchsorted(x["depth"],BANDS[f]),len(x)]
    layers = []
    # Check the 24-row route propagation against the independent upward
    # links between recorded tips used by the previous scheduling study.
    nearest = links(index/(f+".bin"),x)
    assert np.all(nearest[:z[1]]==-1)
    for i in range(len(z)-2):
        a,b,c = z[i:i+3]
        rows = paths[b:c]
        assert x["depth"][b]-x["depth"][b-1]>=64
        u = nearest[b:c]-a
        assert u.min()>=0 and u.max()<b-a
        assert np.array_equal(x["id"][a:b][u],rows["owner"])
        limits = rows["limit"]
        assert limits.max()<=25 and np.all(limits[:,1:]>=limits[:,:-1])
        for small,large in ((2,0),(3,1),(5,3),(6,4)):
            assert np.all(limits[:,:,small]<=limits[:,:,large])
        assert np.array_equal(limits[:,0,3:5],limits[:,0,5:7])
        assert np.all(rows["hint"][:,1:]<=rows["hint"][:,:-1])
        layers.append((a,b,c,u.astype(np.int32),rows))
    return x,layers


def sweep(f,x,layers,writer):
    # Mark the requirement of each of the last observed tips by following
    # its *own* routes backwards. Merging at parent level loses information.
    first = layers[-1][1]
    goal = x[first:]
    ref = np.flatnonzero(goal["reference"])
    for j, span in enumerate((8,16,24)):
        # Local counts here weight every final tip once.
        codes = np.zeros((len(goal),len(MODES)),np.uint8)
        hint = np.ones(len(goal),bool)
        ids = np.arange(len(goal))
        for a,b,c,u,r in reversed(layers):
            one = r["limit"][:,j,:]
            active = one[ids]
            codes = np.maximum(codes,active)
            local = r["hint"][:,j]>0
            hint &= local[ids]
            sample = np.flatnonzero(x["reference"][b:c])
            assert not len(ref) or np.array_equal(ids[ref],sample)
            nlinks = len(np.unique(r["end"]))
            count_local,count_hint = int(local.sum()),int(hint.sum())
            for k,name in enumerate(MODES):
                ranks = one[:,k]
                total = np.cumsum(np.bincount(ranks,minlength=26))
                through = np.cumsum(np.bincount(codes[:,k],minlength=26))
                for exponent in range(25):
                    writer.writerow([f,int(x["depth"][a]),span,name,exponent,len(u),nlinks,
                                     count_local,total[exponent],len(goal),count_hint,
                                     through[exponent],ranks[sample[0]] if len(sample) else "",
                                     codes[ref[0],k] if len(ref) else ""])
            ids = u[ids]


def measures(rows,b,v):
    n = v["visited"]
    mask = n>=8
    old = {}
    for key,values in signals(rows,b,None):
        if key in ("product","path"):
            old[key] = values
    old["initial"] = mid(v["volume"])
    for key,field in (("lists","lists"),("period","first"),("volume","volume"),("eight","volume")):
        if key=="lists":
            score = old["product"].copy()
        elif key=="period":
            score = mid(v["first"])
        else:
            score = old["initial"].copy()
        if mask.any():
            value = v["at8" if key=="eight" else "at24"][field][mask]
            score[mask] = mid(value if key=="eight" else value/n[mask])
        old[key] = score
    return old


def selections(f,x,layers,progress,writer):
    past,vol = bounds(f),volume(f)
    stages = []
    for a,b,c,u,r in layers:
        series = {}
        pos = a
        for _,block in cohorts(x[a:b]):
            end = pos+len(block)
            for key,values in measures(block,past[pos:end],vol[pos:end]).items():
                series.setdefault(key,[]).append(values)
            pos = end
        tie = np.random.Generator(np.random.PCG64(20261222+int(x["depth"][a]))).random(b-a)
        assert pos==b
        stages.append(({k:np.concatenate(sets) for k,sets in series.items()},tie))
    goal = x[layers[-1][1]:]
    for policy in ["product","path","initial","lists","period","eight","volume","max_path","max_volume"]:
        models = []
        print("  ",f,policy,file=sys.stderr)
        for (a,b,c,parent,r),(scores,tie) in zip(layers,stages):
            if policy.startswith("max_"):
                key,method = policy[4:],"max_a16"
            else:
                key,method = policy,"path"
            order,cost = ordering(x[a:b],scores[key],scores["product"],tie,method)
            ref = np.flatnonzero(x["reference"][a:b])
            progress.writerow([f,policy,x["depth"][a],b-a,
                               int(cost[ref[0]]) if len(ref) else ""])
            models.append((order,cost,parent))
        # First assume every path after selecting a root remains open.
        # Then restrict the first eight, or three successive blocks of eight.
        for route in ("open","first8","three8"):
            if route=="open":
                masks = [True]*len(layers)
            else:
                j,k = (0,3) if route=="first8" else (2,5)
                masks = [r["limit"][:,j,k]<=10 for a,b,c,u,r in layers]
            for pct in (1,5,10,20,25,50,100):
                fixed = None
                for mode in (("fixed",) if f=="O21" else ("fixed","refill")):
                    active = np.ones(layers[0][1],bool)
                    spent = 0
                    for (order,cost,parent),mask in zip(models,masks):
                        n = len(order)
                        budget = n*pct//100
                        keep = np.zeros(n,bool)
                        if mode=="fixed":
                            keep = active & (cost<=budget)
                        else:
                            # Preserve the original order. A family must fit whole.
                            available = order[active[order]]
                            pick = min(len(available),budget)
                            if 0<pick<len(available) and cost[available[pick]]==cost[available[pick-1]]:
                                pick = np.searchsorted(cost[available],cost[available[pick]])
                            keep[available[:pick]]=True
                        spent += int(keep.sum())
                        assert keep.sum()<=budget
                        active = keep[parent] & mask
                    if fixed is None:
                        fixed = active
                    assert not (fixed & ~active).any()
                    population = np.bincount(parent[active])
                    writer.writerow([f,policy,route,pct,mode,layers[-1][1],spent,len(goal),
                                     active.sum(),np.count_nonzero(population),goal["reference"][active].sum()])


if __name__=="__main__":
    d = Path(sys.argv[1])
    with ((d/"routes.csv").open("w") as fs,(d/"nominate.csv").open("w") as gs,
          (d/"passage.csv").open("w") as hs):
        r,s,t = (csv.writer(x,lineterminator="\n") for x in (fs,gs,hs))
        r.writerow("series band h policy b children routes24 matched selected final through_hint "
                   "through ref_step ref_total".split())
        s.writerow("series policy band tips ref_cost".split())
        t.writerow("series policy route percent mode tips taken final eligible parents reference".split())
        for f in ("O21","E20"):
            x,stages = roads(f,Path(sys.argv[2]) if len(sys.argv)>2 else ROOT/"index")
            sweep(f,x,stages,r)
            selections(f,x,stages,s,t)
