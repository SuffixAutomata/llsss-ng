"""Conditions for reaching the final roster through every saved transition."""
from collections import defaultdict
from pathlib import Path
from math import isclose, sqrt
import csv
import sys

import numpy as np
from data import ROOT
from passage import roads
from moments import combine, independent, leaf
import grid_integral

SAMPLE = np.dtype([("id","<u4"),("pad","<u4"),("at","<u8",(3,3,2))])
assert SAMPLE.itemsize==152
PHASE=0x9e3779b97f4
UNIT=1<<44


def by_path(x,stages,visits):
    """Independent totals by tracing the final tips backwards.

    Tips under the same last 24-row route have identical requirements.
    Sum the products of probabilities, without forming any subtrees.
    """
    last=stages[-1][4]["end"]
    ids,which,multiplicity=np.unique(last,return_index=True,return_counts=True)
    reference=np.searchsorted(ids,last[x["reference"][stages[-1][1]:]!=0])
    collected=[]
    for _,_,_,parents,roads_at_step in reversed(stages):
        j=np.searchsorted(visits["id"],roads_at_step["end"][which])
        assert np.array_equal(visits["id"][j],roads_at_step["end"][which])
        collected.append(visits["at"][j])
        which=parents[which]
    return np.array(collected,dtype=np.int64),multiplicity,reference


def compare(paths,t,k,step,result,ref_prob):
    table,n,ref=paths
    lo,m=table[:,:,t,k,:].transpose(2,0,1)
    p=np.prod(np.minimum(m,step)/step,axis=0)
    certain=np.all(m>=step,axis=0)
    fixed=np.all((PHASE-lo)%step<m,axis=0)
    assert result.certain==n[certain].sum() and result.fixed==n[fixed].sum()
    assert isclose(result.mean,float(p@n),rel_tol=1e-11)
    if len(ref):
        assert len(ref)==1 and isclose(ref_prob,float(p[ref[0]]),rel_tol=1e-11)


def structure(series,index):
    x,stages=roads(series,index)
    visits=np.memmap(ROOT/(series+".samples"),dtype=SAMPLE,mode="r")
    assert np.all(np.diff(visits["id"].astype(np.int64))>0)
    # Keep only edges that actually lead to the final saved band.
    # Final tips on the same 24-row route have identical eligibility
    # at all three test lengths. Pass those tips down as one multiplicity.
    layers=[]
    reference=[]
    for a,b,c,u,r in reversed(stages):
        if not layers:
            assert np.all(x["final"][b:c]==1)
            _,ids,n=np.unique(r["end"],return_index=True,return_counts=True)
        else:
            ids=np.flatnonzero(x["final"][b:c])
            n=np.zeros(len(ids),np.int64)
        def indices(w):
            j=np.searchsorted(visits["id"],w)
            assert np.array_equal(visits["id"][j],w)
            return j
        payments=indices(r["end"][ids])
        ref=np.flatnonzero(x["reference"][b:c])
        if len(ref):
            reference.append(int(indices(r["end"][ref])[0]))
        mapping=defaultdict(list)
        for i,count,j in zip(ids,n,payments,strict=True):
            mapping[int(u[i])].append((int(j),int(i),int(count)))
        assert len(mapping)==np.count_nonzero(x["final"][a:b])
        layers.append(mapping)
        paid=visits["at"][payments]
        assert np.max(paid.sum(axis=-1))<=UNIT
        for b in range(25):
            assert np.array_equal(paid[:,:,:,1]>=UNIT>>b,r["limit"][ids,:,2:5]<=b)
    assert len(reference)==(len(stages) if series=="E20" else 0)
    return layers,visits,reference,len(x)-stages[-1][1],by_path(x,stages,visits)


def study(f,index,writer):
    layers,visits,reference,goal,paths=structure(f,index)
    for t in range(3):
        for k,mode in enumerate(("equal","count","square")):
            print("  ",f,(t+1)*8,mode,file=sys.stderr)
            data=visits["at"][:,t,k].tolist()
            for exponent in range(25):
                step=UNIT>>exponent
                prev={}
                for layer in layers:
                    outcomes={}
                    for i,children in layer.items():
                        edges=[(*data[j],leaf(n) if n else prev[y]) for j,y,n in children]
                        outcomes[i]=combine(edges,step,PHASE)
                    prev=outcomes
                result=independent(list(prev.values()))
                fixed=prob=guaranteed=""
                if reference:
                    prob=1.
                    guaranteed=fixed=1
                    for j in reference:
                        lo,m=data[j]
                        prob*=min(step,m)/step
                        guaranteed*=int(m>=step)
                        fixed*=int((PHASE-lo)%step<m)
                compare(paths,t,k,step,result,prob)
                grid_integral.check(layers,data,step,result)
                writer.writerow([f,(t+1)*8,mode,exponent,step,goal,*result[:5],
                                 sqrt(result.variance),result.chance,guaranteed,fixed,prob])


if __name__=="__main__":
    with (Path(sys.argv[1])/"grid_archive.csv").open("w") as stream:
        w=csv.writer(stream,lineterminator="\n")
        w.writerow("series h policy b step final guaranteed minimum maximum fixed mean sd "
                   "chance ref_guaranteed ref_fixed ref_chance".split())
        for series in ("O21","E20"):
            study(series,Path(sys.argv[2]) if len(sys.argv)>2 else ROOT/"index",w)
