"""Independent numerical measurement on the retained 24-row path sets.

Fold identical neighborhoods, split connected components, then form
the smaller weighted Gram matrix per component. The output gives
floating estimates for local cuts. No approximate word is extended.
"""
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
import csv
import math
from multiprocessing import get_context
import os
from pathlib import Path
import sys

import numpy as np
from data import TRIAL, TAGS
from bottleneck import best


@lru_cache(None)
def trials(f):
    a = np.memmap(f"build/wave/check-{TAGS[f]}.trials",mode="r",dtype=TRIAL)
    return a["path"][a["kept"]!=0].copy()


def split(y, kind, cut):
    if kind == "time":
        return y[:,:cut], y[:,cut:]
    if kind in ("space","overlap"):
        return y & ((1 << (cut + 2*(kind=="overlap")))-1), y >> cut
    where = [[x] for x in (3,11,19,20,21,22,23)] if kind=="basis" else [
        [x,x+8,x+16] for x in (5,3,6,4,7)]
    def part(flag):
        return y[:,[k for j,group in enumerate(where) if bool(cut & (1<<j))==flag for k in group]]
    return part(True),part(False)


def codes(x):
    key = np.ascontiguousarray(x).view(np.dtype((np.void,x.itemsize*x.shape[1]))).reshape(-1)
    return np.unique(key,return_inverse=True)[1].tolist()


def collapse(a,b):
    support = [[] for _ in range(1+max(a))]
    for i,j in zip(a,b):
        support[i].append(j)
    ids = {}
    groups = []
    weights = []
    for neighbors in support:
        s = tuple(sorted(neighbors))
        z = ids.setdefault(s,len(ids))
        if z==len(weights):
            weights.append(0)
        weights[z]+=1
        groups.append(z)
    return weights,[groups[i] for i in a]


def graph(y, kind, cut):
    a,b = map(codes,split(y,kind,cut))
    wx,l = collapse(a,b)
    wy,r = collapse(b,a)
    edges = set(zip(l,r))
    assert sum(wx[i]*wy[j] for i,j in edges)==len(y)
    xs = [[] for _ in wx]
    ys = [[] for _ in wy]
    for i,j in sorted(edges):
        xs[i].append(j)
        ys[j].append(i)
    return (wx,xs),(wy,ys)


def components(xs,ys):
    seen_x = set()
    seen_y = set()
    for i in range(len(xs)):
        if i in seen_x:
            continue
        a,b = [i],[]
        seen_x.add(i)
        for x in a:
            for y in xs[x]:
                if y in seen_y:
                    continue
                seen_y.add(y)
                b.append(y)
                for z in ys[y]:
                    if z not in seen_x:
                        seen_x.add(z)
                        a.append(z)
        yield a,b
    assert len(seen_y)==len(ys)


def measure(a,b,x,y):
    wx,_ = x
    wy,ys = y
    if len(a)==1:
        return [float(wx[a[0]] * sum(wy[j] for j in b))]
    gram = np.zeros((len(a),len(a)),np.float64,order="F")
    ids = {i:k for k,i in enumerate(a)}
    for j in b:
        p = [ids[i] for i in ys[j]]
        if len(p)<=3:
            for u in p:
                for v in p:
                    gram[u,v]+=wy[j]
        else:
            gram[np.ix_(p,p)]+=wy[j]
    scale = np.sqrt([wx[i] for i in a])
    gram *= scale[:,None]
    gram *= scale[None,:]
    eig = np.linalg.eigvalsh(gram)
    assert eig[0] > -1e-6 and abs(float(eig.sum()-np.trace(gram)))<1e-5
    return np.maximum(0,eig).tolist()


def one(job):
    f,kind,cut,types_x,types_y,links = job
    y = trials(f)
    left,right = graph(y,kind,cut)
    assert len(left[0])==types_x and len(right[0])==types_y and sum(map(len,left[1]))==links
    eig = []
    count,largest = 0,0
    for a,b in components(left[1],right[1]):
        count+=1
        largest=max(largest,min(len(a),len(b)))
        if len(a)<=len(b):
            eig.extend(measure(a,b,left,right))
        else:
            eig.extend(measure(b,a,right,left))
    c = np.cumsum(np.asarray(sorted(eig,reverse=True)))
    assert abs(float(c[-1])-len(y))<1e-5
    mass = [int(np.rint(1e6*c[min(len(c),k)-1]/len(y))) for k in (1,16,128,1024)]
    out=[]
    for pct in (1,10,50):
        target=len(y) - len(y)*pct//100
        low=1+int(np.searchsorted(c,target-1e-5))
        high=1+int(np.searchsorted(c,target+1e-5))
        assert 1<=low<=high<=len(c)
        out.append([f,kind,cut,len(y),count,largest,*mass,pct,low,high])
    return out


def main(d):
    jobs = []
    for f in ("A","B"):
        with (d/f"{f}.kept.blocks.csv").open() as fp:
            jobs.extend((f,r["kind"],int(r["cut"]),int(r["row_types"]),int(r["col_types"]),int(r["links"]))
                        for r in csv.DictReader(fp) if r["drop"]==r["add"]=="0")
    assert len(jobs)==234
    workers=min(8,int(os.environ.get("OMP_NUM_THREADS","1")))
    body = []
    with ProcessPoolExecutor(workers,mp_context=get_context("spawn")) as pool:
        for i,rows in enumerate(pool.map(one,jobs),1):
            body.extend(rows)
            if not i%30 or i==len(jobs):
                print("  measured",i,"of",len(jobs),"spectra",file=sys.stderr,flush=True)
    with (d/"spectrum.csv").open("w") as fp:
        out=csv.writer(fp,lineterminator="\n")
        out.writerow("family kind cut n components largest ppm1 ppm16 ppm128 ppm1024 drop low high".split())
        out.writerows(body)
    with (d/"spectrum_orders.csv").open("w") as fp:
        out=csv.writer(fp,lineterminator="\n")
        out.writerow("family kind drop orders low order_low high order_high".split())
        for f in ("A","B"):
            for kind,dim in (("word",5),("basis",7)):
                for pct in (1,10,50):
                    r=[x for x in body if x[0]==f and x[1]==kind and x[-3]==pct]
                    out.writerow([f,kind,pct,math.factorial(dim),
                                  *best(dim,{x[2]:x[-2] for x in r}),*best(dim,{x[2]:x[-1] for x in r})])


if __name__=="__main__":
    main(Path(sys.argv[1]))
