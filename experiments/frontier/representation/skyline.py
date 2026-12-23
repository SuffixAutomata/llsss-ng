"""Shortest paths among causally closed shapes for the fixed path sets."""
from pathlib import Path
import sys
import csv
from functools import lru_cache


@lru_cache(None)
def describe(m):
    a = [(m >> (2*i)) & 3 for i in range(8)]
    q = [int(i<5) + a[(i+3)%8] - a[i] for i in range(8)]
    assert min(q)>=0 and sum(q)==5
    choices = []
    for i in range(8):
        s,b=i,m
        for length in range(1,9):
            if a[s]==3:
                break
            b += 1<<(2*s)
            if q[s]:
                choices.append((i,length,b))
                break
            s=(s+3)%8
    run = any(q[i]==q[(i+3)%8]==q[(i+6)%8]==0 for i in range(8))
    return a,q,choices,run


def load(path):
    states = {}
    with path.open() as stream:
        for row in csv.DictReader(stream):
            r={k:int(v) for k,v in row.items()}
            m=r["code"]
            a,q,_,_=describe(m)
            assert m not in states and r["maxq"]==max(q) and r["depth"]==sum(a)
            states[m]=r
    assert len(states)==1334 and states[0]["groups"]==1
    for m,r in states.items():
        a,q,moves,_=describe(m)
        for s,k,b in moves:
            assert states[b]["groups"]>=r["groups"]
            if k==1:
                assert r["one"+str(s)]>=states[b]["groups"]
                if q[s]>1:
                    assert states[b]["groups"]<=r["two"+str(s)]<=r["one"+str(s)]
    return states


def allowed(m,policy):
    a,q,_,triple=describe(m)
    if policy=="chrono":
        return max(a)-min(a)<=1 and a==sorted(a,reverse=True)
    if policy=="period":
        return max(a)-min(a)<=1 and max(q)==1 and not triple
    return max(q)<=int(policy[-1])


def composed(path,states):
    rows={}
    with path.open() as stream:
        for row in csv.DictReader(stream):
            r={k:int(v) for k,v in row.items()}
            m,s,b=r["code"],r["start"],r["after"]
            assert (s,r["length"],b) in describe(m)[2] and (m,s) not in rows
            assert states[m]["groups"]==r["groups"]
            assert states[b]["groups"]<=r["limited"]<=r["possible"]<=1024*r["groups"]
            assert r["possible"]<=r["generated"] and r["limited"]<=r["filtered"]<=r["generated"]
            rows[m,s]=tuple(r[k] for k in ["possible","limited","generated","filtered"])
    assert len(rows)==4540
    return rows


def solve(states,policy,chains=None):
    # Each cost is optimized separately over shared orders. Record
    # other costs for that order to make tradeoffs visible.
    values={}
    keys="decisions labels contacts inverse two".split()
    if chains is not None:
        keys += ["possible","limited","generated","filtered"]
    paths={0:1}
    root=(0,)*len(keys)
    values[0]=[(root,()) for _ in keys]
    for m,r in states.items():
        if m not in values:
            continue
        a,q,moves,_=describe(m)
        for s,k,b in moves:
            if k>1 and not policy.startswith("chain"):
                continue
            if not allowed(b,policy):
                continue
            paths[b]=paths.get(b,0)+paths[m]
            target=states[b]["groups"]
            inverse=r["one"+str(s)] if k==1 else 1024*r["groups"]
            two=r["two"+str(s)] if q[s]>=2 else inverse
            step=1,target,k*target,inverse,two
            if chains is not None:
                step+=chains[m,s] if k>1 else (inverse,two,inverse,two)
            slots=values.setdefault(b,[None]*len(keys))
            for j,(score,history) in enumerate(values[m]):
                total=tuple(x+y for x,y in zip(score,step))
                old=slots[j]
                if old is None or (total[j],total)<(old[0][j],old[0]):
                    slots[j]=total,history+((s+8*a[s],k),)
    for j,(v,path) in enumerate(values[65535]):
        yield [policy,len(values),paths[65535],keys[j],*v," ".join(f"{t}/{k}" for t,k in path)]


def main(dst):
    with (dst/"orders.csv").open("w") as out:
        w=csv.writer(out,lineterminator="\n")
        w.writerow("family population policy shapes paths optimize decisions labels contacts inverse two "
                   "possible limited generated filtered schedule".split())
        for f in ("A","B"):
            for pop in ("all","lag","kept"):
                states=load(dst/(f+"."+pop+".skyline.csv"))
                chains=composed(dst/(f+"."+pop+".chain.csv"),states)
                for pol in ("chrono","period","single1","single2","single3","single4","chain1","chain2","chain4"):
                    for r in solve(states,pol,chains):
                        w.writerow([f,pop,*r])


if __name__=="__main__":
    main(Path(sys.argv[1]))
