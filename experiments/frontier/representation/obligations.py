"""Independent check on the RLE time frames, with no folded coordinates.
Derive single-site implications, contract their directed cycles, and
retest the local relations. Never add a live site or try another pattern.
"""
import csv
from functools import lru_cache
from pathlib import Path
import re
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from ships import read,step,origin


def layers(path):
    rule,initial=read(path)
    k,p=map(int, [v or "1" for v in re.search(r"-(\d*)c(\d+)-",path.name).groups()])
    phases=[initial]
    for _ in range(p):
        phases.append(step(rule,phases[-1]))
    dy=origin(phases[-1])[1]-origin(initial)[1]
    assert abs(dy)==k and {(x,y+dy) for x,y in initial}==phases[-1]
    index={}
    for h,layer in enumerate(phases[:-1]):
        for x,y in sorted(layer):
            index[h,x,y]=len(index)
    edges=[]
    for h,layer in enumerate(phases[:-1]):
        targets={(x+i,y+j) for x,y in layer for i in (-1,0,1) for j in (-1,0,1)}
        assert targets.issuperset(phases[h+1])
        for x,y in targets:
            neighbors=[index[h,x+i,y+j] for i in (-1,0,1) for j in (-1,0,1)
                       if (i or j) and (x+i,y+j) in layer]
            center=index.get((h,x,y),-1)
            nxt=(h+1,x,y) if h<p-1 else (0,x,y-dy)
            edges.append((index.get(nxt,-1),center,*neighbors))
    return rule,edges,len(index)


@lru_cache(None)
def consequences(rule,form,split):
    # Form stores -1 for an absent center or output, otherwise a
    # variable number local to the scope, with possible repetitions.
    n=1+max(form)
    birth,survive=rule.split("/")
    full=(1<<n)-1
    def ok(m):
        def bit(z):
            return int(z>=0 and m&(1<<z)!=0)
        cnt=sum(bit(z) for z in form[2:])
        ans=str(cnt) in (survive if bit(form[1]) else birth)
        return ans==bool(bit(form[0]))
    assert ok(0) and ok(full)
    allowed=[m for m in range(full+1) if ok(m) and (not split or ok(m^full))]
    # Directly intersect compatible local masks under a common pin
    # value. Every instance has both uniform masks as solutions.
    @lru_cache(None)
    def pins(mask,positive):
        pattern=full
        for a in allowed:
            if not positive:
                a^=full
            if mask&a==mask:
                pattern&=a
        return pattern
    arcs=[(i,j) for i in range(n) for j in range(n)
          if i!=j and pins(1<<i,True)>>j&1]
    return arcs,pins


def components(graph):
    # Tarjan SCCs in ordinary coordinates.
    ids={}
    low={}
    group={}
    path=[]
    def visit(i):
        ids[i]=low[i]=len(ids)
        path.append(i)
        for j in graph[i]:
            if j not in ids:
                visit(j)
                low[i]=min(low[i],low[j])
            elif j not in group:
                low[i]=min(low[i],ids[j])
        if low[i]==ids[i]:
            while True:
                j=path.pop()
                group[j]=i
                if i==j:
                    return
    for i in graph:
        if i not in ids:
            visit(i)
    return group


def propagate(pivot,positive,incidence):
    known={pivot}
    todo=[pivot]
    while todo:
        v=todo.pop()
        for names,pins in incidence[v]:
            fixed=sum(1<<i for i,w in enumerate(names) if w in known)
            add=pins(fixed,positive)&~fixed
            while add:
                bit=add&-add
                add-=bit
                w=names[bit.bit_length()-1]
                known.add(w)
                todo.append(w)
    return known


def simplify(rule,scopes,n,split):
    from collections import Counter
    group={i:i for i in range(n)}
    groups=[n]
    binary=0
    pivots=0
    while True:
        graph={i:set() for i in set(group.values())}
        incidence={i:[] for i in graph}
        for scope in scopes:
            local=[group[i] if i>=0 else -1 for i in scope]
            names=list(dict.fromkeys(i for i in local if i>=0))
            if len(names)<=1:
                continue
            form=tuple(names.index(i) if i>=0 else -1 for i in local)
            arcs,pins=consequences(rule,form,split)
            for i,j in arcs:
                graph[names[i]].add(names[j])
            for i in names:
                incidence[i].append((names,pins))
        merged=components(graph)
        left=len(set(merged.values()))
        if left==groups[-1]:
            if not binary:
                binary=left
            # Add unit consequences at a few representative pivots.
            # A failed implication test has no force.
            size=Counter(group.values())
            for i in sorted(graph,key=lambda x:(-size[x],-len(incidence[x]),x)):
                pivots+=1
                pos=propagate(i,True,incidence)
                neg=propagate(i,False,incidence)
                graph[i].update(pos)
                for j in neg:
                    graph[j].add(i)
                if len(pos&neg)>1:
                    break
            merged=components(graph)
            left=len(set(merged.values()))
            if left==groups[-1]:
                break
        group={i:merged[j] for i,j in group.items()}
        groups.append(left)
        if left==1:
            break
    return groups,binary or groups[-1],pivots


def run(path):
    sys.setrecursionlimit(30000)
    with (path/"obligations.csv").open("w") as file:
        writer=csv.writer(file,lineterminator="\n")
        writer.writerow("case test live factors binary pivots remaining classes".split())
        for name in sorted(Path("experiments/frontier/ships").glob("*.rle")):
            rule,edges,n=layers(name)
            for test in ("subset","split"):
                groups,binary,pivots=simplify(rule,edges,n,test=="split")
                writer.writerow([name.stem,test,n,len(edges),binary,pivots,groups[-1]," ".join(map(str,groups))])
                file.flush()


if __name__=="__main__":
    run(Path(sys.argv[1]))
