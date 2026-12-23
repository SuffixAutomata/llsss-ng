"""What can a subship obtained solely by deleting existing live sites look like?

All experiments are implications on supplied, already valid configurations.
A set bit in a Python integer denotes a singleton assumption, so all
singleton propagation experiments run concurrently without sampling.
"""
import csv
import os
import sys
from collections import Counter, deque
from functools import lru_cache
from pathlib import Path
import numpy as np


def bits(value):
    while value:
        b=value & -value
        yield b.bit_length()-1
        value-=b


def strongly(adj):
    # Iterative Kosaraju, with isolated sites kept as components.
    seen=set()
    post=[]
    inv=[[] for _ in adj]
    for i,row in enumerate(adj):
        for j in row:
            inv[j].append(i)
    for i in range(len(adj)):
        if i in seen:
            continue
        todo=[i]
        while todo:
            j=todo.pop()
            if j<0:
                post.append(~j)
            elif j not in seen:
                seen.add(j)
                todo.append(~j)
                todo.extend(adj[j])
    part=[-1]*len(adj)
    sizes=[]
    for i in reversed(post):
        if part[i]!=-1:
            continue
        code=len(sizes)
        sizes.append(0)
        todo=[i]
        while todo:
            j=todo.pop()
            if part[j]<0:
                part[j]=code
                sizes[code]+=1
                todo.extend(inv[j])
    assert sum(sizes)==len(adj)
    closed=[True]*len(sizes)
    for i,row in enumerate(adj):
        if any(part[j]!=part[i] for j in row):
            closed[part[i]]=False
    return sizes,[n for n,c in zip(sizes,closed) if c]


def transpose(values):
    n=len(values)
    nb=(n+7)//8
    buf=b"".join(x.to_bytes(nb,"little") for x in values)
    mat=np.unpackbits(np.frombuffer(buf, np.uint8).reshape(n,nb),axis=1,bitorder="little")[:,:n]
    dest=np.packbits(mat.T,axis=1,bitorder="little")
    return [int.from_bytes(row.tobytes(),"little") for row in dest]


class Dependencies:
    def __init__(self,n):
        self.n=n
        self.rules=[]
        self.active=[[] for _ in range(n)]

    def add(self,positions,head):
        i=len(self.rules)
        self.rules.append((positions,head))
        for v in positions:
            self.active[v].append(i)

    def propagate(self,mask):
        # New conclusions are a union over rules, each requiring an
        # intersection of the sufficient origins of all its premises.
        q=deque(range(len(self.rules)))
        dirty=bytearray([1])*len(self.rules)
        while q:
            i=q.popleft()
            dirty[i]=0
            tail,b=self.rules[i]
            proposed=mask[tail[0]]
            for j in tail[1:]:
                proposed &= mask[j]
            if proposed & ~mask[b]:
                mask[b]|=proposed
                for j in self.active[b]:
                    if not dirty[j]:
                        dirty[j]=1
                        q.append(j)
        return mask

    def solve(self):
        return self.propagate([1<<i for i in range(self.n)])


@lru_cache(None)
def local(births,survival,weights,center,out,split):
    # A zero at any relative site means delete it. Dead sites are fixed
    # throughout. A duplicated mirror neighbor contributes twice.
    n=len(weights)
    full=(1<<n)-1
    def allowed(a):
        count=sum(v for i,v in enumerate(weights) if (a>>i)&1)
        live=center>=0 and (a>>center)&1
        actual=count in (survival if live else births)
        target=out>=0 and (a>>out)&1
        return actual==target
    ok=[a for a in range(full+1) if allowed(a) and (not split or allowed(full^a))]
    assert ok[0]==0 and ok[-1]==full
    def rules(valid):
        # For a mask of assumptions, intersect all locally permitted
        # supersets by the downward subset transform. Remove conclusions
        # already implied by a proper subset of those assumptions.
        fixed=[full]*(1<<n)
        for a in valid:
            fixed[a]=a
        for i in range(n):
            b=1<<i
            for j in range(0,1<<n,2*b):
                for k in range(j,j+b):
                    fixed[k]&=fixed[k+b]
        result=[]
        for a in range(1,full):
            extra=fixed[a] & ~a
            for i in bits(a):
                extra &= ~fixed[a^(1<<i)]
                if not extra:
                    break
            for j in bits(extra):
                result.append((tuple(bits(a)),j))
        return result
    pos=rules(ok)
    return pos, pos if split else rules([full^a for a in ok])


def closure(rows):
    # Equal reflexive rows imply each other. Contract them before
    # computing transitivity, including edges from contraposition.
    codes={m:i for i,m in enumerate(rows)}
    reach=dict(zip(codes,codes))
    for src,i in codes.items():
        premise=1<<i
        inject=reach[src]
        for j,row in reach.items():
            if row & premise:
                reach[j]=row|inject
    return [reach[m] for m in rows]


def implications(ship,split,partition):
    n=max(partition)+1
    yes,no=Dependencies(n),Dependencies(n)
    for raw,weights,center,out in ship.factors():
        names=[partition[i] for i in raw]
        v=sorted(set(names))
        if len(v)==1:
            continue
        ws=[0]*len(v)
        for i,w in zip(names,weights):
            ws[v.index(i)]+=w
        c=v.index(names[center]) if center>=0 else -1
        o=v.index(names[out]) if out>=0 else -1
        pos,neg=local(*ship.rule,tuple(ws),c,o,split)
        for program,rules in [(yes,pos),(no,neg)]:
            for tail,h in rules:
                program.add(tuple(v[x] for x in tail),v[h])
    keep=yes.solve()
    drop=no.solve()
    transpose_drop=transpose(drop)
    row=[len(yes.rules),len(no.rules),sum(x.bit_count() for x in keep),
         sum(x.bit_count() for x in drop)]
    rounds=0
    while True:
        both=closure([x|y for x,y in zip(keep,transpose_drop)])
        if keep==transpose_drop==both:
            break
        rounds+=1
        keep=yes.propagate(both.copy())
        drop=no.propagate(transpose(both))
        transpose_drop=transpose(drop)
    # A bit at (b,a) says keeping a requires keeping b. Mutual
    # implications have exactly equal sets of sufficient assumptions.
    full=(1<<n)-1
    for i,x in enumerate(keep):
        assert x>>i&1
    classes=Counter(keep)
    assert all((x&drop[i]).bit_count()==classes[x] for i,x in enumerate(keep))
    if split:
        assert keep==drop
    sizes=sorted(classes.values(),reverse=True)
    rename={x:i for i,x in enumerate(classes)}
    summary=row+[rounds,sum(x.bit_count() for x in keep),len(classes),max(sizes),
                 sum(x==full for x in keep),sum(x==full for x in drop),
                 min(x.bit_count() for x in drop)]
    return summary,[rename[keep[i]] for i in partition]


class Ship:
    def __init__(self,path,expand=False):
        a,b=path.read_text().splitlines()
        rule,k,p,self.edge,w=a.split()
        self.k,self.p,self.w=int(k),int(p),int(w)
        self.rule=tuple(frozenset(map(int,x[1:])) for x in rule.split("/"))
        self.rows=list(map(int,b.split()))
        if expand and self.edge!="bg":
            shift=self.w-int(self.edge=="odd")
            self.w+=shift
            self.rows=[(r<<shift)|sum(1<<(self.w-1-x-shift) for x in bits(r)) for r in self.rows]
            self.edge="bg"
        self.sites={(t,x):i for i,(t,x) in enumerate(
            (t,x) for t,row in enumerate(self.rows) for x in bits(row))}
        self.n=len(self.sites)

    def at(self,t,x):
        if x<0 and self.edge!="bg":
            x=-x-int(self.edge=="even")
        return self.sites.get((t,x),-1)

    def factors(self):
        # Include every output with any live input, even outside the
        # nominal width, and all outputs in the translated blank rows.
        k,p=self.k,self.p
        for y in range(k-p,len(self.rows)+k+p):
            for x in range(-int(self.edge=="bg"),self.w+1):
                out=self.at(y,x)
                center=self.at(y-k,x)
                count=Counter(self.at(y-k+dy,x+dx)
                              for dy in (-p,0,p) for dx in (-1,0,1) if dx or dy)
                count.pop(-1,None)
                if not count and center<0 and out<0:
                    continue
                ids=sorted(set(count) | ({center,out}-{-1}))
                yield (ids,tuple(count[i] for i in ids),
                       ids.index(center) if center>=0 else -1, ids.index(out) if out>=0 else -1)

    def components(self):
        adj=[[] for _ in self.sites]
        contact=[[] for _ in self.sites]
        for vs,_,_,out in self.factors():
            for i in vs[1:]:
                contact[vs[0]].append(i)
                contact[i].append(vs[0])
            if out>=0:
                v=vs[out]
                assert not adj[v]
                adj[v]=[z for z in vs if z!=v]
                assert adj[v]
        assert all(adj)
        undirected,_=strongly(contact)
        all_sizes,cores=strongly(adj)
        return [len(undirected),len(all_sizes),max(all_sizes),len(cores),sum(cores),
                min(map(len,adj)),sum(map(len,adj))]


def main(out):
    with (out/"support.csv").open("w") as file:
        w=csv.writer(file,lineterminator="\n")
        w.writerow("case chart live components scc largest_scc cores core_sites min_inputs edges test "
                   "keep_rules drop_rules keep_pairs drop_pairs rounds pairs classes largest_class "
                   "required forcing min_forced after_substitution".split())
        for path in sorted((Path(os.environ.get("REPRESENTATION_DIR") or "build/representation")/"ships").glob("*.rows")):
            for expand in ([False] if "bg" in path.stem else [False,True]):
                ship=Ship(path,expand)
                base=[path.stem,ship.edge,ship.n,*ship.components()]
                for split in (False,True):
                    row,part=implications(ship,split,list(range(ship.n)))
                    count=len(set(part))
                    while count>1:
                        _,part=implications(ship,split,part)
                        changed=len(set(part))
                        if count==changed:
                            break
                        count=changed
                    w.writerow([*base,"split" if split else "subset",*row,count])
                    file.flush()


if __name__=="__main__":
    main(Path(sys.argv[1]))
