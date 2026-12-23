"""Literal frontiers of the unrolled rule and periodic schedules of decisions."""
import csv
from fractions import Fraction
from itertools import product
from math import gcd
from pathlib import Path
import random
import sys


class Grid:
    """Build the full primal graph including an outer dead halo."""
    def __init__(self, p, k, w, length):
        self.p, self.k, self.w, self.length = p, k, w, length
        self.past = 2*p*w
        self.future = length*p*w
        self.initial = (1 << self.past)-1
        n = self.past + self.future
        self.adj = [0]*n
        for i in range(p):
            for x in range(w+1):
                for t in range(length+2):
                    factor = [self.bit(i, y, z)
                              for y in range(max(0, x-1), min(w, x+2))
                              for z in range(t-2, t+1)]
                    if x < w:
                        factor.append(self.bit((i+k) % p, x, t-int(i+k<p)))
                    mask = sum(factor)
                    for v in factor:
                        j = v.bit_length()-1
                        if j < n:
                            self.adj[j] |= mask ^ v

    def bit(self, i, x, t):
        return 1 << (((t+2)*self.p+i)*self.w+x)

    def count(self, known):
        return sum(bool(mask & ~known) for j, mask in enumerate(self.adj) if known>>j & 1)

    def formula(self, height):
        p, k, w = self.p, self.k, self.w

        def neighbors(a,x):
            return min(a[max(0,x-1):x+2])
        b = [[min(neighbors(height[i],x), height[(i+k)%p][x] + int(i+k<p))
              for x in range(w)] for i in range(p)]
        total=0
        for i, row in enumerate(height):
            u=(i-k)%p
            for x, h in enumerate(row):
                total+=max(2+h-neighbors(b[i],x), h+int(u+k<p)-b[u][x])
        return total

    def flat(self, heights):
        p,k=self.p,self.k
        q=[int(i+k<p)+heights[(i+k)%p]-heights[i] for i in range(p)]
        return self.w*sum(2+max(0,-q[i],q[(i-k)%p]-2) for i in range(p))

    def monotone(self, known):
        a = [[0]*self.w for _ in range(self.p)]
        for t in range(self.length):
            for i in range(self.p):
                for x in range(self.w):
                    if known & self.bit(i,x,t):
                        if a[i][x]!=t:
                            return None
                        a[i][x]+=1
        return a

    def test(self, candidates):
        n=solid=flat=tight=extra=0
        for occupied in candidates:
            known=self.initial | (occupied<<self.past)
            n+=1
            size=self.count(known)
            assert size>=self.past
            extra=max(extra,size-self.past)
            a=self.monotone(known)
            if a is None:
                assert size>self.past
                continue
            solid+=1
            assert size==self.formula(a)
            if all(min(v)==max(v) for v in a):
                flat+=1
                assert size==self.flat([v[0] for v in a])
            else:
                assert size>self.past
            tight+=int(size==self.past)
        return n,solid,flat,tight,extra


def check(dst):
    with (dst/"geometry.csv").open("w") as out:
        w=csv.writer(out, lineterminator="\n")
        w.writerow("p k width layers mode cuts monotone flat optimal max_extra".split())
        for p,k,width,l in [(2,1,4,2),(3,1,3,2),(4,1,4,1),(5,2,3,1)]:
            g=Grid(p,k,width,l)
            w.writerow([p,k,width,l,"all",*g.test(range(1<<g.future))])
        p,k,width,l=8,3,10,3
        g=Grid(p,k,width,l)
        rng=random.Random(3308)
        def masks(n):
            for _ in range(n):
                t=[rng.randrange(l+1) for _ in range(p*width)]
                yield sum(1<<(z*p*width+x) for x,a in enumerate(t) for z in range(a))
        w.writerow([p,k,width,l,"solid",*g.test(masks(10000))])
        w.writerow([p,k,width,l,"arbitrary",*g.test(rng.getrandbits(g.future) for _ in range(10000))])
        def steps():
            for i in range(p):
                for a in range(1<<width):
                    yield ((a+1)<<(i*width))-1
        w.writerow([p,k,width,l,"partial",*g.test(steps())])
        def rows():
            for a in product(range(l+1),repeat=p):
                yield sum(((1<<width)-1)<<(width*(z*p+i)) for i,h in enumerate(a) for z in range(h))
        w.writerow([p,k,width,l,"flat",*g.test(rows())])


def configurations(p,r):
    if p==1:
        yield (r,)
        return
    for h in range(r+1):
        for rest in configurations(p-1,r-h):
            yield (h,)+rest


def edges(q):
    # q is in time order, i.e. the successor is the next index.
    # Send one pending target left through zero or more empty slots.
    p=len(q)
    for start in range(p):
        end=start
        while not q[end%p]:
            end+=1
        a=list(q)
        a[end%p]-=1
        a[start-1]+=1
        yield tuple(a),end-start+1,start


def representative(q):
    return min(q[i:]+q[:i] for i in range(len(q)))


def optimum(graph):
    """Find and independently certify a maximum mean weight cycle.

    Costs are the numbers of rows resolved by each decision. A potential
    places an upper bound on every walk. A tight cycle realizes the bound.
    """
    n=len(graph)
    v=[[0]*n]
    for _ in range(n):
        c=v[-1]
        v.append([max(w+c[j] for j,w,_ in arc) for arc in graph])
    mean=max(min(Fraction(v[-1][i]-v[h][i],n-h) for h in range(n)) for i in range(n))
    a,b=mean.numerator,mean.denominator
    pot=[max(b*row[i]-h*a for h,row in enumerate(v)) for i in range(n)]
    tight=[[] for _ in range(n)]
    for i,arc in enumerate(graph):
        for j,w,start in arc:
            slack=pot[i]-pot[j]-(b*w-a)
            assert slack>=0
            if slack==0:
                tight[i].append((j,w,start))
    # Delete dead ends from the graph of equality edges.
    active=set(range(n))
    while True:
        new={i for i in active if any(j in active for j,_,_ in tight[i])}
        if new==active:
            break
        active=new
    assert active
    i=min(active)
    seen={}
    path=[]
    while i not in seen:
        seen[i]=len(path)
        j,w,start=min(x for x in tight[i] if x[0] in active)
        path.append((i,w,start))
        i=j
    path=path[seen[i]:]
    assert Fraction(sum(w for _,w,_ in path),len(path))==mean
    return mean,path,pot



def rate(p,r,peak,budget):
    if peak==1:
        return Fraction(p if r==1 else p-r)
    if r<=2+budget:
        return Fraction(p)
    groups=(r-1-budget)//2
    window=2*groups+budget
    return p-Fraction(groups*r,window)


def schedules(dst):
    with (dst/"schedules.csv").open("w") as out, (dst/"potentials.csv").open("w") as cert:
        w=csv.writer(out,lineterminator="\n")
        w.writerow("p k peak extra_rows shapes rotations numerator denominator per_period cycle".split())
        proof=csv.writer(cert,lineterminator="\n")
        proof.writerow("p k peak extra_rows q potential".split())
        for p in range(2,10):
            for k in range(1,p):
                if gcd(p,k)!=1:
                    continue
                r=p-k
                all_q=list(configurations(p,r))
                root=tuple(int(j*k%p<r) for j in range(p))
                for peak,budget in [(1,0)]+[(t+2,t) for t in range(max(1,r-1)) if t+2<=r]:
                    Q={q for q in all_q if max(q)<=peak and sum(max(0,e-2) for e in q)<=budget}
                    # Check reachability to and from the actual chronological cut.
                    for sign in (1,-1):
                        found={root}
                        stack=[root]
                        while stack:
                            q=stack.pop()
                            if sign>0:
                                near=(v for v,_,_ in edges(q))
                            else:
                                def reverse():
                                    for j,c in enumerate(q):
                                        if c:
                                            t=list(q)
                                            t[j]-=1
                                            t[(j+1)%p]+=1
                                            yield tuple(t)
                                near=reverse()
                            for v in near:
                                if v in Q and v not in found:
                                    found.add(v)
                                    stack.append(v)
                        assert found==Q
                    reps=sorted(set(map(representative,Q)))
                    assert len(reps)*p==len(Q)
                    index={q:i for i,q in enumerate(reps)}
                    graph=[[(index[representative(v)],cost,start) for v,cost,start in edges(q) if v in Q] for q in reps]
                    m,path,pot=optimum(graph)
                    assert m==rate(p,r,peak,budget)
                    fmt=lambda q:"".join(map(str,q))
                    for q,v in zip(reps,pot):
                        proof.writerow([p,k,peak,budget,fmt(q),v])
                    route=" ".join(f"{fmt(reps[i])}/{start}/{length}" for i,length,start in path)
                    w.writerow([p,k,peak,budget,len(Q),len(reps),m.numerator,m.denominator,str(p/m),route])


if __name__=="__main__":
    destination=Path(sys.argv[1])
    schedules(destination)
    check(destination)
