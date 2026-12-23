"""Replay repeated priority decisions on the prefix union of the saved rosters."""
import csv
import sys
from pathlib import Path
import numpy as np
from data import ROOT, archive, bounds, cohorts
from transfer import signals

BANDS = {"E20": [266,506,826,1106,1370,1514,1682,1874],
         "O21": [218,330], "O25": [28,46,64,82,442]}


def links(index, marks):
    """Nearest strictly earlier recorded tip on the same literal path, or -1."""
    with index.open("rb") as stream:
        def size():
            return int.from_bytes(stream.read(8), "little")
        assert size() == 0x4146475200000001
        stream.read(24)
        levels = np.fromfile(stream, "<u4", size())
        n = size()
        assert n == levels[-1] and levels[0] == 0 and levels[1] == 1
        parent = np.memmap(index, "<u4", "r", stream.tell(), shape=(n,2))[:,0]
    ids = marks["id"].copy()
    assert ids[0] > 0 and np.all(ids[1:] > ids[:-1]) and ids[-1] < n
    nearest = np.full(n, -1, np.int32)
    prev = np.empty(len(ids), np.int32)
    cuts = np.searchsorted(ids, levels)
    for h in range(1, len(levels)-1):
        l, r = levels[h:h+2]
        nearest[l:r] = nearest[parent[l:r]]
        a, b = cuts[h:h+2]
        if b > a:
            assert np.all(marks["depth"][a:b] == h)
            prev[a:b] = nearest[ids[a:b]]
            nearest[ids[a:b]] = np.arange(a, b, dtype=np.int32)
    return prev


def roster(f, index, out):
    a = archive(f)
    prev = links(index / (f+".bin"), a)
    edges = np.append(np.searchsorted(a["depth"], BANDS[f]), len(a))
    nested = np.zeros(len(a), np.int32)
    above = prev.copy()
    for i, h in enumerate(BANDS[f]):
        l, r = edges[i:i+2]
        rows = a[l:r]
        more = above[l:r] >= l
        while more.any():
            j = np.nonzero(more)[0] + l
            nested[j] += 1
            above[j] = prev[above[j]]
            more = above[l:r] >= l
        u = above[l:r]
        valid = u >= (edges[i-1] if i else 0)
        assert (u < l).all()
        parents, sizes = np.unique(u[valid], return_counts=True)
        n0 = int((rows["final"] > 0).sum())
        out.writerow([f,h,rows["depth"][-1],len(rows),rows["copies"].sum(),
                      np.count_nonzero(nested[l:r]),nested[l:r].max(),
                      valid.sum(),len(parents),sizes.max(initial=0),n0,rows["final"].sum(),
                      rows["reference"].sum()])
    return edges, above, prev


def ordering(rows, path, product, tie, policy):
    """Permutation and integer cost of including the whole tie group of a tip."""
    n = len(rows)
    if "_" not in policy:
        score = {"product":product, "path":path, "blend":path+product, "random":tie}[policy]
        order = np.lexsort((tie,-score))
    else:
        strategy, key = policy.split("_")
        group = rows[key]
        # Equal-depth literal siblings are consecutive in the BFS index.
        assert np.all(group[1:] >= group[:-1]) and group[0] > 0
        start = np.r_[0, np.flatnonzero(group[1:] != group[:-1])+1]
        size = np.diff(np.r_[start, n])
        if strategy == "spread":
            # One tip per family before returning for a second.
            order = np.lexsort((tie,-path,group))
            place = np.empty(n, np.int32)
            place[order] = np.arange(n) - np.repeat(start, size)
            order = np.lexsort((tie,-path,place))
        else:
            if strategy == "max":
                score = np.maximum.reduceat(path, start)
            elif strategy == "mean":
                score = np.add.reduceat(path, start) / size
            elif strategy == "large":
                score = size
            else:
                raise ValueError(policy)
            p = np.lexsort((tie[start], -score))
            end = np.empty(len(start), np.int32)
            end[p] = np.cumsum(size[p])
            cost = np.repeat(end, size)
            return np.argsort(cost, kind="stable").astype(np.int32), cost
    cost = np.empty(n, np.int32)
    cost[order] = np.arange(1,n+1)
    return order.astype(np.int32), cost


def follow(values, nested, parent, missing):
    # A child is available via *any* selected literal prefix. Smaller
    # values mean earlier availability. No credit for a skipped band.
    for child, older in nested:
        values[child] = np.minimum(values[child], values[older])
    y = values[parent]
    y[parent < 0] = missing
    return y


def cascade(f, index, counts, limits, outcomes):
    rows, paths = archive(f), bounds(f)
    edges, above, prev = roster(f, index, counts)
    nstage = len(edges)-2
    cap = len(rows) - (edges[-1]-edges[-2])
    goal = rows[edges[-2]:]
    assert np.all(goal["final"] == 1)
    stages = []
    for i in range(nstage):
        l, r, z = edges[i:i+3]
        x = rows[l:r]
        u = above[r:z].astype(np.int64) - l
        nested = []
        # Child indices increase with depth. Propagate from the shallowest.
        off = 0
        path, product = np.empty(len(x),float), np.empty(len(x),float)
        for h, block in cohorts(x):
            j = off + len(block)
            k = np.flatnonzero(prev[l+off:l+j] >= l) + off
            if len(k):
                assert (prev[l+k] < l+off).all()
                nested.append((k, prev[l+k]-l))
            scores = dict(signals(block,paths[l+off:l+j],None))
            path[off:j] = scores["path"]
            product[off:j] = scores["product"]
            off = j
        assert off == len(x)
        tie = np.random.Generator(np.random.PCG64(20261222+BANDS[f][i])).random(len(x))
        stages.append((x,path,product,tie,nested,u))
    use = ["random", "product", "path", "blend"]
    # At 28 there is just one common ancestor 16 or 24 rows back.
    for age in ([4,8] if f == "O25" else [4,8,16,24]):
        use += [s+"_a"+str(age) for s in ("spread","max","mean","large")]
    budgets = (1,5,10,20,25,33,50,67,75,90,95,99,100)
    for policy in use:
        print("  ",f,policy,file=sys.stderr,flush=True)
        # A fixed fraction is relative to the complete original roster,
        # even when an earlier selection would have left spare capacity.
        # Propagate the minimum such fraction required to reach a tip.
        minfrac = np.zeros(edges[1])
        fixed_spent = np.zeros(len(budgets), np.int64)
        groups = []
        for i,(x,path,product,tie,nested,u) in enumerate(stages):
            order, cost = ordering(x,path,product,tie,policy)
            groups.append((order,cost))
            full = cost / len(x)
            risk = np.maximum(full, minfrac)
            ref = np.flatnonzero(x["reference"])
            fixed_spent += np.searchsorted(np.sort(risk), np.array(budgets)/100, "right")
            minfrac = follow(risk.copy(), nested, u, 2.)
            k = (len(minfrac)-1)//2
            limits.writerow([f,policy,BANDS[f][i],len(x),len(u),int((minfrac<=1).sum()),
                             float(minfrac.min()),float(np.partition(minfrac,k)[k]),
                             full[ref[0]] if len(ref) else "",risk[ref[0]] if len(ref) else ""])
        for j,pct in enumerate(budgets):
            fixed = minfrac <= pct/100
            outcomes.writerow([f,policy,pct,"fixed",cap,fixed_spent[j],len(goal),fixed.sum(),
                               int(goal["reference"][fixed].sum())])
            if nstage == 1:
                continue
            # Refill from the eligible part of the original order. Stop
            # before splitting a family that won't fit the residual quota.
            unavailable = np.zeros(edges[1],bool)
            spent = 0
            for (x,_,_,_,nested,u),(order,cost) in zip(stages,groups):
                k = len(x)*pct//100
                pick = order if not unavailable.any() else order[~unavailable[order]]
                reject = np.ones(len(x),bool)
                if k >= len(pick):
                    reject[pick] = False
                elif k:
                    if cost[pick[k-1]] == cost[pick[k]]:
                        reject[pick[cost[pick] < cost[pick[k]]]] = False
                    else:
                        reject[pick[:k]] = False
                used = len(x)-int(reject.sum())
                assert used <= k and not np.any(unavailable & ~reject)
                spent += used
                unavailable = follow(reject, nested, u, True)
            assert not np.any(unavailable & fixed) and spent >= fixed_spent[j]
            outcomes.writerow([f,policy,pct,"refill",cap,spent,len(goal),(~unavailable).sum(),
                               int(goal["reference"][~unavailable].sum())])


if __name__ == "__main__":
    d = Path(sys.argv[1])
    with ((d/"lineage.csv").open("w") as fs, (d/"priority.csv").open("w") as gs,
          (d/"cascade.csv").open("w") as hs):
        counts, limits, outcomes = [csv.writer(x,lineterminator="\n") for x in (fs,gs,hs)]
        counts.writerow("series band end tips records nested max_nested linked parents largest "
                        "final_parents final_links reference".split())
        limits.writerow("series policy band tips next reachable min_frac half_frac ref_local ref_through".split())
        outcomes.writerow("series policy percent mode tips taken final eligible reference".split())
        for label in BANDS:
            cascade(label, Path(sys.argv[2]) if len(sys.argv)>2 else ROOT/"index", counts, limits, outcomes)
