"""Price a paused probe and a discarded probe separately.

At each power of two, learn a tiny stop table from the other family.
The outcome is read only as a training target and in final accounting.
This is an offline policy comparison. No unobserved continuations are
assigned labels.
"""
import csv
import sys
from pathlib import Path
import numpy as np
from data import TAGS, arrays, stops

CHECKS = [1<<i for i in range(4,13)]


def levels(f):
    t, a, ref = arrays(f)
    s = stops(f)
    assert np.all(s["spent"] <= 4096)
    for n in reversed(CHECKS):
        x = s[s["spent"]==n]
        i = x["trial"]
        assert np.array_equal(i, np.flatnonzero(t["cost"]>n))
        assert np.all(x["depth"] < 40) and np.all(x["bound"] <= x["depth"]+1)
        assert np.all(x["open"] >= x["rest"]) and np.all(x["frames"] <= n+1)
        # Quotient by known progress and pending alternatives. All
        # counts below are available before trying the (n+1)st choice.
        depth = x["depth"]//5
        pending = np.searchsorted([1,3,6,10,16,24,36], x["open"])
        peak = np.searchsorted([11,19,27,35], x["peak"])
        volume = np.searchsorted([5,31,255], a["product"][i])
        physical = np.searchsorted([2.5,3.5], x["log_count"] / (64*(x["depth"]+1)))
        yield n,i,dict(depth=depth,open=pending,
                       stack=depth*8+pending,
                       recent=(depth*8+pending)*5+peak,
                       root=(depth*8+pending)*4+volume,
                       physical=(depth*8+pending)*3+physical)


def train(f, price, lossy, label, saved):
    t, _, _ = arrays(f)
    # If paused, all roots survive. The charge is only for extra
    # records. If discarded, charge for each lost retained root.
    penalty = price*((t["kept"]!=0) if lossy else (t["kept"]==0))
    terminal = t["cost"].astype(np.int64)-penalty
    value = np.zeros(len(t),np.int64)
    rules = {}
    for n,i,features in saved:
        key = features[label]
        advantage = terminal[i] - n - value[i]
        count = np.bincount(key)
        gain = np.bincount(key,weights=advantage)
        # Shrink sparse bins toward the overall signed mean at this
        # budget. A cost comparison on the other family uses the
        # resulting actions, with no refitting or tally of its labels.
        rules[n] = table = (gain + 16*advantage.mean() > 0) & (count>0)
        z = i[table[key]]
        value[z] = terminal[z]-n
    return rules


def evaluate(f, price, lossy, label, rules, saved, writer):
    t, _, ref = arrays(f)
    n = len(t)
    limit = np.full(n,8192,dtype=np.uint16)
    for m,i,features in saved:
        table = rules[m]
        key = features[label]
        hits = np.zeros(len(i),bool)
        valid = key < len(table)
        hits[valid] = table[key[valid]]
        # Reverse traversal means an earlier stop takes precedence.
        limit[i[hits]] = m
    account(t,f,ref,price,lossy,label,limit,writer)


def account(t,f,ref,price,lossy,label,limit,writer):
    stop = t["cost"]>limit
    dead = t["kept"]==0
    cap = t["cap"]!=0
    live = ~(cap | dead)
    gain = t["cost"]-np.minimum(t["cost"],limit)
    # At most one path of length 40 per retained root would also be
    # traversed on resumption with/without the original inclusive bound.
    # This is intentionally generous. See APPROX.md for assumptions.
    writer.writerow([f, "drop" if lossy else "pause",label,price,int(stop.sum()),int((stop&dead).sum()),
                     int((stop&live).sum()),int((stop&cap).sum()),int(gain.sum()),int(gain[dead].sum()),
                     int(gain[live].sum()),int(gain[cap].sum()),
                     int(np.minimum(40,gain[~dead]).sum()),int(stop[ref][0]) if ref.any() else ""])


def run(output):
    saved = {f:list(levels(f)) for f in TAGS}
    with (output/"budget.csv").open("w") as stream:
        writer = csv.writer(stream,lineterminator="\n")
        writer.writerow("family action policy price stopped dead live cap saved saved_dead saved_live saved_cap "
                        "overlap_limit ref_stopped".split())
        for f,other in [("A","B"), ("B","A")]:
            t, _, ref = arrays(f)
            for n in [1,2,4,8,*CHECKS,8192]:
                account(t,f,ref,0,False,"limit_"+str(n),n,writer)
            for lossy in (False,True):
                for price in (512,1024,2048,4096,8192,16384,32768):
                    for label in ("depth","open","stack","recent","root","physical"):
                        rule = train(other,price,lossy,label,saved[other])
                        evaluate(f,price,lossy,label,rule,saved[f],writer)


if __name__ == "__main__":
    run(Path(sys.argv[1]))
