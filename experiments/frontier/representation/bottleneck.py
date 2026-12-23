"""The worst interface in the best shared order. Covers all permutations."""
import csv
import math
from collections import defaultdict
from pathlib import Path
import sys


def best(d, costs):
    full = (1<<d)-1
    values = [(0,"")]
    for mask in range(1,full+1):
        here = 0 if mask==full else costs[mask if mask.bit_count()<=d//2 else mask^full]
        values.append(min((max(here,values[mask^(1<<j)][0]),values[mask^(1<<j)][1]+str(j))
                          for j in range(d) if mask & (1<<j)))
    return values[-1]


def compute(root, dest):
    def read(name):
        with (root/(name+".csv")).open() as stream:
            yield from csv.DictReader(stream)

    actual = {(r["family"],r["population"],r["kind"],int(r["drop"])):r for r in read("thin")}
    dest.writerow("family population kind drop add orders lower lower_order real real_order private upper actual_order arcs "
                  "paths lost_hits".split())
    for f in "AB":
        for pop in ("all","lag","kept"):
            bounds = defaultdict(dict)
            for r in read(f+"."+pop+".blocks"):
                k = r["kind"]
                if k in ("word","basis"):
                    bounds[k,int(r["drop"]),int(r["add"])][int(r["cut"])] = r
            for (kind,drop,add),tbl in bounds.items():
                d = {"word":5,"basis":7}[kind]
                assert len(tbl) == (1<<(d-1))-1
                def measure(field):
                    return best(d,{m:int(r[field]) for m,r in tbl.items()})
                lo, order = measure("lower")
                real, real_order = measure("real")
                private, _ = measure("private")
                up = actual[f,pop,kind,drop]
                assert lo <= int(up["peak"])
                dest.writerow([f,pop,kind,drop,add,math.factorial(d),lo,order,real,real_order,private,up["peak"],up["order"],
                               up["arcs"],up["paths"],up["lost_confirmed"]])


if __name__=="__main__":
    root = Path(sys.argv[1])
    with (root/"bottleneck.csv").open("w") as stream:
        compute(root,csv.writer(stream,lineterminator="\n"))
