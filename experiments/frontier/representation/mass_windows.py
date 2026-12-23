"""Conditional scores on complete ships, including a separate saved start.

No large checkpoint input is required. The C++ pass checks list membership
and writes integer weights. All threshold comparisons here use integers.
"""
import csv
import math
from itertools import groupby
from pathlib import Path
import re
import sys

UNIT = 1 << 44
MODELS = "half quarter persist distinct out in pair distinct_out r0 r1 r2 r3 r4 neighbors visible hidden full".split()


def mass(row, method):
    if method == "uniform":
        return 1, row["n"]
    if method == "supported":
        return 1, row["visible_positive"]
    power = 2 if method.endswith("^2") else 1
    name = method.split("^")[0]
    return row[name+"_true"]**power, row[name+("_square" if power == 2 else "_total")]


def segment(rows, method):
    tickets = UNIT
    logs = []
    for x in rows:
        a, b = mass(x, method)
        tickets = tickets*a//b
        logs.append(math.log2(b/a))
    return tickets, math.fsum(logs)


def geometry(ship):
    m = re.search(r"-(\d*)c(\d+)-",ship)
    k,p = int(m[1] or 1),int(m[2])
    d = p-k
    return k,p,d


def short(ship):
    k,p,d = geometry(ship)
    r = d-k+1
    return f"r{r}" if r < d else "full"


def quantile(values, percent):
    return sorted(values)[(len(values)*percent+99)//100-1]


def summarize(rows):
    # Omit the first 2p active rows and the blank tail. The path index
    # includes an initial 2p blank rows for physical boundary conditions.
    ship = rows[0]["ship"]
    _,p,d = geometry(ship)
    data = [x for x in rows if 4*p <= x["h"] < x["end"]]
    for m in ["uniform","supported",*MODELS,short(ship)+"^2"]:
        top = unique = losing = last = 0
        for x in data:
            if m in ("uniform","supported"):
                n = mass(x,m)[1]
                above, tie = 0,n
            else:
                key = m.split("^")[0]+"_"
                above,tie,n = (x[key+q] for q in ("above","tie","positive"))
            top += above==0
            unique += above==0 and tie==1
            losing += above>=(n+1)//2
            last += n>1 and above==n-1
        yield ship,m,len(data),sum(x["n"]>1 for x in data),segment(data,m)[1],top,unique,losing,last


def windows(rows):
    ship = rows[0]["ship"]
    _,p,d = geometry(ship)
    data = [x for x in rows if 4*p <= x["h"] < x["end"]]
    local = short(ship)
    for length in (8,16,24,40):
        for m in dict.fromkeys(["uniform","r0","visible","pair",local,local+"^2","full"]):
            spans = [segment(data[j:j+length],m) for j in range(len(data)-length+1)]
            counts, cost = zip(*spans)
            best = max(cost)
            yield (ship,m,length,len(spans),quantile(cost,50),quantile(cost,90),
                   best,data[cost.index(best)]["h"],sum(c==0 for c in counts),
                   *(sum(c>=UNIT>>b for c in counts) for b in (8,10,12,15,16,20,24,32)))


def read(directory):
    with (directory/"mass_rows.csv").open() as file:
        for x in csv.DictReader(file):
            yield {k:(v if k=="ship" else int(v)) for k,v in x.items()}


def run(directory):
    with ((directory/"mass_summary.csv").open("w") as summary,
          (directory/"mass_windows.csv").open("w") as segments):
        s,w = (csv.writer(f,lineterminator="\n") for f in (summary,segments))
        s.writerow("ship model n nontrivial bits top unique_top below_half last".split())
        w.writerow("ship model length n median p90 worst start zero b8 b10 b12 b15 b16 b20 b24 b32".split())
        for (name,start), group in groupby(read(directory),key=lambda x:(x["ship"],x["start"])):
            if start==1898:
                continue
            rows = list(group)
            s.writerows(summarize(rows))
            w.writerows(windows(rows))


if __name__=="__main__":
    run(Path(sys.argv[1]))
