"""Generate the portable interactive companion from the CSVs only."""
import csv
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
DEFAULT = HERE.parent / "search-results/representation"
POLICIES = ("path","product","blend","max_a4","max_a8","max_a16","max_a24","spread_a16")
ORDERS = ("chrono","period","single2","chain1","chain2","chain4")
OBJECTIVES = ("decisions","labels","limited","filtered")


def generate(directory):
    def read(name):
        with (directory / (name+".csv")).open() as stream:
            yield from csv.DictReader(stream)

    source = {"speeds":{}, "prices":{}, "priority":{}, "coverage":{}}
    for r in read("schedules"):
        key = r["k"]+"/"+r["p"]
        assert key.count("/")==1 and key.replace("/","").isdigit()
        spec = source["speeds"].setdefault(key, [])
        assert len(spec)+1==int(r["peak"]) and int(r["extra_rows"])==max(0,len(spec)-1)
        spec.append([int(r["rotations"]), int(r["numerator"]), int(r["denominator"]),r["cycle"]])
    for r in read("orders"):
        if r["optimize"] in OBJECTIVES and r["policy"] in ORDERS:
            key = ".".join(r[k] for k in ("family","population","optimize"))
            source["prices"].setdefault(key,{})[r["policy"]] = [int(r[k]) for k in OBJECTIVES]
    for r in read("priority"):
        if r["series"] == "E20" and r["policy"] in POLICIES:
            source["priority"].setdefault(r["policy"],[]).append([int(r["band"]),float(r["ref_local"])])
    for r in read("cascade"):
        if r["series"] == "E20" and r["policy"] in POLICIES:
            key = r["mode"]+"."+r["percent"]
            source["coverage"].setdefault(key,{})[r["policy"]] = [
                int(r[k]) for k in ("tips","taken","final","eligible","reference")]
    for r in read("ties"):
        if r["series"] == "E20" and r["policy"] in POLICIES:
            key = r["mode"]+"."+r["percent"]
            source["coverage"][key][r["policy"]].extend(
                int(r[k]) for k in ("certain","possible","parents_certain","parents_possible"))
    assert len(source["speeds"])==27
    assert len(source["coverage"])==26 and all(len(rows)==len(POLICIES) for rows in source["coverage"].values())
    assert len(source["prices"])==24 and all(len(rows)==len(ORDERS) for rows in source["prices"].values())
    assert all(len(source["priority"][k])==7 for k in POLICIES)
    source["tickets"] = {}
    for r in read("mass_tickets"):
        if r["cut"].startswith("b"):
            key = r["policy"]+"."+r["cut"][1:]
            source["tickets"].setdefault(key,{})[r["family"]] = [
                int(r[k]) for k in ("trials","confirmed","caps","reference","low","high")]
    assert len(source["tickets"])==50 and all(len(v)==2 for v in source["tickets"].values())
    # The chart needs the least dyadic exponent for each start. The
    # selector ends at 24, so larger requirements share a final bin.
    from itertools import groupby
    from mass_windows import read as ship_rows, short, mass, geometry, UNIT
    source["windows"] = {}
    for (ship,start),rows in groupby(ship_rows(directory),key=lambda v:(v["ship"],v["start"])):
        if start==1898:
            continue
        k,p,d = geometry(ship)
        values = [x for x in rows if 4*p<=x["h"]<x["end"]]
        series = {}
        for mode,suffix in [("short",""),("square","^2")]:
            steps = [mass(v,short(ship)+suffix) for v in values]
            for size in (8,16,24,40):
                line = []
                for i in range(len(steps)-size+1):
                    n = UNIT
                    for a,b in steps[i:i+size]:
                        n = n*a//b
                    line.append(chr(65+min(25,UNIT.bit_length()-n.bit_length())))
                series[mode+"."+str(size)] = "".join(line)
        source["windows"][ship]=[4*p,2*d+1,series]
    assert len(source["windows"])==7
    for r in read("mass_windows"):
        k = r["ship"]
        method = short(k)
        if r["model"] in (method,method+"^2"):
            mode = "short" if r["model"]==method else "square"
            line = source["windows"][k][2][mode+"."+r["length"]]
            for b in (8,10,12,15,16,20,24):
                assert sum(ord(c)-65<=b for c in line)==int(r["b"+str(b)])
    source["grid"] = {}
    for r in read("grid_archive"):
        key = ".".join(r[k] for k in ("series","h","policy"))
        rows = source["grid"].setdefault(key,[])
        assert int(r["b"]) == len(rows)
        row = [int(r[k]) for k in ("final","guaranteed","minimum","maximum","fixed")]
        row += [float(r[k]) if r[k] else None for k in ("mean","sd","ref_chance")]
        assert row[1]<=row[2]<=row[4]<=row[3]<=row[0] and row[2]-1e-6<=row[5]<=row[3]+1e-6
        rows.append(row)
    assert len(source["grid"])==18 and all(len(rows)==25 for rows in source["grid"].values())
    source["siblings"] = {}
    for r in read("grid_groups"):
        key = ".".join(r[k] for k in ("family","policy","b"))
        rows = source["siblings"].setdefault(key,[])
        assert int(r["h"]) == len(rows)*4
        rows.append([int(r[k]) for k in (
            "trials","confirmed","productive","cost","peak","squares","ref_hits","fixed_rank","nested_rank",
            "fixed_trials","fixed_cost","nested_trials","nested_cost")])
    assert len(source["siblings"])==104 and all(len(rows)==7 for rows in source["siblings"].values())
    for r in read("prefix_costs"):
        if r["method"]=="fixed" and int(r["b"])<=16:
            key = ".".join(r[k] for k in ("family","policy","b"))
            a = source["siblings"][key][int(r["h"])//4]
            tail = [int(r[k]) for k in ("trials","confirmed","productive","probes")]
            assert all(a[j]<=tail[j] for j in range(4))
            a.extend(tail)
    for key,rows in source["siblings"].items():
        assert all(len(row)==17 for row in rows[1:5]) or ".all." in key
    encoded = json.dumps(source,separators=(",",":"),allow_nan=False).replace("<","\\u003c")
    template = (HERE/"explorer.in").read_text()
    assert template.count("@@DATA@@") == 1
    return template.replace("@@DATA@@",encoded)


if __name__=="__main__":
    path = Path(sys.argv[1]) if len(sys.argv)>1 else DEFAULT
    (path/"explorer.html").write_text(generate(path))
