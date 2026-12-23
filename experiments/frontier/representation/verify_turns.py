"""Reconcile prefix, bounded-turn and first-hit prices from archived trials."""
import csv
from itertools import product
from pathlib import Path
from random import Random

from verify_volume import indexed

DEPTHS=(4,8,12,16)
METHODS=("cutoff","fixed","mean")
POLICIES=("equal","count","square")


def prefix(tab):
    old=indexed(tab["mass_prefix"],"family","h","policy")
    hits=indexed(tab["retention"],"family","h","mode","policy")
    rows=indexed(tab["prefix_costs"],"family","h","policy","b","method")
    assert len(rows)==2*4*(1+25*3*3)
    fields="prefixes productive trials confirmed caps probes first reference before after priced".split()
    for f,h in product("AB",DEPTHS):
        root=tab[f+".record"][0]
        control=rows[f,h,"all",0,"all"]
        lex=hits[f,h,"confirmed","lex"]
        for k,v in [("groups","prefixes"),("live_groups","productive"),("spent","first"),("base","probes")]:
            assert lex[k]==control[v]
        assert control["trials"]==root["roots"] and control["caps"]==root["capped"]
        assert control["confirmed"]==root["kept"]-root["capped"]
        assert control["reference"]==int(f=="A")
        initial=[old[f,i,"short"] for i in range(24)]
        assert control["known_total"]==sum(x["options"] for x in initial)
        assert control["before"]==sum(x["options"] for x in initial[:h])
        assert control["after"]==control["known_total"]-control["before"]
        assert control["priced"]==sum(x["priced"] for x in initial[:h])
        assert control["prefixes"]==initial[h]["prefixes"]
        for p,b,m in product(POLICIES,range(25),METHODS):
            x=rows[f,h,p,b,m]
            a={k:float(x[k]) for k in fields}
            assert x["known_total"]==control["known_total"]
            assert all(0<=a[k]<=control[k]+1e-7 for k in fields)
            assert a["prefixes"]<=1<<b and a["before"]<=h*(1<<b)
            assert a["productive"]<=min(a["confirmed"],a["prefixes"])+1e-7
            assert a["confirmed"]+a["caps"]<=a["trials"]+1e-7
            assert a["first"]<=a["probes"]+1e-7
            base=rows[f,h,p,b,"cutoff"]
            assert all(a[k]+1e-7>=base[k] for k in fields)
            if b:
                prev=rows[f,h,p,b-1,m]
                assert all(a[k]+1e-7>=float(prev[k]) for k in fields)
            if h>4:
                prev=rows[f,h-4,p,b,m]
                for k in ("trials","confirmed","caps","probes","reference","after"):
                    assert a[k]<=float(prev[k])+1e-7
    return rows


def turns(tab,table):
    path=Path(__file__).resolve().parent.parent/"search-results/engine/late/replay.csv"
    with path.open() as inp:
        base={int(r["generated"]):int(r["choices"]) for r in csv.DictReader(inp)}
    rows=indexed(tab["turns"],"family","h","policy","b","allocation","allowance")
    assert len(rows)==2*4*3*4*2*6
    for keys in product("AB",DEPTHS,POLICIES,(6,8,10,12),("prefix","point")):
        f,h,p,b,allocation=keys
        all_paths=table[f,h,"all",0,"all"]
        missing=base[all_paths["trials"]]-all_paths["known_total"]-all_paths["probes"]
        selected=table[f,h,p,b,"fixed"]
        for allowance in (128,512,2048,8192,32768,131072):
            r=rows[(*keys,allowance)]
            assert 0<=missing==r["unplaced"]
            for k in ("prefixes","productive"):
                assert r[k]==selected[k]
            assert 0<=r["local"]<=r["guaranteed"]<=r["possible"]<=r["productive"]
            assert r["prefixes"]<=r["points"]<=1<<b
            assert r["low"]>=selected["before"]
            assert r["low"]<=selected["before"]+selected["after"]+selected["first"]
            assert r["low"]<=r["high"]<=min(r["low"]+missing,(h+allowance)<<b)
            assert r["ref_guaranteed"]<=r["ref_possible"]<=selected["reference"]
            assert r["ref_guaranteed"]<=r["guaranteed"] and r["ref_possible"]<=r["possible"]
            assert not r["ref_first"]
            for smaller in [rows[f,h,p,b,"prefix",allowance],rows[(*keys,max(128,allowance//4))]]:
                for k in ("low","high","guaranteed","local","possible","ref_possible","ref_guaranteed"):
                    assert smaller[k]<=r[k]
    return rows


def complete_grid(tab,table):
    old=indexed(tab["grid_tape"],"family","policy","b")
    control=indexed(tab["retention"],"family","h","mode","policy")
    rows=indexed(tab["grid_groups"],"family","h","policy","b")
    assert len(rows)==2*7*(1+3*17)
    for (f,h,p,b),r in rows.items():
        top=rows[f,h,"all",0]
        if p=="all":
            lex=control[f,h,"confirmed","lex"]
            assert r["groups"]==lex["groups"] and r["productive"]==lex["live_groups"]
            assert r["cost"]==lex["base"] and r["fixed_cost"]==r["nested_cost"]==lex["spent"]
            assert r["fixed_trials"]==r["nested_trials"]==lex["tried"]
            assert r["fixed_rank"]==r["nested_rank"]
        assert r["ref_group"]==int(r["ref_hits"]>0)
        assert r["ref_hits"]<=top["ref_hits"] and r["peak"]<=top["peak"]
        s,n,g=r["squares"],r["confirmed"],r["productive"]
        assert r["ref_hits"]<=r["peak"]<=n and r["peak"]**2<=s<=n*r["peak"]
        assert n*n<=s*g and s<=top["squares"]
        if h==24:
            assert s==n
        if h:
            assert s<=rows[f,h-4,p,b]["squares"]
        if b:
            assert s>=rows[f,h,p,b-1]["squares"]
        for m in ("fixed","nested"):
            rank=r[m+"_rank"]
            assert 0<=rank<=r["ref_hits"] and bool(rank)==bool(r["reference"])
            assert r[m+"_ref"]==int(rank==1)
            if h:
                assert rank<=rows[f,h-4,p,b][m+"_rank"]
            if m=="nested" and b and rows[f,h,p,b-1]["reference"]:
                assert rank==rows[f,h,p,b-1][m+"_rank"]
    for f,h,p,b in product("AB",range(0,25,4),POLICIES,range(17)):
        r=rows[f,h,p,b]
        z=old[f,p,b]
        for k in ("trials","confirmed","caps","reference"):
            assert r[k]==z[k]
        assert r["cost"]==z["probes"]
        assert 0<=r["productive"]<=min(r["groups"],r["confirmed"])<=r["trials"]
        assert r["reference"]<=r["ref_group"]<=int(f=="A")
        if h in DEPTHS:
            test=table[f,h,p,b,"fixed"]
            assert r["groups"]<=test["prefixes"] and r["productive"]<=test["productive"]
            assert r["cost"]<=test["probes"] and r["ref_group"]<=test["reference"]
        if h==0:
            assert r["groups"]==int(bool(r["trials"])) and r["productive"]==int(bool(r["confirmed"]))
        if h==24:
            assert r["groups"]==r["trials"] and r["productive"]==r["confirmed"]
        for key in ("fixed","nested"):
            n=r[key+"_trials"]
            assert r["groups"]<=n<=r["trials"]
            assert r[key+"_caps"]<=min(r["caps"],n-r["productive"])
            assert r[key+"_ref"]<=r["reference"]
            assert r[key+"_cost"]<=r["cost"] and r[key+"_cost"]>=8192*r[key+"_caps"]
            if r["groups"]==r["trials"] or not r["productive"]:
                assert n==r["trials"] and r[key+"_cost"]==r["cost"]
        if b:
            prev=rows[f,h,p,b-1]
            for k in ("groups","productive","nested_trials","nested_caps","nested_cost","nested_ref","ref_group"):
                assert prev[k]<=r[k]
        if h:
            prev=rows[f,h-4,p,b]
            for k in ("groups","productive","fixed_trials","fixed_cost","nested_trials","nested_cost"):
                assert prev[k]<=r[k]
    return rows


def slack_check():
    # Exhaust every allocation of the unobserved work for each small
    # instance. These boxes relax true correlations between the exits.
    rng=Random(36245)
    tested=0
    for _ in range(512):
        n=rng.randrange(1,6)
        cost=[rng.randrange(1,8) for _ in range(n)]
        cap=[rng.randrange(1,10) for _ in range(n)]
        bound=[rng.randrange(5) for _ in range(n)]
        reserve=rng.randrange(10)
        need=[a-c+1 for a,c in zip(cap,cost)]
        optimistic=sum(u>0 for u in need)
        certain=optimistic
        left=reserve
        for extra in sorted(u for u,z in zip(need,bound) if 0<u<=z):
            if extra>left:
                break
            left-=extra
            certain-=1
        low=sum(min(c,a) for c,a in zip(cost,cap))
        high=low+min(reserve,sum(min(z,max(0,u-1)) for z,u in zip(bound,need)))
        counts,prices=[],[]
        for unseen in product(*(range(x+1) for x in bound)):
            if sum(unseen)>reserve:
                continue
            tested+=1
            counts.append(sum(m<u for m,u in zip(unseen,need)))
            prices.append(sum(min(c+m,a) for c,m,a in zip(cost,unseen,cap)))
        assert (certain,optimistic)==(min(counts),max(counts))
        assert (low,high)==(min(prices),max(prices))
    return tested


def check(tab):
    costs=prefix(tab)
    budgets=turns(tab,costs)
    stops=complete_grid(tab,costs)
    print("Reconciled",len(costs),"prefix prices,",len(budgets),"turn bounds and",len(stops),
          "group stops. Tested",slack_check(),"small cost allocations")
