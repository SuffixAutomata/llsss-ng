"""Read only the published tables and the small seed example."""
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import product
from pathlib import Path
import math
import re

from mass_windows import MODELS, UNIT, geometry, short


def groups(rows, *keys):
    out = defaultdict(list)
    for a in rows:
        out[tuple(a[k] for k in keys)].append(a)
    return out


def close(x, y):
    return math.isclose(float(x), float(y), rel_tol=1e-10, abs_tol=1e-13)


def check_example(tab):
    # A second computation of the distribution at the saved A cut.
    # Evaluate each cell literally and enumerate 65,340 combinations of
    # the given lists. Use every tuple once, without searching past it.
    path = Path(__file__).resolve().parent.parent/"search-results/engine/late/7986-54.txt"
    _,t,bound,*lists = [list(map(int,s.split())) for s in path.read_text().splitlines()]
    assert len(t)==16 and all(len(x)==x[0]+1 for x in lists)
    domains = [x[1:] for x in lists]
    assert bound[1]==min(domains[0])==32 and bound[2]==min(domains[1])==20

    def bit(x,i):
        return (x>>max(0,i))&1  # even mirror at the low end

    triples = [tuple(bit(x,i-1)+bit(x,i)+bit(x,i+1) for i in range(11)) for x in range(1024)]

    def image(a,b):
        base = [triples[a][i]+triples[b][i]-bit(b,i) for i in range(11)]
        legal = [{2,4,5} if bit(b,i) else {3,6} for i in range(11)]
        for v in triples:
            y = sum((base[i]+v[i] in legal[i])<<i for i in range(11))
            yield y if y<1024 else -1

    maps = [list(image(t[i-16],t[i-8])) for i in range(5,8)]
    counts = [Counter(labels) for labels in maps]
    edges = {}
    for i,xs in enumerate(domains):
        step = i+3
        for x in xs:
            pair = Counter(image(t[i-8],x))
            for b,n in pair.items():
                if b<0:
                    continue
                y = b if step<5 else maps[step-5][b]
                if y>=0:
                    m = edges.setdefault((i,x,y),[0,0])
                    m[0] += 1
                    m[1] += n
    results = [Counter() for _ in range(8)]
    for word in product(*domains):
        hidden = full = 1
        for i,x in enumerate(word):
            tail = math.prod(counts[j][word[j]] for j in range(max(0,i-2),3))
            results[i][word[0]] += full*tail
            h,f = edges.get((i,x,word[(i+3)%5]),(0,0))
            if not f:
                break
            hidden *= h
            full *= f
        else:
            results[5][word[0]] += 1
            results[6][word[0]] += hidden
            results[7][word[0]] += full
    source = next(r for r in tab["mass_rows"] if r["start"]==r["h"]==1898)
    cases = [x for x in tab["mass_examples"] if x["start"]==x["h"]==1898]
    assert len(cases)==5 and source["product"]==65340
    for name, distribution in zip(["r0","r1","r2","r3","r4","visible","hidden","full"],results,strict=True):
        a = distribution[source["row"]]
        n = sum(distribution.values())
        assert Fraction(a,n)==Fraction(source[name+"_true"],source[name+"_total"])
        if name in ("visible","hidden","full"):
            assert source[name+"_total"]==n
        for x in cases:
            if name=="r3":
                assert Fraction(distribution[x["x"]],n)==Fraction(x["short"],source["r3_total"])
            if name in ("visible","full"):
                assert distribution[x["x"]]==x[name]


def check_paths(tab):
    data = groups(tab["mass_rows"],"ship","start")
    assert len(data)==8
    nearby=[]
    original = {(v["start"],v["depth"]):v for v in tab["ship"]}
    for (name,start),rows in data.items():
        k,p,d = geometry(name)
        end = rows[0]["end"]
        assert [x["h"] for x in rows]==list(range(start,end+2*p+1))
        assert end==int(re.search(r"span(\d+)",name)[1])+2*p
        for x in rows:
            assert x["extra"]==0 and 0<x["reset"]<=x["n"]<=x["total_values"]
            assert x["n"]-x["reset"]<=x["removed"]<=x["total_values"]-d
            assert x["index"]<x["n"] and x["visible_total"]<=x["product"]
            for m in MODELS:
                n,a,b,w,t,s = (x[m+"_"+key] for key in ("positive","above","tie","true","total","square"))
                assert 0<b<=a+b<=n<=x["n"] and w>0
                assert (a+b)*w+a<=t and w*w<=s<=t*t<=n*s
            assert x["visible_positive"]==x["hidden_positive"]==x["full_positive"]
            if 2*k<p<3*k:
                assert x["in_positive"]==x["n"]
                assert x["full_positive"]<=x["out_positive"]==x[short(name)+"_positive"]
                nearby.append(x)
            for key in ("_total","_true"):
                assert x["visible"+key]<=x["hidden"+key]<=x["full"+key]
                assert x["in"+key]>=x["distinct"+key] and x["r0"+key]>=x["distinct"+key]
            if "w20even" in name:
                y = original.pop((start,x["h"]))
                assert (y["d0"],y["volume"],y["cycles"])==(x["n"],x["product"],x["visible_total"])
    assert not original
    assert len(nearby)==3779 and sum(x["n"] for x in nearby)==64086
    assert sum(x["n"]-x["out_positive"] for x in nearby)==2590
    extra=[x["out_positive"]-x["full_positive"] for x in nearby]
    assert sum(extra)==256 and sum(v>0 for v in extra)==56
    seed = next(rows for (_,h),rows in data.items() if h==1898)
    # Reconstruct probabilities with rational arithmetic and the
    # rounded-down budget on the known trajectory, from the other program.
    for power,policy in enumerate(("short","square"),1):
        pr,amount = Fraction(1),UNIT
        for x in seed[:24]:
            n,t = x["r3_true"]**power,x["r3_total" if power==1 else "r3_square"]
            pr *= Fraction(n,t)
            amount = amount*n//t
        info = next(r for r in tab["mass_outcomes"] if r["family"]=="A" and r["policy"]==policy)
        measured = next(r for r in tab["mass_tickets"] if r["cut"]=="ship" and r["policy"]==policy)
        assert (info["lexical_rank"],info["lexical_probes"])==(817250,34200611)
        assert close(pr,info["p_ship"]) and measured["limit"]==amount
        assert measured["tied"]==1 and measured["trials"]==info["rank_ship"]

    summary = {(x["ship"],x["model"]): x for x in tab["mass_summary"]}
    windows = {(x["ship"],x["model"],x["length"]): x for x in tab["mass_windows"]}
    for (name,start),rows in data.items():
        if start==1898:
            continue
        k,p,d = geometry(name)
        points = rows[2*p:-(2*p+1)]
        for m in ["uniform","supported",*MODELS,short(name)+"^2"]:
            s = summary.pop((name,m))
            assert s["n"]==len(points) and s["nontrivial"]==sum(x["n"]>1 for x in points)
            if m in ("uniform","supported"):
                key = "n" if m=="uniform" else "visible_positive"
                values = [(1,x[key]) for x in points]
            else:
                code = m.split("^")[0]+"_"
                sq = "^" in m
                values = [(x[code+"true"]**(1+sq),x[code+("square" if sq else "total")]) for x in points]
                assert s["top"]==sum(x[code+"above"]==0 for x in points)
                assert s["unique_top"]==sum(x[code+"above"]==0 and x[code+"tie"]==1 for x in points)
                assert s["last"]==sum(x[code+"above"]==x[code+"positive"]-1 and x[code+"positive"]>1 for x in points)
                assert s["below_half"]==sum(2*x[code+"above"]>=x[code+"positive"] for x in points)
            bits = [math.log2(b)-math.log2(a) for a,b in values]
            assert close(s["bits"],math.fsum(bits))
            for length in (8,16,24,40):
                key = name,m,length
                if m not in ("uniform","r0","visible","pair",short(name),short(name)+"^2","full"):
                    continue
                w = windows.pop(key)
                assert w["n"]==len(values)+1-length
                scores = []
                bins = Counter()
                for i in range(w["n"]):
                    amount = 1<<44
                    for num,den in values[i:i+length]:
                        amount = amount*num//den
                    bins[45-amount.bit_length()] += 1
                    scores.append(math.fsum(bits[i:i+length]))
                assert bins[45]==w["zero"]
                for b in (8,10,12,15,16,20,24,32):
                    assert sum(v for i,v in bins.items() if i<=b)==w[f"b{b}"]
                assert close(w["worst"],max(scores)) and close(w["worst"],scores[w["start"]-4*p])
                scores.sort()
                assert close(w["median"],scores[(len(scores)-1)//2])
                assert close(w["p90"],scores[math.ceil(.9*len(scores))-1])
    assert not windows and not summary
    check_example(tab)
    print("Recomputed row probabilities on the saved A cut and checked",len(tab["mass_rows"]),"trajectory cuts")

def check_trials(tab):
    reference = {(v["family"],v["h"],v["policy"]):v for v in tab["retention"]
                 if v["policy"] in ("lex","reverse") and v["mode"]=="confirmed"}
    orders = groups(tab["mass_order"],"family","order")
    priors = groups(tab["mass_prefix"],"family","policy")
    forecasts = {(v["family"],v["policy"]):v for v in tab["mass_outcomes"]}
    walks = groups(tab["mass_tickets"],"family","policy")
    assert len(orders)==22 and len(priors)==len(forecasts)==24 and len(walks)==4
    for (f,order),rows in orders.items():
        source = tab[f+".record"][0]
        assert [r["h"] for r in rows]==list(range(25))
        for r in rows:
            assert r["base"]==source["choices"] and r["confirmed"]==source["kept"]-source["capped"]
            assert r["groups"]==priors[f,"short"][r["h"]]["prefixes"]
            assert float(r["first_good"])<=r["live_branches"]<=min(r["branched"],r["hits"])
            assert r["fixed"]<=float(r["paid"])<=r["base"]
            assert 0<=float(r["reference"])<=1
            if r["h"]<24:
                assert r["groups"]-r["branched"]+r["children"]==rows[r["h"]+1]["groups"]
            if (old:=reference.pop((f,r["h"],order),None)) is not None:
                assert r["groups"]==old["groups"] and r["hits"]==old["live_groups"]
                assert close(r["paid"],old["spent"]) and close(r["tried"],old["tried"])
        assert rows[-1]["groups"]==source["roots"] and rows[-1]["hits"]==rows[-1]["confirmed"]
    assert not reference

    for key,rows in priors.items():
        o = forecasts[key]
        assert [r["h"] for r in rows]==list(range(25))
        p = [float(v["mass"]) for v in rows]
        assert p[0]==1 and all(x>=y-1e-12 and y>0 for x,y in zip(p,p[1:]))
        low = sum(p[:-1])
        probe = float(o["mean_probe"])
        hit = float(o["p_hit"])
        assert close(p[-1],o["p_trial"]) and 0<hit<=hit+float(o["p_cap"])<=p[-1]
        assert close(hit/p[-1],o["conditional"]) and close(low,o["min_steps"])
        assert close((low+probe)/hit,o["lower"]) and close((24+probe)/hit,o["upper"])
        assert float(o["effective"])>=1 and 0<float(o["peak"])<=1
        assert float(o["effective"])*float(o["peak"])>=1-1e-8
    for key,rows in walks.items():
        f,method = key
        assert len(rows)==26+(f=="A")
        for b,r in enumerate(rows[:25]):
            assert r["cut"]==f"b{b}" and r["limit"]==UNIT>>b
            if b:
                assert all(r[k]>=rows[b-1][k] for k in
                           ("known","parents","exits","trials","caps","confirmed","probes","reference"))
        assert rows[25]["cut"]=="first" and rows[25]["confirmed"]==1
        for r in rows:
            assert r["unit"]==UNIT and r["ceiling"]==24*(UNIT//r["limit"])
            assert r["reference"]<=r["confirmed"]<=r["trials"]-r["caps"]
            assert r["parents"]-1+r["trials"]==r["known"]
            assert r["low"]==r["known"]+r["exits"]+r["probes"]
            assert r["high"]==r["low"]+r["unseen"]<=r["ceiling"]+r["probes"]
            assert r["probes"]<=8192*r["trials"]
            # All paths with at least limit tickets have at least that
            # much unrounded probability. Lost tickets total <24 per path.
            assert r["limit"]*r["trials"]/UNIT<=float(forecasts[key]["p_trial"])+1e-12
            if f=="A":
                pship = float(forecasts[key]["p_ship"])*UNIT
                if r["reference"]:
                    assert pship>=r["limit"]-0.01
                else:
                    assert pship<r["limit"]+24.01
    for _,rows in groups(tab["mass_cost"],"family","log_size").items():
        assert [v["method"] for v in rows]==["lists","lookup","lookup","lists"]
        assert len({(v["records"],v["options"],v["sum_score"]) for v in rows})==1
    print("Verified 22 trial orders, 24 proposal distributions and 106 integer budget bounds")


def check(tab):
    check_paths(tab)
    check_trials(tab)
