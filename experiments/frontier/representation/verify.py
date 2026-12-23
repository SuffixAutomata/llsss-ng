"""Check the committed tables without large archives, or compare a fresh run.

Requires only the standard library. Summary checks couple measurements made
by different programs. The schedule proof is independent of geometry.py.
"""
import csv
from collections import defaultdict
from fractions import Fraction
from itertools import combinations_with_replacement
import math
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parent
REF = ROOT.parent/"search-results/representation"
SOURCES = ROOT.parent/"fragments/sources.tsv"
TIMES = set("encode_ns decode_ns build_ns pack_ns unpack_ns build_s exact_s whole_s lazy_s score_ns".split())


def grouped(rows, *keys):
    groups = defaultdict(list)
    for row in rows:
        groups[tuple(row[k] for k in keys)].append(row)
    return groups


def indexed(rows, *keys):
    rows = list(rows)
    data = {tuple(r[k] for k in keys): r for r in rows}
    assert len(rows) == len(data), keys
    return data


def total(rows, name):
    return sum(r[name] for r in rows)


def text_rows(path):
    with path.open(newline="") as f:
        data = csv.reader(f)
        fields = next(data)
        assert fields and all(fields) and len(set(fields)) == len(fields), path
        yield fields
        for row in data:
            assert len(row) == len(fields), (path, data.line_num)
            yield row


def compare(directory, reference):
    # Strict on everything except elapsed time, including row order, seeds
    # and integer counts. Allow rounding variation on floating results.
    assert set(p.name for p in directory.glob("*.csv")) == set(p.name for p in reference.glob("*.csv"))
    for p in sorted(reference.glob("*.csv")):
        a = text_rows(p)
        b = text_rows(directory/p.name)
        keys = next(a)
        assert keys == next(b), p
        for line, (old, new) in enumerate(zip(a, b, strict=True), 2):
            for k, x, y in zip(keys, old, new):
                if x == y or k in TIMES:
                    continue
                if any(c in x for c in ".eE") and any(c in y for c in ".eE"):
                    try:
                        if math.isclose(float(x), float(y), rel_tol=2e-10, abs_tol=1e-11):
                            continue
                    except ValueError:
                        pass
                raise AssertionError((p.name, line, k, x, y))


def check_schedules(tab):
    def rotate(q):
        return min(q[i:]+q[:i] for i in range(len(q)))

    def take(q, start):
        # Move a pending output at the first occupied site along the
        # cycle to the predecessor of the chosen starting site.
        distance = next(n for n in range(len(q)) if q[(start+n) % len(q)])
        out = list(q)
        out[(start+distance) % len(q)] -= 1
        out[start-1] += 1
        return rotate(tuple(out)), distance+1

    cols = ("p", "k", "peak", "extra_rows")
    prices = grouped(tab["potentials"], *cols)
    schedules = indexed(tab["schedules"], *cols)
    assert len(prices) == len(schedules) == 88
    checked = 0
    for key, row in schedules.items():
        p, k, peak, allowance = key
        assert math.gcd(p, k) == 1 and 0 < k < p <= 9
        height = {tuple(map(int, z["q"])):z["potential"] for z in prices[key]}
        assert len(height) == len(prices[key]) == row["rotations"]
        def fits(q):
            return max(q) <= peak and sum(max(0, v-2) for v in q) <= allowance
        # Stars and bars. Do not assume the provided graph includes
        # every state or has the stated number of rotations.
        count = 0
        for placement in combinations_with_replacement(range(p), p-k):
            q = tuple(placement.count(v) for v in range(p))
            if fits(q):
                assert rotate(q) in height
                count += 1
        assert count == row["shapes"] == p*len(height)
        a, b = row["numerator"], row["denominator"]
        assert Fraction(row["per_period"]) == Fraction(p*b, a)
        for q, value in height.items():
            assert fits(q) and rotate(q) == q and sum(q) == p-k
            for pos in range(p):
                after, length = take(q, pos)
                if fits(after):
                    assert value - height[after] >= length*b-a
                    checked += 1
        path = [item.split("/") for item in row["cycle"].split()]
        weight = 0
        for i, (digits, start, length) in enumerate(path):
            q = tuple(map(int, digits))
            target, amount = take(q, int(start))
            assert q in height and amount == int(length)
            assert target == tuple(map(int, path[(i+1) % len(path)][0]))
            weight += amount
        assert weight*b == len(path)*a
    assert sum(r["cuts"] for r in tab["geometry"] if r["mode"] == "all") == 425984
    assert sum(r["optimal"] for r in tab["geometry"] if r["mode"] == "flat") == 1021
    assert len(tab["phase_check"]) == 36
    for r in tab["phase_check"]:
        p, k = r["p"], r["k"]
        assert r["tile"] == math.gcd(p, k)
        assert r["cases"] == p*513 and r["fields"]+r["derived"] == p*sum(range(513))
        if r["tile"] == 1:
            assert r["fields"] == p*sum(min(n, p-k)+max(0, n-p+k)//p for n in range(513))
    print("Verified", len(prices), "cycle certificates and", checked, "edge inequalities")


def check_orders(directory, tab):
    import skyline
    # Recover all optimal schedules afresh from per-shape counts.
    expected = []
    for f in "AB":
        for pop in ("all", "lag", "kept"):
            states = skyline.load(directory/f"{f}.{pop}.skyline.csv")
            chains = skyline.composed(directory/f"{f}.{pop}.chain.csv", states)
            assert sum(r["maxq"] <= 2 for r in states.values()) == 1021
            assert states[65535]["groups"] == tab[f"{f}.{pop}.free"][0]["size"]
            for policy in ("chrono","period","single1","single2","single3","single4","chain1","chain2","chain4"):
                for r in skyline.solve(states, policy, chains):
                    expected.append([f, pop, *map(str, r)])
    assert expected == [list(map(str, row.values())) for row in tab["orders"]]
    print("Recomputed", len(expected), "finite schedule prices")


def check_traces(tab):
    for family in "AB":
        def get(name):
            return tab[family+"."+name]
        root, = get("record")
        n, cost, kept, caps = (root[k] for k in ("roots", "choices", "kept", "capped"))
        live = kept-caps
        levels = get("levels")
        assert len(levels) == 40 and levels[0]["visits"] == n
        assert levels[0]["subtree_cost"] == total(levels, "attempts") == cost
        assert levels[0]["survive"] == live and levels[0]["capped"] == caps
        assert total(levels, "visits") == root["frames"]
        for i, r in enumerate(levels):
            next_visits = levels[i+1]["visits"] if i < 39 else 0
            assert r["children"] == next_visits <= r["attempts"]
            assert r["depth"] == i and r["survive"] == live
            assert r["visits"] == r["leaves"]+r["unary"]+r["forks"]
        assert all(x["repeated"] == 0 for x in get("windows") if x["length"] >= 10)
        assert all(x["live"] == 0 for x in get("subsumption") if x["guard"] != "rows")
        p, = get("proof")
        assert p["choices"] == cost and p["live_jump"] == 0
        assert sum(p[k] for k in "child successor incoming propagation join repropagation unproved".split()) == cost
        failed = total(levels, "failed")
        assert total(get("descendants"), "dead") == failed
        assert total(get("descendants"), "root_work") == levels[0]["failed_cost"]
        assert total(get("masks"), "n") == total(get("sizes"), "n") == failed
        for name in ("equal", "escape", "repeat", "structured"):
            for group in grouped(get(name), "method", "bits_per_frame", "lanes", "seed").values():
                assert [a["policy"] for a in group] == ["static","stream","closure"]
                for a in group:
                    assert a["roots"]-a["extra_roots"] == n-levels[0]["failed"]
                    assert a["kept"]-a["extra"] == root["frames"]-failed
                    assert a["set_bits"] <= a["bits"] and a["extra_work"] <= levels[0]["failed_cost"]
                for key in ("kept", "roots", "extra_work", "set_bits"):
                    # A late table collision can miss a frame in one stream pass.
                    assert max(group[0][key], group[1][key]) <= group[2][key]
        assert len(get("overtake")) == 2160
        for r in get("overtake"):
            assert r["total_bound"] == r["base"]-r["gross"]+r["extra"] >= cost
            assert r["live_bound"]-r["live"] == r["total_bound"]-cost
        for r in get("witness"):
            assert r["queries"] == live and r["targets"] == n
            if r["h"] >= 8:
                assert r["pairs"] == 0
        for r in get("all.follow"):
            if r["permille"] == 1000:
                assert (r["confirmed"], r["trials"], r["caps"], r["work"]) == (live, n, caps, cost)
        for r in tab["retention"]:
            if r["family"] != family:
                continue
            assert r["groups"] == r["live_groups"]+r["open_groups"]+r["empty_groups"]
            assert r["compulsory"] <= r["spent"] <= r["base"] == cost
            assert r["chosen"] == r["confirmed_selected"]+r["caps_selected"]
            assert r["chosen"] == r["live_groups"]+(r["mode"]=="possible")*r["open_groups"]
            if r["h"] == 16 and family == "A":
                assert r["exact_reference"] == 0 and r["reference_group"] == 1
        for r in tab["budget"]:
            if r["family"] == family:
                assert r["dead"]+r["live"]+r["cap"] == r["stopped"] <= n
                assert r["saved_dead"]+r["saved_live"]+r["saved_cap"] == r["saved"] <= cost
        for r in get("classes"):
            assert r["groups"] + r["skip_lookahead"] <= n
            if r["kind"] == "prefix":
                row, = (x for x in tab["retention"] if x["h"] == r["length"] and x["family"] == family
                        and x["policy"] == "lex" and x["mode"] == "confirmed")
                assert row["spent"]+r["saved_lookahead"] == cost
                assert row["tried"]+r["skip_lookahead"] == n
                assert row["live_groups"] == r["positive"]
            assert r["both_live"] <= r["live_pairs"] <= r["pairs"]
        print(family, n, "trials,", cost, "recorded choices,", live, "witnesses")

def check_families(tab):
    for f in "AB":
        def get(name):
            return tab[f+"."+name]
        s, = get("strip")
        c, = get("conflict")
        assert c["distinct"] == math.comb(64, 2)
        assert s["calls"] == c["calls"] and s["hits"]+c["negative"] == c["calls"]
        assert total(get("widths"), "single_pair") == s["failed_pairs"] == total(get("places"), "chosen")
        for field in ("common_interval", "separate_intervals"):
            assert total(get("widths"), field) == c["negative"]
        for field in ("literal", "linear"):
            assert total((x for x in tab["adaptive"] if x["family"] == f), field) == c["negative"]
        for x in tab["codes"]:
            if x["test"] == f:
                assert x["negative"] == c["negative"] and x["positive"] == s["hits"]
                for field in ("literal","linear","merged"):
                    assert 0 <= x[field] <= c["negative"]
                assert x["restricted"] <= s["hits"]
        for x in get("alphabet"):
            assert x["unique_values"] <= 64 and x["singletons"] <= x["records"]
        for x in get("forget"):
            assert x["calls_refuted"] <= c["negative"] and x["pairs_refuted"] <= s["failed_pairs"]
        for group in grouped(tab["intervals"], "test", "train").values():
            if group[0]["test"] == f:
                assert total(group, "calls_covered") == c["negative"]
                assert total(group, "pair_hits") == s["failed_pairs"]
        base, = get("record")
        for pop in ("all","kept","lag"):
            free = get(pop+".free")
            n = free[0]["size"]
            if pop == "all":
                assert n == base["roots"]
            if pop == "kept":
                assert n == base["kept"]
            for r in free:
                assert r["size"] == n and float(r["bound"]) <= r["arcs"]+1e-6
            # Separate DP over all assignments to subsets checks the
            # optimal fixed order cost, independent of the order search.
            contexts = {r["chosen"]:r for r in get(pop+".contexts")}
            assert set(contexts) == set(range(31))
            dp = {31:0}
            for mask in reversed(range(31)):
                r = contexts[mask]
                assert 1 <= r["residuals"] <= r["prefixes"] <= n
                dp[mask] = min(r[f"arcs{j}"]+dp[mask | (1<<j)] for j in range(5) if not mask & (1<<j))
            assert dp[0] == free[0]["arcs"]
            if pop != "kept":
                for r in get(pop+".mobility"):
                    assert r["sites"] == (base["kept"]-base["capped"] if r["positive"] else n)
                    assert 1 <= r["components"] <= r["sites"]
                    assert 1 <= r["largest"] <= 1+r["sites"]-r["components"]
            if pop != "all":
                for r in get(pop+".rectangular"):
                    assert r["count"] == n
                    if r["mode"] == 2:
                        assert r["extra_all"] == 0
                    else:
                        assert r["extra_test_before_correction"] <= r["extra_all"]
            for r in get(pop+".adaptive"):
                assert r["two"] <= r["one"] and r["limited"] <= r["possible"]
        for r in get("sections"):
            depth = r["h"]+5
            code = sum(min(3,(depth+7-i)//8) << (2*i) for i in range(8))
            assert r["paths"] == next(x["groups"] for x in get("all.skyline") if x["code"] == code)
        for r in get("covers"):
            assert r["terms"] == sum(r[f"n{i}"] for i in range(1,6))
            assert float(r["lower_terms"]) <= r["terms"]+1e-5
        for r in get("legal"):
            assert r["work"] == base["choices"] and r["adaptive_reads"] <= r["static_reads"]
        for r in get("subsets"):
            assert r["mask"].bit_count() == r["k"]
        assert len(get("pure")) > 0
    for r in tab["transfer"]:
        assert 0 <= r["positive"] <= r["n"]
        assert float(r["hit1"]) <= float(r["hit10"])+1e-7 <= float(r["hit50"])+2e-7
        assert float(r["hit50"]) <= r["positive"]+1e-6
    for series, eligible, positives in (("E20",6125411,16539), ("O21",121360,830), ("O25",420234,401)):
        rate = {}
        for name in ("path","product"):
            a = [r for r in tab["transfer"] if r["series"] == series and r["group"] == "path24"
                 and r["score"] == name and r["positive"]]
            assert total(a, "n") == eligible and total(a, "positive") == positives
            rate[name] = sum(float(r["hit10"]) for r in a)/positives
        assert rate["path"] > rate["product"]
    for x in tab["later"]:
        assert x["single_hit_families"] <= x["families_with_hit"] <= x["input_families"]
        assert x["single_work"] <= x["until_work"] <= x["work"]
    for x in tab["obligations"]:
        assert x["remaining"] == 1 and str(x["classes"]).split()[-1] == "1"
        match, = [r for r in tab["support"]
                  if r["case"] == x["case"] and r["test"] == x["test"] and r["chart"] == "bg"]
        assert match["live"] == x["live"] and match["after_substitution"] == 1
    assert len(tab["obligations"]) == 14 and len(tab["ship"]) == 2392
    assert all(r["cycles"] > 0 for r in tab["ship"])
    assert sum(r["cases"] for r in tab["price_check"]) == 17668020
    assert [r["contains_220"] for r in tab["nonmonotone"]] == [1,0]

def check_rank(tab):
    def ceil(n,m):
        return (n+m-1)//m

    def optimum(d, values):
        # Explicitly visit 120 or 5040 orders, independent of bottleneck.py.
        def visit(mask):
            if mask == (1<<d)-1:
                return 0
            here = 0 if not mask else values[mask if mask.bit_count()<=d//2 else ((1<<d)-1)^mask]
            rest = min(visit(mask | (1<<j)) for j in range(d) if not (mask >> j)&1)
            return max(here,rest)
        return visit(0)

    for z in tab["block_check"]:
        m = z["rows"]*z["cols"]
        assert z["relations"]+1 == z["answers"] == 1<<m
        assert z["pairs"] == ((1<<m)-1)*(1<<m)
        assert z["budgets"] == sum(math.comb(m,n)*n*(m-n+1) for n in range(1,m+1))
        assert z["lower_tight"]+z["upper_tight"]-z["both_tight"] <= z["budgets"]

    scale,unit = 8192,1<<40
    thin = indexed(tab["thin"],"family","population","kind","drop")
    assert len(thin)==48
    allcuts = {}
    counted=0
    for f in "AB":
        base,=tab[f+".record"]
        for pop in ("all","lag","kept"):
            path = f+"."+pop
            source = tab[path+".blocks"]
            mass = grouped(tab[path+".weights"],"kind","cut","method")
            contexts = indexed(tab[path+".contexts"],"chosen")
            assert len(source)==117*9
            assert len(indexed(source,"kind","cut","drop","add"))==len(source)
            assert len(grouped(source,"kind","cut"))==117
            for r in source:
                k,x,n,d,a = (r[col] for col in ("kind","cut","n","drop","add"))
                assert n==tab[path+".free"][0]["size"] and r["family"]==f and r["population"]==pop
                assert r["row_types"]<=r["rows"]<=n and r["col_types"]<=r["cols"]<=n
                assert max(r["row_types"],r["col_types"])<=r["links"]<=n
                if k=="word":
                    assert (r["rows"],r["cols"])==(contexts[x,]["prefixes"],contexts[31^x,]["prefixes"])
                    assert (r["row_types"],r["col_types"])==(contexts[x,]["residuals"],contexts[31^x,]["residuals"])
                assert 1<=r["real"]<=r["lower"]<=r["upper"]<=min(r["row_types"],r["col_types"])
                drop,add=r["miss"],r["extra"]
                assert drop==n*d//100 and add==n*a//100
                assert r["omitted"]<=drop and r["spurious"]<=add
                assert r["lower"]==max(r["private"],r["fractional"],r["diagonal"])
                assert r["real"]==max(1,r["diagonal"],r["private"] if not add else 0)
                for threshold, value, res in (("price","value","fractional"),("threshold","mass","diagonal")):
                    t=r[threshold]
                    if t:
                        loss = ceil(unit*(drop+add),t)
                        assert r[res]==ceil(r[value]-loss,unit)
                    else:
                        assert r[res]==r[value]==0
                if r["method"]=="nonempty":
                    assert r["private"]==1
                else:
                    c=r["cap"]
                    assert r["private"]==ceil(r["gain"]-scale**2*add,c*c)
                    assert r["private"]<=r["blocks"]<=r["area"]<=n
                    data=mass.get((k,x,r["method"]))
                    if data:
                        counted+=1
                        hist=sorted((v["area"],v["multiplicity"]) for v in data)
                        assert sum(w*z for w,z in hist)==r["area"] and sum(z for w,z in hist)==r["blocks"]
                        cost = 0
                        gone = 0
                        left = drop
                        for w,z in hist:
                            removed = min(z,ceil(left,w) if add else left//w)
                            gone += removed
                            left = max(0,left-removed*w)
                            b = min(c,math.isqrt(scale**2*w))
                            cost += (z-removed)*b*(2*c-b)
                        assert r["ignored"]==gone and r["gain"]==cost
                allcuts[f,pop,k,x,d,a]=r
            for key in ("word","basis"):
                for pct in (0,1,10,50):
                    r = thin[f,pop,key,pct]
                    assert r["n"]==tab[path+".free"][0]["size"]
                    assert r["kept"]==base["kept"] and r["confirmed"]==base["kept"]-base["capped"]
                    if pop=="all":
                        assert r["work"]==base["choices"] and r["probed"]==base["roots"]
                    assert 0<=r["lost_work"]<=r["work"]
                    assert 0<=r["lost_confirmed"]<=r["lost_kept"]<=r["lost_probed"]<=r["lost"]
                    assert r["paths"]+r["lost"]==r["n"] and r["peak"]<=r["width"]
                    assert r["lost"]<=r["union_bound"]<=r["n"]*pct//100<r["previous"]
                    assert r["lost_reference"]<=r["reference"]==(f=="A")
                    assert sorted(r["order"].replace("|",""))==list("01234" if key=="word" else "0123456")
    assert counted>200
    limits = indexed(tab["bottleneck"],"family","population","kind","drop","add")
    assert len(limits)==108
    for (f,pop,k,pct,extra),r in limits.items():
        d = 5 if k=="word" else 7
        assert r["orders"]==math.factorial(d)
        for field in ("real","lower","private"):
            prices = {m:allcuts[f,pop,k,m,pct,extra][field] for m in range(1,1<<d) if m.bit_count()<=d//2}
            assert optimum(d,prices)==r[field]
        t = thin[f,pop,k,pct]
        assert r["lower"]<=r["upper"]==t["peak"] and r["actual_order"]==t["order"]
    assert len(tab["spectrum"])==702 and len(tab["spectrum_orders"])==12
    for r in tab["spectrum"]:
        b = allcuts[r["family"],"kept",r["kind"],r["cut"],r["drop"],0]
        assert b["n"]==r["n"] and 1<=r["components"]<=b["upper"]+b["miss"]
        assert 0<=r["ppm1"]<=r["ppm16"]<=r["ppm128"]<=r["ppm1024"]<=10**6
        assert 1<=r["low"]<=r["high"] and r["low"]<=b["upper"] and r["high"]>=b["real"]
    for r in tab["spectrum_orders"]:
        f,k,pct = r["family"],r["kind"],r["drop"]
        for field in ("low","high"):
            tbl = {z["cut"]:z[field] for z in tab["spectrum"] if (z["family"],z["kind"],z["drop"])==(f,k,pct)}
            assert optimum(5 if k=="word" else 7,tbl)==r[field]
    print("Verified",len(allcuts),"interface bounds,",counted,"weight certificates and",len(thin),"pruned diagrams")


def check_lineage(tab):
    paths = grouped(tab["lineage"],"series")
    cuts = grouped(tab["priority"],"series","policy")
    outcomes = indexed(tab["cascade"],"series","policy","percent","mode")
    for (name,), series in paths.items():
        assert series[0]["linked"] == 0
        for x,y in zip(series,series[1:]):
            assert x["end"] < y["band"] and y["parents"] <= x["tips"]
            assert y["parents"] <= y["linked"] <= y["tips"] <= y["records"]
            if name!="O25":
                assert y["linked"] == y["tips"] and y["nested"] == x["nested"] == 0
                assert x["final_links"] == y["final_links"] == series[-1]["tips"]
        assert series[-1]["reference"] == int(name=="E20")
    assert len(cuts) == 52 and len(outcomes) == 1092
    for (name,policy), steps in cuts.items():
        series = paths[name,]
        assert len(steps)+1 == len(series)
        ref = 0
        for z,x,y in zip(steps,series,series[1:]):
            assert z["band"] == x["band"] and z["tips"] == x["tips"]
            assert z["reachable"] <= z["next"] == y["tips"]
            assert 0 < float(z["min_frac"]) <= float(z["half_frac"]) <= 2
            if name=="E20":
                ref = max(ref,float(z["ref_local"]))
                assert ref == float(z["ref_through"])
        for pct in (1,5,10,20,25,33,50,67,75,90,95,99,100):
            a = outcomes[name,policy,pct,"fixed"]
            b = a if name=="O21" else outcomes[name,policy,pct,"refill"]
            assert a["final"] == b["final"] == series[-1]["tips"]
            assert a["tips"] == b["tips"] == total(series[:-1],"tips")
            assert a["taken"] <= b["taken"] <= sum(x["tips"]*pct//100 for x in series[:-1])
            assert a["eligible"] <= b["eligible"] <= a["final"]
            assert a["reference"] <= b["reference"] <= series[-1]["reference"]
            assert (a["eligible"]>0) == (pct/100>=float(steps[-1]["min_frac"]))
            assert (2*a["eligible"]>=a["final"]) == (pct/100>=float(steps[-1]["half_frac"]))
            if name=="E20":
                assert a["reference"] == (pct/100>=ref)
            if pct==100:
                assert a["eligible"]==a["final"] and a["eligible"]==steps[-1]["reachable"]
    for r in tab["ties"]:
        item = outcomes[tuple(r[k] for k in ("series","policy","percent","mode"))]
        assert r["certain"] <= item["eligible"] <= r["possible"] <= r["final"]
        assert r["ref_certain"] <= item["reference"] <= r["ref_possible"]
        assert r["parents_certain"] <= r["parents_possible"] <= r["parents"]
        if r["percent"] == 100:
            assert r["certain"] == r["final"] and r["parents_certain"] == r["parents"]
    for r in tab["concentration"]:
        x, = [q for q in paths[r["series"],] if q["band"]==r["band"]]
        assert r["productive"]==x["final_parents"] and r["final"]==x["final_links"]
        assert r["reference"]<=r["largest"]<=r["final"]
        assert r["largest"]**2 <= r["sum_squares"] <= r["largest"]*r["final"]
        assert r["sum_squares"]*r["productive"] >= r["final"]**2
    print("Reconciled", len(outcomes), "repeated selection tests and", len(tab["ties"]), "tie bounds")


def check_archives(tab):
    manifest = {}
    for line in SOURCES.read_text().splitlines():
        if line and not line.startswith("#"):
            name, tag, p, k, _, _, _, _ = line.split()
            manifest[name,tag] = int(p)-int(k)
    assert len(manifest) == 21
    packed = grouped(tab["packing"], "series","tag")
    enc = indexed(tab["predictive"], "series","tag","mode")
    files = indexed(tab["archive"], "series","tag","mode")
    controls = grouped(tab["generic"], "series","tag")
    probes = indexed(tab["rebuild"], "series","tag","mode")
    hints = grouped(tab["semantic"], "series","tag","mode")
    sampled = indexed(tab["conditional"], "series","tag","basis")
    fresh = indexed(tab["residue"], "series","tag","basis")
    assert len(files) == len(enc) == len(hints) == len(manifest)*3
    assert len(probes) == len(files)+6
    for tag, d in manifest.items():
        group = packed[tag]
        assert len(group) == 7
        header = group[0]
        n, v = header["records"], header["values"]
        for r in group:
            assert r["lists"] == d*n == sum(r[k] for k in "raw reuse compact implicit".split())
            assert r["values"] == v and r["literal_fallback"] == 0
            assert r["estimate"]-r["packed"] == r["bytes"]-r["payload"]
            assert r["kept_rows"] <= r["history"]+r["bound"]
        for m in ("copy","incoming","ring"):
            e, a = enc[tag+(m,)], files[tag+(m,)]
            assert n == e["records"] == a["records"]
            assert header["bytes"] == a["restored"] == a["original"] == e["bytes"]
            assert a["blocks"] == header["blocks"]
            assert a["compressed"] == e["estimate"]+24
            assert e["packed"]*8 >= e["history_bits"]+e["domain_bits"] > e["packed"]*8-a["blocks"]*64
            assert e["estimate"]-e["packed"] == e["bytes"]-e["payload"]
            assert sum(e[k] for k in ("literal","reused","predicted","mask")) == n*d
        assert len(controls[tag]) == 15
        for x in controls[tag]:
            key = x["input"]
            assert x["chunks"] == (header["blocks"] if key=="block" else 1)
            assert x["before"] == (header["bytes"] if key in ("block","file") else files[tag+(key,)]["compressed"])
        for name in ("inverse","conditional","fixed","incoming","restart","cheap_fixed"):
            x = sampled[tag+(name,)]
            assert x["records"]*d == x["lists"]
            assert x["missing"] == 0 and x["values"]+x["extra"] == x["predicted"]
            if name in ("fixed","cheap_fixed"):
                y = fresh[tag+("fresh",)]
                assert x["predicted"] == y["fresh_values"] and x["extra"] == y["extra"]
                assert x["equal_records"] == y["equal_records"] and x["equal_lists"] == y["equal_lists"]
            if name == "conditional":
                assert x["extra"] == fresh[tag+("fresh",)]["mandatory"]
        for mode in ("standard","scaled","delayed"):
            p = probes[tag+(mode,)]
            s = hints[tag+(mode,)]
            assert p["old"] == v and p["records"] == n == total(s, "records")
            assert len(s) == 3 and all(not r["lost"] and not r["fallback"] for r in s)
            assert total(s,"empty") == p["empty"] == s[0]["empty"]
            assert total(s,"predicted") == v-p["missing"]+p["extra"]
            assert total(s,"extra") == p["extra"]
            assert total(s,"cut") == n-p["subset"]
            assert total(s,"checked_steps") <= header["bound"]
            assert all(r["file_history_bits"] == enc[tag+("copy",)]["history_bits"] for r in s)
    for key, r in fresh.items():
        base = fresh[key[:2]+("archive",)]
        assert r["values"]+r["missing"] == base["values"]+r["extra"]
        assert r["first"]+r["missing_first"] == base["first"]+r["extra_first"]
        assert r["superset"]+r["inside"] <= r["records"]+r["equal_records"]
        assert r["cyclic_records"] <= r["additional_upper"] <= r["cyclic_values"]
        assert r["mandatory"]+r["additional_upper"] <= r["fresh_values"]-base["values"]
        if key[2] == "joint":
            assert r["values"] <= fresh[key[:2]+("arc",)]["values"]
            assert not r["empty"]
    for f in "AB":
        root, = tab[f+".record"]
        tests = grouped((x for x in tab["difference"] if x["family"] == f), "mode")
        assert len(tests) == 12
        for mode, group in tests.items():
            assert total(group, "records") == root["roots"] and total(group,"old") == root["choices"]
            assert all(x["exact"]+x["unknown"] == x["records"] for x in group)
            assert all(x["upper"] >= x["common_choices"] >= x["same_subtree_choices"] for x in group)
            if mode == (31,):
                assert not total(group,"changed") and total(group,"upper") == root["choices"]
            if mode == (-1,):
                r = probes[f,"T","standard"]
                assert total(group,"changed") == r["records"]-r["equal"]
                assert total(group,"empty") == r["empty"]
                assert total(group,"witnessed") == root["kept"]-root["capped"]
                assert total(group,"unknown") == root["capped"]+(f=="B")
        assert probes[f,"T","standard"]["old"] == tab[f+".levels"][0]["list_entries"]
    standard = [x for x in probes.values() if x["mode"] == "standard"]
    assert total(standard, "old") == 1061591620 and total(standard,"records") == 21470109
    assert total(standard, "missing") == 93693660 and total(standard, "extra") == 0
    for m in ("standard","scaled","delayed"):
        group = [x for x in tab["semantic"] if x["mode"] == m]
        assert total(group,"checked_steps") == 318718461
    print("Reconciled", len(files), "lossless round trips and", len(standard), "reconstruction populations")


def load(directory):
    data = {}
    for path in sorted(directory.glob("*.csv")):
        rows = text_rows(path)
        fields = next(rows)
        parsed = []
        for values in rows:
            r = {}
            for field, s in zip(fields, values):
                if field in TIMES:
                    assert math.isfinite(float(s)) and float(s) >= 0
                r[field] = int(s) if field not in ("q","order") and s.removeprefix("-").isdigit() else s
            parsed.append(r)
        assert parsed, path
        data[path.stem] = parsed
    return data


def main(directory, reference=None):
    if not __debug__:
        sys.exit("Run without -O. Verification uses assertions.")
    tab = load(directory)
    check_schedules(tab)
    check_traces(tab)
    check_families(tab)
    check_orders(directory, tab)
    check_archives(tab)
    check_lineage(tab)
    check_rank(tab)
    import verify_mass
    verify_mass.check(tab)
    import verify_volume
    verify_volume.check(tab)
    import verify_turns
    verify_turns.check(tab)
    import explorer
    assert (directory/"explorer.html").read_text() == explorer.generate(directory)
    print("Verified embedded explorer data and template")
    if reference:
        compare(directory, reference)
        print("All non-timing fields match the reference tables")
    print("Checked", len(tab), "tables with", sum(map(len,tab.values())), "data rows")


if __name__ == "__main__":
    args = list(map(Path, sys.argv[1:])) or [REF]
    main(*args)
