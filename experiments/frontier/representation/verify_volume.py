"""Compare archive rankings, the 64-row observations and the linked rosters."""
from fractions import Fraction
from itertools import product
from math import isclose
import random
import statistics

from moments import combine, independent, leaf
from verify_mass import groups, close, UNIT


def indexed(rows,*fields):
    d={tuple(r[k] for k in fields):r for r in rows}
    assert len(d)==len(rows)
    return d


def check_motion(tab):
    old=indexed(tab["transfer"],"series","depth","group","score")
    series=groups(tab["lineage"],"series")
    ranks=groups(tab["motion"],"series","depth","group")
    assert len(ranks)==len({x[:3] for x in old})
    for r in tab["mass_archive"]:
        f=r["series"]
        assert r["records"]==sum(z["tips"] for z in series[f,])
        assert r["stride"]==1 and r["scale"]==4096 and r["stopped"]==0
        assert 0<r["nonzero"]<r["tested"]==32768
        assert 0<r["volumes"]<=143*r["scale"]*r["records"]
        assert (r["records"]-r["shorter"])*24<=r["steps"]<=24*r["records"]-r["shorter"]
    assert sum(r["steps"] for r in tab["mass_archive"])==216986712
    for (f,h,g),rows in ranks.items():
        reference=old[f,h,g,"product"]
        assert len(rows)==len({r["score"] for r in rows})==(17 if g.startswith("path") else 5)
        for r in rows:
            n=r["positive"]
            assert all(r[key]==reference[key] for key in ("n","positive","families"))
            for suffix,cap in (("",n),("_family",r["families"])):
                a,b,c=(float(r["hit"+p+suffix]) for p in ("1","10","50"))
                assert 0<=a<=b+1e-8<=c+2e-8<=cap+3e-8
            if r["score"]=="product" or (g=="path24" and r["score"]=="inverse"):
                control=old[f,h,g,"product" if r["score"]=="product" else "path"]
                for k,v in control.items():
                    if k!="score" and v!=r[k]:
                        assert close(v,r[k]),(f,h,g,k,v,r[k])
        if g.startswith("path"):
            low=next(r for r in rows if r["score"]=="probability")
            high=next(r for r in rows if r["score"]=="surprise")
            assert close(float(low["hit50"])+float(high["hit50"]),n)
            if low["ref_rank"]!="":
                assert close(float(low["ref_rank"])+float(high["ref_rank"]),1)


def check_observed(tab):
    coverage=indexed(tab["descendant"],"series","group","h","policy","b")
    seen=groups(tab["descendant"],"series","group","h","policy")
    assert len(seen)==3*3*3*7
    for (f,g,h,policy),rows in seen.items():
        assert [r["b"] for r in rows]==list(range(25))
        for j,r in enumerate(rows):
            ref=coverage[f,g,h,"equal",0]
            assert all(r[k]==ref[k] for k in ("prefixes","roots","families","matched","available"))
            assert 0<=r["overlap"]<=r["matched"]<=r["available"]<=r["roots"]
            assert r["overlap"]<=r["selected"]<=r["roots"]
            assert r["selected"]<=r["kept"]<=r["prefixes"]
            assert float(r["weight"])<=r["families"]+1e-7
            if j:
                assert all(rows[j-1][k]<=r[k] for k in ("kept","selected","overlap"))
            if h>8:
                assert coverage[f,g,h-8,policy,j]["selected"]>=r["selected"]
            better={"equal_all":"equal","count_all":"count","count":"blocks","square":"steep"}.get(policy)
            if better:
                a=coverage[f,g,h,better,j]
                assert a["selected"]>=r["selected"] and a["kept"]>=r["kept"]
                if h==8 and better in ("blocks","steep"):
                    assert a["kept"]==r["kept"]
    paths=groups(tab["lineage"],"series")
    for f, in paths:
        r=coverage[f,"all",8,"count",0]
        if f!="O25":
            assert r["roots"]==sum(a["parents"] for a in paths[f,])
        assert r["roots"]-r["available"]==coverage[f,"short",8,"count",0]["roots"]
        a=coverage[f,"path24",24,"count",0]
        assert a["roots"]==coverage[f,"all",24,"count",0]["available"]
        assert a["roots"]==sum(x["positive"] for x in tab["motion"]
                               if (x["series"],x["group"],x["score"])==(f,"path24","volume"))
    assert sum(coverage[f,"all",8,"count",0]["roots"] for f, in paths)==20966
    grid=indexed(tab["grid_tips"],"series","group","h","policy","b")
    assert len(grid)==3*3*3*3*25
    for key,v in grid.items():
        r=coverage[key]
        assert v["roots"]==r["roots"] and v["prefixes"]==r["prefixes"]
        d=v["step"]
        assert d==UNIT>>v["b"]
        assert v["always"]-v["extra"]==r["selected"]
        assert v["always"]<=v["selected"]<=v["roots"]
        assert v["always"]*d<=v["mean_selected"]<=v["roots"]*d
        assert max(v["selected"],r["kept"])<=v["kept"]<=v["prefixes"]
        assert max(v["mean_selected"],r["kept"]*d)<=v["mean_kept"]<=v["prefixes"]*d
        if v["b"]:
            old=grid[(*key[:-1],v["b"]-1)]
            assert v["selected"]>=old["selected"] and v["kept"]>=old["kept"]
            assert v["always"]>=old["always"] and v["mean_selected"]*2>=old["mean_selected"]
    return coverage


def check_paths(tab,observed):
    paths=groups(tab["lineage"],"series")
    route=indexed(tab["routes"],"series","h","policy","b","band")
    profile=groups(tab["routes"],"series","h","policy","b")
    assert len(profile)==2*3*7*25
    for (f,h,t,b),rows in profile.items():
        stages=paths[f,]
        assert len(rows)==len(stages)-1
        r=observed[f,"all",24,t,b]
        assert sum(x["routes24"] for x in rows)==r["prefixes"]
        last=stages[-1]["tips"]
        peak=0
        for i,row in enumerate(rows):
            u=stages[-2-i]
            assert row["band"]==u["band"] and row["final"]==stages[-1]["tips"]
            assert row["children"]==stages[-1-i]["tips"]
            assert row["through"]<=last
            last=row["through"]
            assert row["selected"]<=row["children"] and row["routes24"]<=row["children"]
            if not i:
                assert row["through"]==row["selected"] and row["matched"]==row["through_hint"]
            if f=="E20":
                peak=max(peak,row["ref_step"])
                assert peak==row["ref_total"]<=25
                assert (peak>b or last>0) and (peak<=b or last<row["final"])
            if b:
                old=route[f,h,t,b-1,u["band"]]
                assert old["selected"]<=row["selected"] and old["through"]<=row["through"]
    prior=indexed(tab["cascade"],"series","policy","percent","mode")
    costs=indexed(tab["priority"],"series","policy","band")
    ranking=indexed(tab["nominate"],"series","policy","band")
    other={"product":"product","path":"path","max_path":"max_a16"}
    for (f,t,h),r in ranking.items():
        if f=="E20":
            assert 1<=r["ref_cost"]<=r["tips"]
            if t in other:
                assert close(r["ref_cost"]/r["tips"],costs[f,other[t],h]["ref_local"])
    tests=indexed(tab["passage"],"series","policy","route","percent","mode")
    assert len(tests)==567 and len(ranking)==72
    for key,t in tests.items():
        f,policy,mode,pct,fill=key
        stages=paths[f,]
        assert t["final"]==stages[-1]["tips"] and t["tips"]==sum(x["tips"] for x in stages[:-1])
        assert t["taken"]<=sum(x["tips"]*pct//100 for x in stages[:-1])
        assert t["reference"]<=t["parents"]<=min(stages[-1]["parents"],t["eligible"])
        if fill=="refill":
            fixed=tests[f,policy,mode,pct,"fixed"]
            assert all(t[k]>=fixed[k] for k in ("taken","eligible","reference","parents"))
        if mode=="open":
            n=t["final"]
            if policy in other:
                ref=prior[f,other[policy],pct,fill]
                assert all(ref[k]==t[k] for k in ("tips","taken","eligible","reference"))
            kept=f=="E20"
        else:
            h,k=(8,"count") if mode=="first8" else (24,"blocks")
            last=route[f,h,k,10,stages[0]["band"]]
            n=last["through"]
            kept=f=="E20" and last["ref_total"]<=10
        assert t["eligible"]<=n
        if pct==100:
            assert t["eligible"]==n and t["reference"]==kept
        if fill=="fixed":
            ship=kept and all(ranking[f,policy,x["band"]]["ref_cost"]<=x["tips"]*pct//100
                               for x in stages[:-1])
            assert t["reference"]==ship
            if mode!="open":
                assert t["eligible"]<=tests[f,policy,"open",pct,fill]["eligible"]
    archive=indexed(tab["grid_archive"],"series","h","policy","b")
    assert len(archive)==450
    for key,r in archive.items():
        f,h,t,b=key
        other=profile[key][-1]
        assert r["guaranteed"]==other["through"]
        mean=float(r["mean"])
        sd=float(r["sd"])
        chance=float(r["chance"])
        assert r["guaranteed"]<=r["minimum"]<=r["fixed"]<=r["maximum"]<=r["final"]
        assert r["minimum"]-1e-6<=mean<=r["maximum"]+1e-6
        assert 0<=sd<=(r["maximum"]-r["minimum"])*.5+1e-5
        assert float(bool(r["minimum"]))<=chance<=min(1.,mean+1e-7)
        if f=="E20":
            assert r["ref_guaranteed"]==(other["ref_total"]<=b)
            assert r["ref_guaranteed"]<=r["ref_fixed"]<=1
            assert r["ref_guaranteed"]<=float(r["ref_chance"])<=chance+1e-7
        if b:
            a=archive[f,h,t,b-1]
            assert all(a[k]<=r[k] for k in ("minimum","maximum","guaranteed","fixed"))
            assert float(a["mean"])<=mean+1e-7 and float(a["chance"])<=chance+1e-7
            if f=="E20":
                assert a["ref_fixed"]<=r["ref_fixed"] and float(a["ref_chance"])<=float(r["ref_chance"])
        if h>8:
            a=archive[f,h-8,t,b]
            assert all(a[k]>=r[k] for k in ("minimum","maximum","guaranteed","fixed"))
            assert float(a["mean"])>=mean-1e-7 and float(a["chance"])>=chance-1e-7


def check_grid(tab):
    # Compact C++ oracle, derived loop sizes and cross-price checks.
    cases=indexed(tab["grid_check"],"kind","width")
    assert len(cases)==14
    for i in range(7):
        r=cases["interval",i]
        n=1<<i
        assert r["cases"]==(n+1)*(n+2)//2
        assert r["offsets"]==r["cases"]*(2*n-1)
        assert r["tests"]==r["cases"]*((i+1)*n+2*n-1)
        if i<=4:
            r=cases["union",i]
            assert r["cases"]==1<<n and r["offsets"]==(1<<n)*(2*n-1)
            assert r["tests"]==(1<<n)*n*(i+1)
    run=cases["stream",7]
    assert run["offsets"]==256*(255+8) and run["tests"]==256*4**4
    assert cases["quotient",44]["offsets"]>30000
    trials=groups(tab["grid_tape"],"family","policy")
    assert len(trials)==6
    old=indexed(tab["mass_tickets"],"family","policy","cut")
    info=indexed(tab["mass_outcomes"],"family","policy")
    for (f,p),rows in trials.items():
        label={"equal":"uniform","count":"short","square":"square"}[p]
        root=tab[f+".record"][0]
        full=info[f,label]
        assert [r["b"] for r in rows]==list(range(25))
        known=upper=0
        for b,r in enumerate(rows):
            d=r["step"]
            assert d==UNIT>>b
            for key in ("trials","confirmed","ship"):
                field="reference" if key=="ship" else key
                assert r["guaranteed"+{"trials":"","confirmed":"_good","ship":"_ship"}[key]]<=r[field]
                assert r["mean_"+key]<=UNIT
            assert r["mean_confirmed"]+r["mean_caps"]<=r["mean_trials"]
            assert r["mean_known"]+r["mean_exits"]+r["mean_unseen"]<=24*UNIT
            assert r["mean_probes"]<=8192*r["mean_trials"]
            assert r["guaranteed_good"]*d<=r["mean_confirmed"]
            assert r["guaranteed"]*d<=r["mean_trials"]
            assert r["hit_phases"]<=min(d,r["mean_confirmed"])
            assert not r["guaranteed_good"] or r["hit_phases"]==d
            assert 0<=r["reference"]<=r["confirmed"]<=r["trials"]-r["caps"]
            assert r["probes"]<=r["trials"]*8192
            steps=r["known"]+r["exits"]
            known+=steps
            upper+=steps+r["unseen"]
            assert steps+r["unseen"]<=24<<b
            assert (known,upper)==(r["repeat_low"],r["repeat_high"])
            if p!="equal":
                base=old[f,label,"b"+str(b)]
                assert r["guaranteed"]==base["trials"] and r["guaranteed_good"]==base["confirmed"]
                assert r["guaranteed_ship"]==base["reference"]
                assert all(base[k]<=r[k] for k in ("known","exits","trials","confirmed","probes","priced"))
                if f=="A":
                    assert r["mean_ship"]==min(d,old[f,label,"ship"]["limit"])
            if b:
                prev=rows[b-1]
                assert all(r[k]>=prev[k] for k in
                           ("trials","known","exits","confirmed","probes","reference","caps","priced"))
                assert 2*r["hit_phases"]>=prev["hit_phases"]
            else:
                assert r["mean_confirmed"]==r["hit_phases"]
                for measure,metric,bound in (("trials","p_trial",root["roots"]),
                                              ("confirmed","p_hit",root["kept"]-root["capped"]),
                                              ("caps","p_cap",root["capped"]),
                                              ("probes","mean_probe",root["choices"])):
                    delta=float(full[metric])*UNIT-r["mean_"+measure]
                    # Compensate for the conversion of the independent
                    # floating sums to a 44-bit integer scale.
                    assert -1e-6*bound<=delta<24*bound+1


def check_moments():
    # Exhaust every triple of offsets on small synthetic two-stage
    # trees. Count even identical or entirely missing intervals.
    rng=random.Random(479)
    n=0
    for step in (1,2,4,8):
        for _ in range(32):
            phase=rng.randrange(step)
            def branches(count):
                return [(rng.randrange(4*step),rng.randrange(2*step)) for _ in range(count)]
            parent=branches(2)
            children=[branches(4),branches(3)]
            def picked(edge,r):
                lo,m=edge
                return any((lo+j)%step==r for j in range(m))
            model=[]
            brute=[]
            for i,c in enumerate(children):
                value=[j+1 for j in range(len(c))]
                model.append((*parent[i],combine([(*e,leaf(y)) for e,y in zip(c,value)],step,phase)))
                brute.append([sum(y for e,y in zip(c,value) if picked(e,r)) for r in range(step)])
            z=combine(model,step,phase)
            def outcome(r,a,b):
                return picked(parent[0],r)*brute[0][a]+picked(parent[1],r)*brute[1][b]
            values=[outcome(*x) for x in product(range(step),repeat=3)]
            n+=len(values)
            assert z.fixed==outcome(phase,phase,phase)
            assert (z.low,z.high)==(min(values),max(values))
            assert close(z.mean,Fraction(sum(values),len(values)))
            assert isclose(z.variance,statistics.pvariance(values),abs_tol=1e-10,rel_tol=1e-11)
            assert close(z.chance,Fraction(sum(k>0 for k in values),len(values)))
            pair=independent([z,z])
            assert close(pair.variance,2*z.variance) and close(pair.chance,1-(1-z.chance)**2)
    return n


def check(tab):
    check_motion(tab)
    observed=check_observed(tab)
    check_paths(tab,observed)
    print("Checked 20,966 archived tips with 64-row descendants and 567 joint priority tests")
    check_grid(tab)
    print("Reconciled 150 interval passes and 450 roster bounds against",check_moments(),"small offset cases")
