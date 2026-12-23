"""Move the question from every child to existence in a prefix family.
Use only the recorded outcomes. No replay, no new continuations."""
import csv
from pathlib import Path
import sys
from data import arrays, np, TAGS

SOURCE=Path("experiments/frontier/search-results/engine/replay/next.csv")


def late(dst):
    with (dst/"retention.csv").open("w") as stream:
        writer=csv.writer(stream,lineterminator="\n")
        writer.writerow("family h mode policy groups live_groups open_groups empty_groups base compulsory "
                        "spent tried chosen confirmed_selected caps_selected exact_reference "
                        "reference_group cost_until_reference_group".split())
        for f in TAGS:
            trials,features,ref=arrays(f)
            a=trials["path"]
            n=len(a)
            index=np.arange(n,dtype=np.int32)
            # Length of the common prefix with the previous path.
            common=np.zeros(n,np.int8)
            for j in range(24):
                common[1:]+=((common[1:]==j)&(a[1:,j]==a[:-1,j]))
            confirmed=trials["kept"]>trials["cap"]
            maybe=trials["kept"]>0
            cost=trials["cost"].astype(np.int64)
            total=int(cost.sum())
            rng=np.random.default_rng(3108)
            random=rng.permutation(n)
            for h in [0,4,8,10,12,14,15,16,17,18,19,20,21,22,23,24]:
                starts=np.r_[0,np.flatnonzero(common[1:]<h)+1]
                counts=np.diff(np.r_[starts,n])
                parents=np.repeat(np.arange(len(starts),dtype=np.int32),counts)
                productive=np.logical_or.reduceat(confirmed,starts)
                active=np.logical_or.reduceat(maybe,starts)
                price=np.add.reduceat(cost,starts)
                empty=~active
                mandatory=price[empty].sum()
                meta=[len(starts),productive.sum(),(active & ~productive).sum(),empty.sum(),total,mandatory]
                for policy in ("lex","reverse","random","cycles","product","oracle"):
                    if policy=="lex":
                        order=index
                    elif policy=="reverse":
                        order=((np.r_[starts[1:],n]+starts-1)[parents]-index).astype(np.int32)
                    elif policy=="oracle":
                        order=None
                    else:
                        if h not in (12,16,19,22):
                            continue
                        score=random if policy=="random" else -features[policy].astype(np.int64)
                        order=np.lexsort((score,parents))
                    for label,predicate in (("possible",maybe),("confirmed",confirmed)):
                        if policy=="oracle":
                            winner_cost=np.minimum.reduceat(np.where(predicate,cost,1<<24),starts)
                            i=np.minimum.reduceat(np.where(predicate&(cost==winner_cost[parents]),index,n),starts)
                            hit=i<n
                            bill=np.where(hit,winner_cost,price)
                            trials_spent=np.where(hit,1,counts)
                            chosen=i[hit]
                        else:
                            begin=starts.copy()
                            finish=np.r_[starts[1:],n]
                            i=np.minimum.reduceat(np.where(predicate[order],index,n),starts)
                            hit=i<n
                            chosen=order[i[hit]]
                            upto=np.minimum(i+1,finish)
                            c=np.r_[0,cost[order].cumsum()]
                            bill=c[upto]-c[begin]
                            trials_spent=upto-begin
                        assert np.all(hit==(active if label=="possible" else productive))
                        assert np.all(bill<=price) and bill.sum()>=mandatory
                        if ref.any():
                            r=parents[np.flatnonzero(ref)[0]]
                            found=[int(ref[chosen].any()),int(hit[r]),bill[:r+1].sum()]
                        else:
                            found=["","",""]
                        writer.writerow([f,h,label,policy,*meta,bill.sum(),trials_spent.sum(),len(chosen),
                                         confirmed[chosen].sum(),trials["cap"][chosen].sum(),*found])


def paired(dst):
    by={}
    with SOURCE.open() as stream:
        for row in csv.DictReader(stream):
            name=row.pop("sample")
            r={k:int(x) for k,x in row.items()}
            by.setdefault(name,{}).setdefault((r["part"],r["parent"]),[]).append(r)
    with (dst/"later.csv").open("w") as stream:
        writer=csv.writer(stream,lineterminator="\n")
        writer.writerow("sample policy input_families families_with_hit children work outputs "
                        "single_hit_families single_outputs single_work "
                        "until_count until_work until_outputs".split())
        for name,groups in by.items():
            for policy in ("first","last","all_rows","own_probe","proof","next_rows","remaining","oracle"):
                total=np.zeros(10,np.int64)
                for xs in groups.values():
                    assert len(xs)==xs[0]["family"]
                    def verified(r):
                        return r["out"]-r["capped"]
                    if policy=="first":
                        rows=xs
                    elif policy=="last":
                        rows=list(reversed(xs))
                    elif policy=="oracle":
                        rows=sorted(xs,key=lambda r:(not verified(r),r["choices"]))
                    else:
                        rows=sorted(xs,key=lambda r:-r[policy])
                    pos=[j for j,r in enumerate(rows) if verified(r)]
                    seen=rows[:pos[0]+1] if pos else rows
                    def amount(a):
                        return sum(x["choices"] for x in a)
                    total += [int(bool(pos)),len(xs),amount(xs),sum(map(verified,xs)),
                              int(verified(rows[0])>0),verified(rows[0]),rows[0]["choices"],
                              len(seen),amount(seen),sum(map(verified,seen))]
                writer.writerow([name,policy,len(groups),*total])


if __name__=="__main__":
    paired(Path(sys.argv[1]))
    late(Path(sys.argv[1]))
