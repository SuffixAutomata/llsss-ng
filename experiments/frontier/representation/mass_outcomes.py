"""Sum probability over archived paths. Other branches are never visited."""
import csv
import sys
from pathlib import Path
from data import np, ROOT, TAGS, arrays


def write(directory):
    with (directory/"mass_prefix.csv").open() as stream:
        source = list(csv.DictReader(stream))
    methods = [x["policy"] for x in source if x["family"]=="A" and x["h"]=="0"]
    with (directory/"mass_outcomes.csv").open("w") as stream:
        table = csv.writer(stream,lineterminator="\n")
        table.writerow("family policy p_trial p_hit p_cap conditional exposure effective peak "
                       "min_steps mean_probe lower upper p_ship rank_ship lexical_rank lexical_probes".split())
        for family in TAGS:
            t, _, ref = arrays(family)
            weights = np.memmap(ROOT/(family+".mass"),mode="r",dtype="<f8").reshape(len(t),len(methods))
            positive = t["kept"]>t["cap"]
            cap = t["cap"]>0
            lexical = int(np.flatnonzero(ref)[0])+1 if ref.any() else None
            probes = int(t["cost"][:lexical].sum()) if lexical else None
            for i,m in enumerate(methods):
                paths = np.ascontiguousarray(weights[:,i])
                assert np.all(paths>0) and np.all(paths<=1)
                reach = [float(x["mass"]) for x in source if x["family"]==family and x["policy"]==m]
                assert len(reach)==25 and abs(paths.sum()-reach[-1])<1e-10
                success = paths[positive]
                p = success.sum()
                bill = (paths*t["cost"]).sum()
                low = sum(reach[:-1])
                known = paths[ref]
                table.writerow([family,m,paths.sum(),p,paths[cap].sum(),p/paths.sum(),
                                -np.log2(success).mean(),p*p/np.square(success).sum(),success.max()/p,
                                low,bill,(low+bill)/p,(24+bill)/p,
                                float(known[0]) if len(known) else "",
                                int((paths>=known[0]).sum()) if len(known) else "",lexical,probes])


if __name__=="__main__":
    write(Path(sys.argv[1]))
