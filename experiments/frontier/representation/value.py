"""Price several scores using measured work in the small archived replays."""
import csv
import hashlib
from pathlib import Path
import sys
import math
import numpy as np
from ranking import rank
from transfer import mid

FRONTIER = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(FRONTIER))
from replay_families import born_or_alive, FULL
from replay_policy import records

RESULT = FRONTIER / "search-results/engine/replay"
INPUT = Path("benchmarks/frontier/even20")


def load(basename):
    with (RESULT/(basename+".csv")).open() as file:
        for row in csv.DictReader(file):
            yield row.pop("sample"), {k:int(v) for k,v in row.items()}


def physical(path, bound):
    a = path[-16:] + bound
    bits = []
    for j in range(16, min(40,len(a)-1)):
        possible = FULL
        for x, mask in enumerate(born_or_alive(a[j-16], a[j-8])):
            possible &= mask if a[j-5] >> x & 1 else ~mask
        assert possible >> a[j] & 1
        bits.append(round(64*math.log2(possible.bit_count())))
    return len(bits), sum(bits)/max(1,len(bits))


def match():
    """Attach only by sample, partition and local record number."""
    result = {}
    for s, r in load("consistency"):
        key = s,r["part"],r["record"]
        assert key not in result
        result[key] = dict(first=r["trials"], n=0, work=0, confirmed=0, caps=0, full8=r["exact"])
    for s, r in load("next"):
        a = result[s, r["part"], r["parent"]]
        assert a["first"] == r["family_probes"]
        a["n"] += 1
        a["work"] += r["choices"]
        a["confirmed"] += r["out"]-r["capped"]
        a["caps"] += r["capped"]
    dims = {"A":512, "B":2048, "C":1024}
    expected = {name:checksum for checksum,name in
                (line.split() for line in (RESULT/"inputs.sha256").read_text().splitlines())}
    saved = {s:[] for s in dims}
    for s, r in load("families"):
        a = result.pop((s,r["part"],r["record"]))
        assert a["n"] == r["d8p16_count"]
        a["band"] = r["band_allowed"]
        a["eligible"] = r["eligible"]
        a["d0"] = r["next_rows"]
        a["proof"] = r["proof"]
        name = f"{dims[s]}-{r['part']}.frontier"
        if not r["record"]:
            path = INPUT/name
            assert hashlib.sha256(path.read_bytes()).hexdigest() == expected.pop(name)
            packed = list(records(path))
        path, bound, lists = packed[r["record"]]
        assert len(path)==r["h"] and len(bound)==a["proof"] and len(lists[0])==a["d0"]
        a["length"], a["path"] = physical(path, bound)
        a["volume"] = math.prod(map(len,lists))
        saved[s].append(a)
    assert not expected and not result
    return saved


def write(dest):
    writer = csv.writer(dest,lineterminator="\n")
    writer.writerow("sample score top n first work confirmed caps productive "
                    "kept_first kept_work kept_confirmed kept_caps kept_productive".split())
    for sample, series in match().items():
        cols = {k:np.array([a[k] for a in series]) for k in series[0]}
        measurable = cols["length"] >= 8
        path = mid(cols["volume"])
        path[measurable] = mid(cols["path"][measurable])
        target = [cols[k] for k in ("first","work","confirmed","caps")] + [cols["confirmed"]>0]
        # first and full8 are retrospective comparators. full8 is the
        # exact count from the complete third-period consistency study.
        for label in ("volume","path","band","eligible","d0","first","full8","proof","n"):
            val = path if label=="path" else cols[label]
            fractions = (.01,.1,.5)
            _, inclusion = rank(val, np.arange(len(series)),fractions)
            for k,z in zip(fractions,inclusion):
                writer.writerow([sample,label,k,len(series),*[v.sum() for v in target],
                                 *[np.dot(z,v) for v in target]])


if __name__ == "__main__":
    with (Path(sys.argv[1])/"value.csv").open("w") as output:
        write(output)
