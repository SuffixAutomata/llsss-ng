"""Bound reuse of two pure side computations from archived CSV counts."""

import csv
import math
from pathlib import Path


ROOT = Path(__file__).resolve().parent.parent / "search-results"


def read(name):
    with (ROOT / (name + ".csv")).open() as stream:
        return list(csv.DictReader(stream))


def columns(row, names):
    return tuple(int(row[k]) for k in names.split())


def early(case):
    # These counts refer only to nonempty complete depth-eight families.
    rows = read(case + "/families")
    summary = {int(r["horizon"]): r for r in read(case + "/summary")}
    assert all(int(summary[d]["capped"]) == 0 for d in (4, 8))
    live, total = columns(summary[8], "live windows")
    assert (live, total) == tuple(sum(int(r[k]) for r in rows) for k in ("samples", "windows"))
    print(case, "nonempty families, windows", live, total)
    print("minimum-at-4  nonempty-at-8  center-saved  center-%  pilot-saved")
    for start in (1, 16, 32, 64, 256):
        selected = [r for r in rows if int(r["min4"]) >= start]
        n, w, center, pilot = (sum(int(r[k]) for r in selected)
                               for k in ("samples", "windows", "center", "pilot"))
        print(start, n, w-center, f"{100*(w-center)/total:.2f}", w-pilot)


def late(case):
    name = "fragments/" + case
    rows = [r for r in read(name + ".families") if r["cohort"] == "all" and r["d"] == "8"]
    bins = [columns(r, "min_size groups members") for r in rows]
    groups = sum(g for _, g, _ in bins)
    n = sum(m for _, _, m in bins)
    # Each saved policy optimizing a different score can supply the same
    # fixed geometry. Select by the actual shape, regardless of the score.
    costs = {columns(r, "paths arms pairs") for r in read(name + ".policy_depth")
             if r["population"] == "all" and r["sync"] == "fixed"
             and r["root"] == "33333333" and r["depth"] == "16"}
    (paths, distinct, pairs), = costs
    assert paths == n and 0 < distinct <= 2*n
    print(case, "prefixes, trials, distinct sides, product pairs", groups, n, distinct, pairs)
    print("start  stop  prefixes  cached-trials  min-hits  %all  %lookups")
    for start in (16, 32, 64, 128):
        for stop in (16384, 65536):
            # Thresholds align exactly with the existing histogram boundaries.
            assert start in {b for b, _, _ in bins} and stop in {b for b, _, _ in bins}
            active = trials = omitted = 0
            for b, g, m in bins:
                if b < start:
                    # ceil(2 sqrt(b)) by distinctness of the side pairs.
                    omitted += g * (1 + math.isqrt(4*b - 1))
                else:
                    active += g
                    trials += (m if b < stop else stop*g) - (start-1)*g
            hits = max(0, 2*trials - distinct + omitted)
            assert 0 <= hits <= min(2*trials, 2*n-distinct)
            print(start, stop, active, trials, hits, f"{50*hits/n:.2f}", f"{50*hits/trials:.2f}")


if __name__ == "__main__":
    for tag in ("even20", "highlife12"):
        early(tag)
    for tag in ("A", "B"):
        late(tag)
