"""Audit recorded totals and summarize experiments without the local traces."""

import csv
from collections import Counter, defaultdict
from pathlib import Path
from statistics import median
import sys

results = Path(__file__).resolve().parents[1] / "search-results"
source = Path(sys.argv[1]) if len(sys.argv) > 1 else results / "contacts"
totals = {"A": (2993096, 119515058, 30632, 329), "B": (3506360, 78441614, 15216, 162)}


def read(family, table, directory=source):
    with (directory / f"{family}.{table}.csv").open() as stream:
        return list(csv.DictReader(stream))


def counts(row):
    return tuple(int(row[k]) for k in ("paths", "choices", "kept", "capped"))


def timings(family, name, methods, rounds):
    rows = read(family, name)
    assert len({(counts(r), r["input_nodes"]) for r in rows}) == 1
    assert len(rows) == len(methods) * rounds
    if name == "full":
        assert counts(rows[0]) == totals[family]
    seconds = {}
    for method in methods:
        group = [r for r in rows if r["method"] == method]
        assert sorted(int(r["round"]) for r in group) == list(range(rounds))
        seconds[method] = median(float(r["elapsed_s"]) for r in group)
    print(name, counts(rows[0]), "median seconds", seconds)
    if name == "full":
        for index in range(rounds):
            t = {r["method"]: float(r["elapsed_s"]) for r in rows if int(r["round"]) == index}
            print("  round", index, t, f'{100*(1-t["native"]/t["standard"]):.2f}% less time')


def batches(family):
    rows = read(family, "batches")
    groups = defaultdict(list)
    for r in rows:
        groups[int(r["first"])].append(r)
    methods = ["standard", "native", "whole", "sides"]
    stats, picked = Counter(), Counter()
    paths = 0
    for group in groups.values():
        assert len(group) == 24 and len({(counts(r), r["input_nodes"]) for r in group}) == 1
        paths += counts(group[0])[0]
        def fold(start):
            t = {(r["method"], int(r["pass"])): float(r["elapsed_s"]) for r in group}
            return {m: median(t[m, j] for j in range(start, start+3)) for m in methods}
        a, b = fold(0), fold(3)
        for train, test in [(a, b), (b, a)]:
            best = min(train, key=train.get)
            picked[best] += 1
            for m in methods:
                stats[m] += test[m] / 2
            stats["ideal"] += min(test.values()) / 2
            stats["repeated"] += test[best] / 2
    fixed = min(methods, key=stats.get)
    print("batches", len(groups), "paths", paths, "winner counts in two folds", dict(picked))
    print("  seconds", dict(stats))
    for method in ["ideal", "repeated"]:
        diff = stats[fixed] - stats[method]
        print(f"  {method} saves {100*diff/stats[fixed]:.3f}% vs {fixed}, "
              f"{1e6*diff/len(groups):.2f} us/batch, {1e9*diff/paths:.2f} ns/path")


def grid(family):
    original = {int(r["pinned"]): r for r in read(family, "overlap", results / "fragments")
                if r["scheme"] == "full" and r["lists"] == "5"}
    measured = read(family, "measure")
    assert len(original) == 17 and len(measured) == 20
    for r in measured[:17]:
        ref = original[int(r["pins"])]
        assert r["records"] == ref["n"] and int(r["failed"]) == 0
        assert r["determined"] == ref["zero"] and r["unknown"] == ref["sum"]
    prices = read(family, "prices")
    for r in measured[17:]:
        assert int(r["records"]) == 65536
        assert all(s["failed"] == r["failed"] for s in prices if s["horizon"] == r["horizon"])
        print("grid", r["horizon"], "rows",
              f'{100*int(r["failed"])/int(r["records"]):.2f}% rejected, '
              f'{100*int(r["failed_choices"])/int(r["choices"]):.2f}% of choices, '
              f'{1e6*float(r["seconds"])/int(r["records"]):.2f} us/input')
    assert len(prices) == 12
    for r in prices:
        if r["divide_cost_by"] == "1" or r["horizon"] == "best":
            fraction = 100 * float(r["saving_s"]) / float(r["probe_s"])
            print("selector", r["horizon"], "cost divisor", r["divide_cost_by"],
                  "selected", r["selected"], f"{fraction:.4f}% of probe time saved")


for family in ("A", "B"):
    print("Family", family)
    timings(family, "full", ["standard", "native"], 2)
    timings(family, "memo", ["standard", "whole", "small", "split", "sides"], 5)
    timings(family, "chain", ["standard", "native", "joint"], 3)
    for row in read(family, "profile"):
        print(row["cache"], row["slots"], f'{100*int(row["hits"])/int(row["lookups"]):.2f}% cache hits')
    bins = read(family, "requests")
    assert len(bins) == 15
    print("requests", sum(int(r["calls"]) for r in bins),
          "bins favoring joint", sum(float(r["joint_s"]) < float(r["nested_s"]) for r in bins))
    grid(family)
    batches(family)
