"""Compare decisions and work. Handles both saved CSVs and fresh suite directories."""

import argparse
from collections import Counter, defaultdict
import csv
from pathlib import Path
from statistics import median

HERE = Path(__file__).resolve().parent
DECISIONS = {"exhausted", "bounded", "completion"}
INCOMPLETE = {"memory_cap", "allocation_failure", "timeout"}


def read_results(root):
    paths = sorted(root.glob("*.csv")) + sorted(root.glob("*/results.csv"))
    if not paths:
        raise ValueError(f"no result sets in {root}")
    cases = {}
    for name in ("cases.csv", "lattice.csv"):
        with (HERE / name).open() as stream:
            cases.update({r["id"]: r for r in csv.DictReader(stream)})
    for path in paths:
        series = path.parent.name if path.name == "results.csv" else path.stem
        with path.open() as stream:
            for row in csv.DictReader(stream):
                expected = cases[row["id"]]
                if not expected.items() <= row.items():
                    raise ValueError(f"changed query in {path} {row['id']}")
                yield dict(row, series=series)


def fits(smaller, larger):
    if any(smaller[k] != larger[k] for k in ("rule", "k", "p")):
        return False
    if smaller.get("diagonal", "0") != larger.get("diagonal", "0"):
        return False
    if smaller["edge"] == larger["edge"]:
        return int(smaller["width"]) <= int(larger["width"])
    if larger["edge"] == "bg":
        w = int(smaller["width"])
        odd = smaller["edge"] in ("odd", "gso")
        if smaller.get("diagonal") == "1":
            actual = 4 * (w - 2) - 3 if odd else 4 * (w - 3)
            return actual <= 2 * (int(larger["width"]) - 4)
        actual = 2 * (w - 2) - 1 if odd else 2 * (w - 3)
        return actual <= int(larger["width"]) - 4
    return False


def validate(rows):
    observed = set()
    witnesses = []
    negatives = []
    for row in rows:
        key = tuple(row[k] for k in ("series", "id", "mode", "trial"))
        reason = row["reason"]
        if key in observed or reason not in DECISIONS | INCOMPLETE:
            raise ValueError((key, reason))
        observed.add(key)
        if reason == "completion":
            w = int(row["hit_w"])
            if row["by"] and w > int(row["by"]):
                raise ValueError(("hit outside bound", key))
            witnesses.append(row)
        if reason == "exhausted":
            negatives.append((row, None))
        if reason == "bounded":
            negatives.append((row, int(row["by"])))
        if row["through"]:
            negatives.append((row, int(row["through"])))
    for yes in witnesses:
        for no, bound in negatives:
            if (bound is None or int(yes["hit_w"]) <= bound) and fits(yes, no):
                raise ValueError(("contradictory answers", yes, no))


def summarize(rows, counters):
    groups = defaultdict(list)
    for row in rows:
        groups[row["id"], row["mode"]].append(row)

    print("| ID | Mode | Trials | Outcomes | Seconds | Peak MiB | " + "".join(f"{k} | " for k in counters))
    print("|---|---|---:|---|---:|---:|" + "---:|" * len(counters))
    for (case, mode), items in groups.items():
        reasons = Counter(r["reason"] for r in items)
        result = ", ".join(f"{v} {k}" if len(reasons) > 1 else k for k, v in sorted(reasons.items()))

        def mid(field, digits):
            values = [float(row[field]) for row in items if row.get(field)]
            return f"{median(values):,.{digits}f}" if len(values) == len(items) else "—"

        seconds = "—" if reasons.keys() & INCOMPLETE else mid("seconds", 4)
        print(f"| {case} | {mode} | {len(items)} | {result} | {seconds} | {mid('peak_mib', 2)} | "
              + "".join(f"{mid(k, 0)} | " for k in counters))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("series", nargs="*")
    parser.add_argument("--root", type=Path, default=HERE / "results")
    parser.add_argument("--counters", default="", help="additional CSV columns, separated by commas")
    args = parser.parse_args()
    rows = list(read_results(args.root))
    validate(rows)
    counters = [k for k in args.counters.split(",") if k]
    for name in args.series or dict.fromkeys(r["series"] for r in rows):
        items = [r for r in rows if r["series"] == name]
        if not items:
            parser.error(f"no data in {name}")
        print(f"\n## {name}\n")
        summarize(items, counters)


if __name__ == "__main__":
    main()
