"""Check exact two-ended searches against rolling BFS at several cut locations."""

import argparse
from collections import Counter
import csv
from pathlib import Path
import subprocess
import sys

from montage import verify
from rolling_oracle import shortest


def evaluate(binary, case, target, split, expected, cap):
    rule, k, p, width, edge = case
    cmd = [binary, rule, f"{k}c{p}-f2b", str(width), edge, str(target), str(split), str(cap)]
    search = subprocess.run(cmd, capture_output=True, text=True, timeout=180)
    if search.returncode == 3:
        outcome, answer = "cap", ""
    elif search.returncode:
        raise RuntimeError((cmd, search.stderr[-400:]))
    else:
        header, *rows = search.stdout.splitlines()
        outcome, answer = header.split()
        if outcome not in {"completion", "bounded"} or (outcome == "completion") != bool(expected):
            raise ValueError((cmd, header, expected))
        if expected:
            if not expected <= int(answer) <= target:
                raise ValueError((cmd, header, expected))
            rle = f"x = {len(rows[0])}, y = {len(rows)}, rule = {rule}\n"
            rle += "$".join(rows).replace(".", "b").replace("#", "o") + "!"
            verify(rle, rule, k, p, width, edge, False, int(answer))
    trace = [r for r in csv.reader(search.stderr.splitlines()) if r and r[0] in ("front", "rear", "product")]

    def final(label, initial):
        return next((list(map(int, r[1:])) for r in reversed(trace) if r[0] == label), initial)

    first, last = [2 * p, 1, 1], ["", "", ""]
    return dict(rule=rule, k=k, p=p, width=width, left=edge, target=target, split=split,
                reason=outcome, height=answer, front_h=final("front", first)[0], rear_h=final("rear", first)[0],
                front_peak=max((int(r[3]) for r in trace if r[0] == "front"), default=1),
                rear_peak=max((int(r[3]) for r in trace if r[0] == "rear"), default=1),
                product_states=final("product", last)[1], product_work=final("product", last)[2])


def cases(stress):
    name = "rolling_stress.csv" if stress else "rolling_cases.csv"
    with Path(__file__).with_name(name).open() as f:
        for row in csv.DictReader(f):
            if row["right"] != "bg":
                continue
            case = row["rule"], int(row["k"]), int(row["p"]), int(row["width"]), row["left"]
            reason, height, _ = shortest(*case, "bg")
            p = case[2]
            if reason == "completion":
                bounds = [height - 1, height, height + 2]
            else:
                bounds = [max(4 * p + 1, min(4 * p + 9, height))]
            for h in bounds:
                if h >= 4 * p + 1:
                    yield case, h, height if reason == "completion" and h >= height else None


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path)
    parser.add_argument("--stress", action="store_true")
    parser.add_argument("--cap", type=int, default=300000)
    args = parser.parse_args()
    tally = Counter()
    writer = None
    for case, h, expected in cases(args.stress):
        p = case[2]
        for split in ("auto", 0, (h - 2 * p) // 2, h - 2 * p - 1):
            result = evaluate(args.binary.resolve(), case, h, split, expected, args.cap)
            if not writer:
                writer = csv.DictWriter(sys.stdout, fieldnames=list(result), lineterminator="\n")
                writer.writeheader()
            writer.writerow(result)
            tally[result["reason"]] += 1
            sys.stdout.flush()
    print(dict(tally), file=sys.stderr)


if __name__ == "__main__":
    main()
