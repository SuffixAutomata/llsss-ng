"""Additional whole-row and physical tests of the isolated research builds."""

import argparse
from collections import Counter
import csv
from pathlib import Path
import tempfile

from rolling_oracle import check_solver, shortest
from terminal_oracle import run, TILES


def inputs():
    seen = set()
    for name in ("rolling_cases.csv", "rolling_stress.csv"):
        with Path(__file__).with_name(name).open() as file:
            for row in csv.DictReader(file):
                problem = (row["rule"], int(row["k"]), int(row["p"]), int(row["width"]), row["left"], row["right"])
                if problem in seen or problem[2] > 4 or problem[-1] != "bg":
                    continue
                seen.add(problem)
                expected = shortest(*problem)
                if expected != (row["outcome"], int(row["height"]), int(row["states"])):
                    raise ValueError((problem, expected))
                yield problem, expected, name == "rolling_cases.csv"


def run_checks(builds, names, work):
    totals = {name: Counter() for name in names}
    for case, expected, small in inputs():
        result, h, _ = expected
        p = case[2]
        for name in names:
            binary = builds / name / "rlife"
            counts = totals[name]
            if name.startswith("walks"):
                for threads, gap, strip in [(1, 0, 0), (3, 3, 2)]:
                    check_solver(binary, case, expected, (3, gap, strip), threads, work, 260)
                    counts[result] += 1
            elif name in ("compact", "mirror_compact"):
                first = h if result == "completion" else None
                bounds = [(h - 1, None), (h, h), (h + 2, h)] if first else [(min(h, 8 * p + 5), None)]
                for bound, hit in bounds:
                    # Limit the chronological expansion on long cyclic
                    # examples. With two blank edges exercise the mirror.
                    cover = int(h > 48 and case[4] != "bg")
                    counts += run(binary, work, case, False, bound, hit, 3, (3, 3, cover, 3 * p))
            elif small:
                first = h if result == "completion" else None
                bounds = [(h - 1, None), (h, h), (h + 2, h)] if first else [(min(h, 8 * p + 5), None)]
                for bound, hit in bounds:
                    for threads, free in [(1, 4 * p), (3, 3 * p + 1)]:
                        counts += run(binary, work, case, False, bound, hit, threads, (3, 3, 0, free))
    for name in ("limb16", "mirror16"):
        if name not in names:
            continue
        for rule, k, p, diag, width, left, goal in TILES:
            if p <= 4:
                case = (rule, k, p, width, left, "bg")
                for h in (goal - 1, goal, goal + 1):
                    totals[name] += run(builds / name / "rlife", work, case, diag, h, goal if h >= goal else None,
                                        3, (3, 0, 0, 4 * p))
    return totals


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("builds", type=Path)
    variants = ("walks", "walks2", "limb16", "mirror16", "compact", "mirror_compact")
    parser.add_argument("--variants", nargs="+", choices=variants, default=variants)
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as tmp:
        for name, counts in run_checks(args.builds.resolve(), args.variants, Path(tmp)).items():
            print(name, dict(counts))


if __name__ == "__main__":
    main()
