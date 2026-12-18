"""Check and compare depth profiles of standalone strip refutations."""

import argparse
import csv
from dataclasses import dataclass
from math import gcd
from pathlib import Path
import re

HERE = Path(__file__).resolve().parent


@dataclass(frozen=True)
class Profile:
    rule: str
    k: int
    p: int
    edge: str
    bits: int
    cutoff: int
    levels: tuple

    @property
    def name(self):
        group = "high" if self.rule == "B36/S23" else "life"
        prefix = "" if (group, self.k, self.p) == ("life", 3, 8) else f"{group}{self.k}c{self.p}_"
        return f"{prefix}{self.edge}{self.bits}"

    @property
    def deepest(self):
        # Include the depth of the last nonempty level only.
        return self.levels[-1][0] - 1

    @property
    def choices(self):
        return sum(c for _, c, _ in self.levels)

    @property
    def kept(self):
        return sum(k for _, _, k in self.levels)

    def validate(self):
        if self.edge not in ("bg", "odd", "even") or not 6 <= self.bits <= 12:
            raise ValueError("unexpected strip")
        if (self.rule not in ("B3/S23", "B36/S23") or self.p not in (7, 8) or
                not 0 < 2 * self.k < self.p or gcd(self.k, self.p) != 1):
            raise ValueError("unexpected rule or speed")
        if not self.levels or self.deepest >= self.cutoff:
            raise ValueError("missing proof of extinction")
        parents = 1
        for expected, (h, c, k) in enumerate(self.levels, 2 * self.p + 1):
            if h != expected or not parents or not parents <= c <= parents << self.bits or not 0 <= k <= c:
                raise ValueError(f"invalid counts at depth {h}")
            parents = k
        if parents:
            raise ValueError("some branches still alive")

    def compare(self, other):
        if self.name != other.name:
            raise ValueError("cannot compare different strips")
        if self.levels != other.levels:
            raise ValueError("depth counts changed")

    def compare_solver(self, csv_file):
        if not csv_file.exists():
            return ""
        padding = {"bg": 4, "odd": 2, "even": 3}[self.edge]
        with csv_file.open() as stream:
            for row in csv.DictReader(stream):
                if (row["rule"], row["k"], row["p"], row["by"], row["edge"], int(row["width"])) != (
                        self.rule, str(self.k), str(self.p), "", self.edge, self.bits + padding):
                    continue
                if row["reason"] != "exhausted":
                    raise ValueError(f"disagreement with {row['id']}")
                if row["engine"] == "rows":
                    # A complete prefix satisfies at least the ordinary
                    # forward support constraints. Stronger pruning can
                    # reduce depth. An intermediate cut in a swapped pair
                    # counts as kept in the solver but has no counterpart
                    # in this chronological enumeration.
                    depth = int(row["deepest"])
                    n = int(row["kept"])
                    if depth > self.deepest or (not int(row["reordered"]) and n > self.kept):
                        raise ValueError(f"survivor counts disagree with {row['id']}")
                    # The first six measurements used plain chronological
                    # projection. Reflection only discards an orientation
                    # if the first period is asymmetric.
                    if (csv_file.resolve() == (HERE / "results" / "deep.csv").resolve() and
                            row["id"] in ("d19", "d17", "d12", "d18", "d3", "d16")):
                        if depth != self.deepest or self.kept > (2 if self.edge == "bg" else 1) * n:
                            raise ValueError(f"forward counts disagree with {row['id']}")
                return row["id"]
        return ""


def parse(path):
    lines = path.read_text().splitlines()
    if not lines or not lines[-1].startswith("empty "):
        raise ValueError(f"{path} has no completed refutation")

    def read(pattern, line):
        match = re.fullmatch(pattern, line)
        if not match:
            raise ValueError(f"{path} has an unexpected or incomplete record {line!r}")
        return match.groups()

    w, edge, limit, rule, k, p = read(
        r"width (\d+) edge (\w+) cutoff (\d+) threads \d+(?: rule (B\d+/S\d+) speed (\d+)c/(\d+))?", lines[0])
    # The original standalone check only handled Life 3c/8.
    if not rule:
        rule, k, p = "B3/S23", "3", "8"
    first, = read(r"table time [\d.e+-]+ s, first rows (\d+)", lines[1])
    split, = read(r"split into (\d+) prefixes in [\d.e+-]+ s", lines[2])
    levels = tuple(tuple(map(int, read(r"depth (\d+) choices (\d+) kept (\d+)", line)))
                   for line in lines[3:-1] if not line.startswith("checked "))
    out = Profile(rule, int(k), int(p), edge, int(w), int(limit), levels)
    out.validate()
    if levels[0][1] != int(first) or (levels[2][2] if len(levels) >= 3 else 0) != int(split):
        raise ValueError("split count mismatch")
    read(rf"empty {edge} {w} choices {out.choices} kept {out.kept} deepest {out.deepest} wall [\d.e+-]+ s", lines[-1])
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("files", nargs="*", type=Path)
    parser.add_argument("--compare", type=Path, help="directory of previous verifier outputs")
    parser.add_argument("--solver", type=Path, default=HERE / "results" / "deep.csv")
    args = parser.parse_args()
    files = args.files or sorted((HERE / "profiles").glob("*.txt"))
    if not files:
        parser.error("no verifier profiles found")
    for path in files:
        p = parse(path)
        if args.compare:
            p.compare(parse(args.compare / f"{p.name}.txt"))
        case = p.compare_solver(args.solver)
        peak = max(p.levels, key=lambda item: item[2])
        print(f"{p.rule} {p.k}c/{p.p} {p.edge} {p.bits} {case}  choices {p.choices:,}  kept {p.kept:,}  "
              f"largest level {peak[2]:,} at {peak[0]}  last survivor at {p.deepest}")


if __name__ == "__main__":
    main()
