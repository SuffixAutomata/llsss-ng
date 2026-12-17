"""Read the per-layer support diagnostics from a boxes control run."""

import argparse
import csv
from pathlib import Path
import re
import sys

from benchmark import CASES


FIELDS = ("layer messages domains patterns groups multiple dominated exact_savings "
          "unsafe incidences assignments envelope enumerated").split()


def extract(directory, result):
    case = result["case"]
    number, bound = case.split(":")
    width = CASES[number][0]
    expected = "completion" if number in ("7", "13", "16") else "bounded"
    if (result["reason"] != expected or result["joins"] != "1" or
            (expected == "completion" and (not result["phase_populations"] or result["height"] != bound))):
        raise ValueError(result)
    trace = directory / f"boxes-c{number}_{bound}-1.log"
    log = trace.read_text()
    cut, free, goal = re.findall(r"^Terminal cut (\d+) free (\d+) target (\d+) mode layered$", log, re.M)[0]
    if cut != result["cut"] or goal != bound:
        raise ValueError(trace)
    sizes = dict(re.findall(r"^Terminal slice (\d+) states (\d+) ", log, re.M))
    layers = [line.split()[1:] for line in log.splitlines() if line.startswith("Boxes ")]
    if [int(row[0]) for row in layers] != list(range(width - 3, -1, -1)):
        raise ValueError((case, layers))
    for row in layers:
        data = dict(zip(FIELDS, map(int, row), strict=True))
        n = data["messages"]
        if (sizes[row[0]] != row[1] or
                not data["domains"] <= data["patterns"] <= n or
                not data["unsafe"] <= data["multiple"] <= data["groups"] <= n or
                max(data["dominated"], data["exact_savings"]) > n - data["groups"] or
                data["assignments"] > min(data["envelope"], data["incidences"]) or
                bool(data["unsafe"]) != (data["envelope"] > data["assignments"])):
            raise ValueError((case, data))
        yield [case, cut, free, *row]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path, help="output of benchmark.py -v boxes=... --goal return")
    args = parser.parse_args()
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(["case", "cut", "free", *FIELDS])
    with (args.directory / "timings.csv").open() as file:
        for result in csv.DictReader(file):
            if result["variant"] != "boxes" or result["repeat"] != "1":
                raise ValueError("use one trial of the boxes control")
            writer.writerows(extract(args.directory, result))


if __name__ == "__main__":
    main()
