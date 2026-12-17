"""Cross-check a position-independent graph against the union of layer histories."""

import argparse
import csv
from math import gcd
from pathlib import Path
import re
import subprocess
import tempfile

from montage import verify
from rolling_oracle import shortest


def execute(cmd):
    result = subprocess.run(cmd, capture_output=True, text=True, timeout=180)
    if result.returncode:
        raise RuntimeError((cmd[:12], result.stderr[-500:]))
    return result


def graph_run(graph, rule, k, p, diag, width, left, end, *options):
    geom = f"{k}c{p}{'d' if diag else ''}-f2b"
    result = execute([graph, rule, geom, str(width), left, str(end), "--positions", *options])
    header, *image = result.stdout.splitlines()
    reason, height = header.split()
    if reason == "completion":
        text = f"x = {len(image[0])}, y = {len(image)}, rule = {rule}\n"
        text += "$".join(image).replace(".", "b").replace("#", "o") + "!"
        verify(text, rule, k, p, width, left, diag, int(height))
    counts = {int(row[1]): tuple(map(int, row[2:4] + row[5:7])) for row in csv.reader(result.stderr.splitlines())
              if row[0] == "graph"}
    return reason, int(height), counts


def compare(args, work, name, rule, geom, width, left, end):
    k, p, diag = re.fullmatch(r"(\d*)c(\d+)(d?)-f2b", geom).groups()
    k, p, diag = int(k or "1"), int(p), bool(diag)
    tile = (2 if diag else 1) * gcd(k, p)
    if end % tile:
        raise ValueError("reference solver requires a whole-tile bound")
    execute([args.solver, "llsss", "--threads", "4", "--rule", rule, "--filters", "bcaf",
             "--left-edge", left, "--halts", f"w_pos:{end // tile}", "--partials", "none",
             "--save", "every:1", "--search-name", name, "--savedir", work, geom, f"@bg({width})"])
    files = sorted(work.glob(f"{name}_*"))
    probe = execute([args.probe, "--columns", *files])
    expected = {(int(r[1]), int(r[2])): (int(r[4]), int(r[3])) for r in csv.reader(probe.stdout.splitlines())
                if r[0] == "columns"}
    reason, height, actual = graph_run(args.graph, rule, k, p, diag, width, left, end)
    if len(expected) != 2 * len(files) or len(actual) != len(files) or not actual:
        raise ValueError(("missing rows", name, len(files), len(expected), len(actual)))
    for h, counts in actual.items():
        if tuple(expected[h, k][i] for i in (0, 1) for k in (2, 3)) != counts:
            raise ValueError((name, h, counts, expected[h, 2], expected[h, 3]))
    print(name, len(files), "heights,", reason, height, flush=True)
    return len(files)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("solver", type=Path)
    parser.add_argument("probe", type=Path)
    parser.add_argument("graph", type=Path)
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as temp:
        count = 0
        for spec in [
            ("one", "B3/S12", "3c7-f2b", 20, "odd", 48),
            ("four", "B36/S245", "2c7-f2b", 15, "bg", 25),
            ("cycle", "B2/S458", "c2-f2b", 6, "odd", 47),
            ("positive", "B24567/S568", "c3-f2b", 7, "odd", 92),
            ("glider", "B3/S23", "c4d-f2b", 6, "bg", 48),
            ("glide", "B356/S01247", "2c6-f2b", 5, "gso", 46),
        ]:
            count += compare(args, Path(temp), *spec)
    print(count, "checkpoint comparisons passed")

    checked = 0
    with Path(__file__).with_name("rolling_cases.csv").open() as file:
        for r in csv.DictReader(file):
            if r["right"] != "bg":
                continue
            rule, k, p, width, left = r["rule"], int(r["k"]), int(r["p"]), int(r["width"]), r["left"]
            answer, h, _ = shortest(rule, k, p, width, left, "bg")
            end = h if answer == "completion" else min(h, 4 * p + 7)
            reason, height, _ = graph_run(args.graph, rule, k, p, False, width, left, end)
            if (reason == "completion") != (answer == "completion") or (reason == "completion" and height != h):
                raise ValueError((r, reason, height))
            checked += 1
    print(checked, "bounded rolling comparisons passed")

    # Force a hole through the earliest return. Closing it must recover
    # and trim the same first ship, including the phase montage.
    for bound, digits, hit in [(91, "0132", False), (92, "01243", True), (94, "0123564", True)]:
        result, height, _ = graph_run(args.graph, "B24567/S568", 1, 3, False, 7, "odd", bound,
                                      "--order", "87", digits)
        if (result == "completion") != hit or (hit and height != 92):
            raise ValueError(("nonchronological completion", digits, result, height))

    for rule, k, width, edge, first, order in [
        ("B36/S245", 2, 15, "bg", 16, "34051627"),
        ("B3/S23", 2, 9, "odd", 17, "23405716"),
        ("B3/S12", 3, 12, "odd", 26, "01423"),
    ]:
        end = first + len(order)
        result = execute([args.graph, rule, f"{k}c7-f2b", str(width), edge, str(end), "--profile", str(first)])
        table = {int(r[1]): tuple(map(int, r[2:])) for r in csv.reader(result.stdout.splitlines())
                 if r[0] == "subset"}
        for path in (order, order[::-1], "".join(sorted(order))):
            _, _, counts = graph_run(args.graph, rule, k, 7, False, width, edge, end, "--order", str(first), path)
            mask = 0
            for step, digit in enumerate(path, 1):
                mask |= 1 << int(digit)
                if counts[first + step] != table[mask]:
                    raise ValueError((path, step, counts[first + step], table[mask]))
    print("Row permutations and subset costs passed")


if __name__ == "__main__":
    main()
