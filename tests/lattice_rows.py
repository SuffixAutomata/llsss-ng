"""Check diagonal and glide row searches against finite physical boards."""

import argparse
from collections import Counter
import csv
import json
from math import gcd
from pathlib import Path
import random
import re
import subprocess
import sys
import tempfile

# Reuse the independent physical x,y,t simulator, including the exterior.
sys.dont_write_bytecode = True
ORACLE = Path(__file__).resolve().parents[1] / "experiments" / "boundary-relations"
sys.path.insert(0, str(ORACLE))
from montage import recover, verify
from physical_oracle import enumerate_boards


AXIS_GLIDE = ("B2ce3ai/S1ce2an3a4a", 2, 6, True, 4, "gso")


def check_axis_glide(phases):
    # At W=19 only two of 4096 physical seeds close, related by reflection.
    # The C++ test also follows this ship from its initial phase by applying
    # the non-totalistic rule at each physical cell.
    first = [{(2, 3), (3, 2), (4, 1), (4, 4)},
             {(2, 2), (2, 3), (3, 1), (3, 2), (4, 1), (4, 2)},
             {(2, 1), (2, 3), (3, 1), (4, 1), (4, 2)}]
    ship = first + [{(y, x - 2) for x, y in live} for live in first]
    reflected = [{(y + 1, x - 1) for x, y in live} for live in ship]
    if phases not in (ship, reflected):
        raise AssertionError(("diagonal odd glide", phases))


def witness(text, case, height):
    rule, k, p, diagonal, width, edge = case
    params = text, rule, k, p, width, edge, diagonal, height
    phases = recover(*params)
    if case == AXIS_GLIDE:
        check_axis_glide(phases)
    else:
        verify(*params)
    scale = 2 if diagonal else 1
    tile = scale * gcd(k, p)
    blank = 2 * scale * p
    axis = ({"odd": 2, "gso": 2, "gse": 3} if diagonal else {"gso": 0, "gse": 1}).get(edge)
    last = scale * (width - 2) - 1
    first = axis - last if axis is not None else 2 * scale
    activity = set()
    for t, phase in enumerate(phases):
        cells = {(x - y, x + y) if diagonal else (x, y) for x, y in phase}
        for u, q in cells:
            if not first <= u <= last:
                raise AssertionError(("width", case, t, u))
            activity.add(p * q + scale * k * t)
        if edge == "odd" and {(axis - u, q) for u, q in cells} != cells:
            raise AssertionError(("reflection", case, t))
    if rule in ("B357/S0234", "B35/S1268") and not diagonal and k == 2 and p == 6 and width == 5:
        if {(x, y - 1) for x, y in phases[0]} == phases[3]:
            raise AssertionError(("expected a genuine glide", case))
    if height % tile or min(activity) // tile != blank // tile or max(activity) >= height - blank:
        raise AssertionError(("blank windows", case, height, min(activity), max(activity)))


def run(binary, directory, case, bound, first, threads, mode="rows"):
    rule, k, p, diagonal, width, edge = case
    geom = f"{k}c{p}{'d' if diagonal else ''}-f2b"
    args = [binary, "llsss", f"--adaptive-returns={mode}", "--rule", rule, "--left-edge", edge,
            "--threads", str(threads), "--max-memory", "512MiB", "--status-output", "result.json",
            "--partials", "none", "--partial-output", "out.rle", geom, f"@bg({width})"]
    if bound:
        args += ["--return-by", str(bound)]
    z = subprocess.run(args, cwd=directory, capture_output=True, text=True, timeout=30)
    if z.returncode:
        raise RuntimeError((args, z.returncode, z.stdout[-500:], z.stderr[-500:]))
    data = json.loads((directory / "result.json").read_text())
    found = bool(first and (not bound or bound >= first))
    if mode != "auto" and data["return_engine"] != mode:
        raise AssertionError((args, data))
    if found:
        if (data["reason"] != "completion" or data["w_position"] < first or
                (bound and data["w_position"] > bound)):
            raise AssertionError((args, first, data))
        witness((directory / "out.rle").read_text(), case, data["height"])
    elif (data["reason"] not in ({"bounded", "exhausted"} if bound else {"exhausted"}) or
          (directory / "out.rle").read_bytes()):
        raise AssertionError((args, first, data))
    return data


def check_records(binary, directory):
    # Cover ordinary rows, an incomplete glide tile, and a verified completion
    # following the partials. The RLE display pads the last tile for rendering.
    for token, edge, k, p, diagonal, width in [
        ("c8-w5", "odd", 1, 8, False, 5),
        ("2c8d-w9hd", "gso", 2, 8, True, 5),
        ("c4d-w6hd", "gse", 1, 4, True, 5),
    ]:
        args = [binary, "llsss", "--adaptive-returns=rows", "--threads", "4", "--rule", "B3/S23",
                "--symmetry", edge, "--partial-output", "records.rle", "--status-output", "records.json", token]
        if edge == "gse":
            args += ["--partials", "record"]
        subprocess.run(args, cwd=directory, check=True, capture_output=True, timeout=30)
        status = json.loads((directory / "records.json").read_text())
        entries = (directory / "records.rle").read_text().split("#C llsss ")[1:]
        case = "B3/S23", k, p, diagonal, width, edge
        if edge == "gse":
            completion = entries.pop()
            assert completion.startswith("completion ")
            witness(completion, case, status["height"])
        tile = (2 if diagonal else 1) * gcd(k, p)
        depths = []
        for entry in entries:
            match = re.match(r"partial (?:height|flattened_depth)=(\d+)", entry)
            assert match and entry.count("!") == 1, entry
            depth = int(match[1])
            depths.append(depth)
            recover(entry, case[0], k, p, width, edge, diagonal, (depth + tile - 1) // tile * tile)
        assert depths and depths == sorted(set(depths)), depths
        assert depths[-1] == status["deepest_prefix"], status


def generated():
    # Every allowed displacement and left edge, including unreduced speeds
    # and both parities of the diagonal axis. A single phase determines all
    # others. Cap the initial area so the physical oracle stays inexpensive.
    rng = random.Random(4591)
    for p in range(2, 9):
        for k in range(1, p):
            modes = [(True, "bg", 4), (True, "odd", 2)]
            if p % 2 == 0:
                if k % 2 == 0:
                    modes += [(True, "gso", 2), (False, "gso", 2), (False, "gse", 3)]
                else:
                    modes.append((True, "gse", 3))
            for diagonal, edge, pad in modes:
                scale = 2 if diagonal else 1
                tile = scale * gcd(k, p)
                for bits in range(1, 7):
                    for low in (rng.choice([1, 2]), 3):
                        birth = str(low) + "".join(str(i) for i in range(low + 1, 9) if rng.random() < .4)
                        survive = "".join(str(i) for i in range(9) if rng.random() < .46)
                        rule = f"B{birth}/S{survive}"
                        case = rule, k, p, diagonal, pad + bits, edge
                        cells = bits * (2 if edge.startswith("g") else 1)
                        limit = 15 // cells
                        maximum = max(1, (p * limit) // tile)
                        goal = 4 * scale * p // tile + rng.randint(1, maximum)
                        _, hist = enumerate_boards(*case, goal, maximum=16)
                        yield case, goal, min(hist, default=0)
                # At least five q rows per phase force chronological
                # propagation, even when the phase itself is very small.
                goal = 4 * scale * p // tile + (5 * p + tile - 1) // tile
                width = pad + {"bg": 3, "odd": 3, "gso": 2, "gse": 1}[edge]
                case = "B3/S23", k, p, diagonal, width, edge
                _, hist = enumerate_boards(*case, goal, maximum=18)
                yield case, goal, min(hist, default=0)


def recorded(full):
    with (ORACLE / "physical_boards.csv").open() as f:
        for row in csv.DictReader(f):
            d = bool(int(row["diagonal"]))
            if not d and not row["left"].startswith("g"):
                continue
            if not full and not int(row["first_W"]):
                continue
            case = row["rule"], int(row["k"]), int(row["p"]), d, int(row["width"]), row["left"]
            first = int(row["first_W"])
            for bound in (-1, 0, 1) if full else (-1, 0):
                yield case, int(row["goal"]) + bound, first


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path)
    parser.add_argument("--full", action="store_true", help="also enumerate random finite boards")
    args = parser.parse_args()
    counts = Counter()
    with tempfile.TemporaryDirectory() as folder:
        def check(case, bound, first, mode="rows"):
            threads = 1 if counts.total() % 2 == 0 else 3
            status = run(args.binary.resolve(), Path(folder), case, bound, first, threads, mode)
            counts[status["return_engine"], status["reason"]] += 1

        check_records(args.binary.resolve(), Path(folder))
        for problem in recorded(args.full):
            check(*problem)
        for bound in [18, 19, None]:
            check(AXIS_GLIDE, bound, 19)
        # Check both the partial last layer and a phase split across workers.
        for case, goal, phase in [(("B3/S23", 1, 7, True, 9, "bg"), 45, 3),
                                  (("B3/S23", 2, 8, True, 6, "gso"), 23, 1)]:
            bits, histogram = enumerate_boards(*case, goal, phase=phase)
            status = run(args.binary.resolve(), Path(folder), case, goal, 0, 3, mode="auto")
            if histogram or status.get("phase_trials") != (1 << bits) - 1:
                raise AssertionError((case, bits, histogram, status))
            counts[status["return_engine"], status["reason"]] += 1
        for rule, edge, first in [("B357/S0234", "gso", 23), ("B35/S1268", "gse", 21)]:
            case = rule, 2, 6, False, 5, edge
            _, histogram = enumerate_boards(*case, first, phase=1)
            if histogram != {first: 2}:
                raise AssertionError((case, histogram))
            for bound in [first - 1, first, None]:
                check(case, bound, first)
        for case, first in [
            (("B3/S23", 1, 4, True, 6, "bg"), 24),
            (("B3/S23", 1, 4, True, 5, "gse"), 24),
            (("B3/S23", 1, 4, True, 6, "odd"), 24),
            (("B3/S23", 2, 8, True, 6, "gso"), 24),
            (("B3/S23", 2, 8, True, 6, "bg"), 24),
            (("B3/S23", 1, 5, True, 7, "bg"), 0),
            (("B3/S23", 1, 6, True, 5, "gse"), 0),
            (("B3/S23", 2, 6, False, 7, "gso"), 0),
            (("B3/S23", 2, 6, False, 7, "gse"), 0),
        ]:
            check(case, None, first)
        if args.full:
            for problem in generated():
                check(*problem)
        print(dict(counts))


if __name__ == "__main__":
    main()
