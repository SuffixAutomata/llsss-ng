#!/usr/bin/env python3
"""Measure complete return decisions in fresh processes on Linux."""

import argparse
import csv
from datetime import datetime, timezone
from hashlib import sha256
import json
from math import gcd
import os
from pathlib import Path
import re
import resource
import signal
import sys

import three_eighths
from controls import ENGINES

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "boundary-relations"))
from benchmark import alarm, measure, parse_trace
from montage import recover, verify


def options(mode, query):
    mode = ENGINES.get(mode, mode)
    if mode == "ordinary" and not query:
        return []
    if mode == "fixed":
        return [] if query else ["--boundary-rows", "3", "--boundary-gap", "3"]
    if mode == "three":
        return ["--boundary-rows", "3"]
    if mode in ("auto", "slices", "rows"):
        return ["--adaptive-returns=" + mode]
    if mode.startswith("probe"):
        return ["--probe-returns", str(int(mode[5:]))]
    if mode.startswith("span") and query:
        return ["--adaptive-returns=slices", "--terminal-rows", str(int(mode[4:]))]
    raise ValueError(mode)


def witness(path, case, status):
    k, p = int(case["k"]), int(case["p"])
    diagonal = case.get("diagonal") == "1"
    board = path.with_suffix(".rle").read_text()
    params = board, case["rule"], k, p, int(case["width"]), case["edge"], diagonal, status["height"]
    phases = recover(*params)
    if not diagonal and case["rule"] == three_eighths.RULE and (k, p) == (3, 8):
        three_eighths.verify(phases)
    else:
        verify(*params)
    for d in range(gcd(p, k), 1, -1):
        dx = k // d if diagonal else 0
        if k % d == 0 and p % d == 0 and phases[p // d] == {(x - dx, y - k // d) for x, y in phases[0]}:
            return p // d
    return p


def run(args, case, mode, trial, executable, digest):
    path = args.output / f"{case['id']}_{mode}_{trial}"
    goal = case["by"]
    lattice = "d" if case.get("diagonal") == "1" else ""
    cmd = [executable, "llsss", "--threads", str(args.threads), "--phase-timings",
           "--max-memory", args.memory, "--save", "none", "--partials", "none",
           "--status-output", str(path.with_suffix(".json")),
           "--partial-output", str(path.with_suffix(".rle")), "--filters", "bcaf",
           "--rule", case["rule"], "--left-edge", case["edge"], "--right-edge", "bg",
           *options(mode, goal), f"{case['k']}c{case['p']}{lattice}-f2b", f"@bg({case['width']})"]
    if goal:
        cmd.extend(["--return-by", goal])
    if args.progress:
        cmd.append("--phase-progress")
    now = datetime.now(timezone.utc).isoformat()
    record = dict(id=path.name, started=now, sha256=digest, argv=cmd, timeout=args.timeout,
                  cpus=sorted(os.sched_getaffinity(0)), address_gib=args.address_gib)
    with (args.output / "commands.jsonl").open("a") as file:
        print(json.dumps(record), file=file)
    print(now, path.name, flush=True)
    seconds, rss, code = measure(cmd, args.timeout, path)
    log = path.with_suffix(".log").read_text()
    out = path.with_suffix(".out").read_text()
    data = {}
    if code == 0:
        data = json.loads(path.with_suffix(".json").read_text())
    elif code == 2 and "rlife: std::bad_alloc" in log:
        # A single block can overshoot the soft RSS cap before the
        # solver regains control. Preserve the failure in the table.
        data = {"reason": "allocation_failure", "exhausted": False, "completion": False}
    elif code != "timeout":
        raise RuntimeError((cmd, code, log[-500:]))
    reason = data.get("reason", "timeout")
    period = ""
    if reason == "completion":
        if goal and data["w_position"] > int(goal):
            raise AssertionError(data)
        period = witness(path, case, data)
    elif reason == "bounded" and not goal:
        raise AssertionError(data)
    elif reason not in ("bounded", "exhausted", "memory_cap", "timeout", "allocation_failure"):
        raise AssertionError(data)
    if data and (data["exhausted"] != (reason == "exhausted") or data["completion"] != (reason == "completion")):
        raise AssertionError(data)
    # A deadline may land in the middle of the last diagnostic line.
    if code == "timeout":
        log = log.rpartition("\n")[0]
    trace = parse_trace(log)
    joins = re.findall(r"^Terminal cut (\d+) free (\d+) target (\d+) mode (\w+)", log, re.M)
    products = re.findall(r"^Terminal slice \d+ states (\d+) visits (\d+).*", log, re.M)
    row = re.search(r"^row-cycle jobs=.*", out, re.M)
    counts = dict(re.findall(r"(\w+)=(\d+)", row.group(0))) if row else {}

    def total(pattern):
        return sum(map(int, re.findall(pattern, log, re.M)))

    return dict(**case, mode=mode, trial=trial, threads=args.threads, memory=args.memory,
                timeout=args.timeout, engine=data.get("return_engine", ""), reason=reason,
                seconds=f"{seconds:.6f}", peak_mib=f"{rss / 2**20:.2f}",
                through=data.get("no_return_through_w_position", ""),
                hit_w=data["w_position"] if period else "", least_p=period,
                choices=counts.get("choices", ""), kept=counts.get("kept", ""),
                loops=counts.get("loops", ""), deepest=counts.get("deepest", ""),
                row_joins=counts.get("joins", ""), deferred=counts.get("deferred", ""),
                skipped=counts.get("skipped", ""), samples=counts.get("samples", ""),
                replays=counts.get("replays", ""),
                peak_arcs=max((sum(cols[1::2]) for _, cols in trace.values()), default=0),
                attempts=len(joins), limited=log.count("exceeded limits"),
                cuts="/".join(f"{h}+{g}" for h, g, _, _ in joins),
                messages=sum(int(x) for x, _ in products), peak_layer=max((int(x) for x, _ in products), default=0),
                visits=sum(int(y) for _, y in products),
                generated=total(r"^Terminal slice .* emitted (\d+)"),
                reused=total(r"^Terminal slice .* reused (\d+)"),
                mask_rejects=total(r"^Terminal slice .* excluded (\d+)"),
                tested=total(r"^Terminal contexts .* tested (\d+)"),
                avoided=total(r"^Terminal contexts .* avoided (\d+)"),
                second=total(r"^Terminal contexts .* avoided (\d+) depth 2"),
                parents=total(r"^Terminal trace .* parents (\d+)"),
                saved=total(r"^Terminal trace .* saved (\d+)"),
                reordered=counts.get("reordered", ""),
                **({"phase_trials": counts.get("phase_trials", "")} if "diagonal" in case else {}))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--binary", type=Path, default=Path("rlife"))
    parser.add_argument("--reference", type=Path, help="binary used for ordinary, fixed, three and probeN")
    parser.add_argument("--controls", type=Path, help="output of controls.py")
    parser.add_argument("--cases", default="o1,o2,o3,q1,q2,p3")
    parser.add_argument("--matrix", type=Path, default=HERE / "cases.csv")
    parser.add_argument("--modes", default="fixed,auto")
    parser.add_argument("--repeat", type=int, default=1)
    parser.add_argument("--threads", type=int, default=10)
    parser.add_argument("--memory", default="7GiB")
    parser.add_argument("--address-gib", type=int, default=28)
    parser.add_argument("--timeout", type=float, default=240)
    parser.add_argument("--progress", action="store_true", help="Request progress reports during long runs")
    args = parser.parse_args()
    if args.repeat <= 0 or args.threads <= 0 or args.timeout <= 0:
        parser.error("trials, threads and timeout must be positive")
    if args.address_gib:
        soft, hard = resource.getrlimit(resource.RLIMIT_AS)
        limit = args.address_gib << 30
        resource.setrlimit(resource.RLIMIT_AS, (min(limit, soft) if soft != resource.RLIM_INFINITY else limit, hard))
    signal.signal(signal.SIGALRM, alarm)
    with args.matrix.open() as file:
        matrix = {case["id"]: case for case in csv.DictReader(file)}
    cases = list(matrix.values()) if args.cases == "all" else [matrix[x] for x in args.cases.split(",")]
    modes = args.modes.split(",")
    bins = {}
    for mode in modes:
        path = args.binary
        if mode in ENGINES:
            if not args.controls:
                parser.error(f"{mode} requires --controls")
            path = args.controls / mode / "rlife"
        elif args.reference and (mode in ("ordinary", "fixed", "three") or mode.startswith("probe")):
            path = args.reference
        bins[mode] = str(path.resolve()), sha256(path.read_bytes()).hexdigest()
    args.output.mkdir(parents=True, exist_ok=False)
    answers = {}
    with (args.output / "results.csv").open("x") as file:
        writer = None
        for trial in range(1, args.repeat + 1):
            for i, case in enumerate(cases):
                order = modes if (i + trial) % 2 else reversed(modes)
                for mode in order:
                    row = run(args, case, mode, trial, *bins[mode])
                    if not writer:
                        writer = csv.DictWriter(file, fieldnames=list(row), lineterminator="\n")
                        writer.writeheader()
                    writer.writerow(row)
                    file.flush()
                    print(row["reason"], row["seconds"], row["peak_mib"], flush=True)
                    if row["reason"] in ("completion", "exhausted", "bounded"):
                        hit = row["reason"] == "completion"
                        if answers.setdefault(case["id"], hit) != hit:
                            raise AssertionError(("inconsistent answer", row))


if __name__ == "__main__":
    main()
