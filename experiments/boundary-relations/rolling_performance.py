"""Small, single-worker comparison of rolling and slice representations."""

import argparse
from collections import defaultdict
import csv
import json
from pathlib import Path
import resource
import signal
from statistics import median

from benchmark import alarm, measure
from montage import verify


# Expected shortest nonempty return or None after whole-graph exhaustion.
# All cases have k=1, odd mirror on the left and background on the right.
PROBLEMS = [
    ("10", "B368/S0135678", 3, 7, 96),
    ("11", "B34578/S01456", 3, 7, None),
    ("12", "B2456/S5678", 2, 7, None),
    ("stress", "B345678/S03678", 3, 7, None),
    ("life8", "B3/S23", 4, 8, None),
    ("life9", "B3/S23", 4, 9, 99),
]
GROWTH = [(f"life{w}", "B3/S23", 4, w, 99) for w in (9, 10, 11)]


def variants(args, p):
    if args.growth:
        yield "three", ["--boundary-rows", "3"]
        yield "probes", ["--probe-returns", "12", "--return-strip", "3"]
        yield "two_plans", [args.strips, "1", "12", str(args.cap), "1", "2", "--paths", "--also", "3", "6"]
        return
    yield "slices", ["--rolling-cover", "1", "--boundary-rows", "3", "--boundary-gap", "3"]
    yield "individual", [args.strips, "1", "0", str(args.cap), "1", "2"]
    chain = (p - 1, 2 * p - 2) if p > 2 else (2, 4)
    yield "two_plans", [args.strips, "1", "12", str(args.cap), "1", "2", "--paths", "--also", *map(str, chain)]
    for name, flags in (("sets", []), ("subtract", ["--subtract"]), ("flipped", ["--subtract", "--flip"])):
        yield name, [args.residual, str(args.cap), "--look", "1", "2", *flags]


def run(args, case, method, flags, trial):
    label, rule, p, width, expected = case
    geometry = f"c{p}-f2b"
    path = args.output / f"{label}-{method}-{trial}"
    status = path.with_suffix(".json")
    is_slice = method in ("slices", "three", "probes")
    if is_slice:
        limit = [] if args.growth else ["--halts", "w_pos:200"]
        cmd = [args.solver, "llsss", "--rule", rule, "--left-edge", "odd", "--filters", "bcaf",
               "--threads", "1", "--max-memory", "4GiB", "--save", "none", "--partials", "none",
               "--status-output", status, *limit, *flags, geometry, f"@bg({width})"]
    else:
        cmd = [flags[0], rule, geometry, str(width), "odd", *flags[1:]]
    with (args.output / "commands.jsonl").open("a") as log:
        print(json.dumps(list(map(str, cmd))), file=log)
    seconds, memory, exit_code = measure(cmd, args.timeout, path)
    text = path.with_suffix(".out").read_text()
    log = path.with_suffix(".log").read_text()
    height, prior, nodes, arcs, live = "", "", "", "", ""
    if exit_code == "timeout":
        reason = "timeout"
    elif exit_code == 3 and not is_slice:
        reason = "cap"
    elif exit_code != 0:
        raise RuntimeError((cmd, exit_code, log[-400:]))
    elif is_slice:
        info = json.loads(status.read_text())
        reason, height = info["reason"], info["height"]
        if reason == "completion":
            image = text.split("#C llsss completion")[-1].split("!")[0] + "!"
    else:
        header, *rows = text.splitlines()
        reason, height = header.split()
        height = int(height)
        trace = log.splitlines()[-1].split(",")
        if method in ("individual", "two_plans"):
            prior = int(trace[3])
        else:
            prior, nodes, arcs = map(int, [trace[10], trace[5], trace[6]])
        if reason == "completion":
            data = "$".join(rows).replace(".", "b").replace("#", "o")
            image = f"x = {len(rows[0])}, y = {len(rows)}, rule = {rule}\n{data}!"
    if reason == "completion":
        if height != expected:
            raise ValueError((cmd, "wrong first return", height, expected))
        live = "/".join(map(str, verify(image, rule, 1, p, width, "odd", False, height)))
    elif reason == "exhausted":
        if expected:
            raise ValueError((cmd, "missed return", expected))
    elif reason not in ("timeout", "cap", "memory_cap", "halt"):
        raise ValueError((cmd, reason))
    return dict(case=label, rule=rule, p=p, width=width, method=method, trial=trial,
                result=reason, height=height, populations=live, seconds=round(seconds, 6),
                mib=round(memory / 2**20, 2), prior=prior, nodes=nodes, arcs=arcs)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("solver", type=Path)
    parser.add_argument("strips", type=Path)
    parser.add_argument("residual", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--repeat", type=int, default=3)
    parser.add_argument("--cap", type=int, default=3000000)
    parser.add_argument("--timeout", type=int, default=20)
    parser.add_argument("--growth", action="store_true", help="compare open Life searches at widths 9, 10 and 11")
    parser.add_argument("--cases", nargs="+")
    args = parser.parse_args()
    problems = GROWTH if args.growth else PROBLEMS
    if args.cases and set(args.cases).difference(case[0] for case in problems):
        parser.error(f"choose cases from {[case[0] for case in problems]}")
    args.output.mkdir(parents=True)
    signal.signal(signal.SIGALRM, alarm)
    resource.setrlimit(resource.RLIMIT_CORE, (0, 0))
    _, hard = resource.getrlimit(resource.RLIMIT_AS)
    resource.setrlimit(resource.RLIMIT_AS, (8 * 2**30 if hard == resource.RLIM_INFINITY else min(hard, 8 * 2**30), hard))
    with (args.output / "measurements.csv").open("w") as out:
        writer = None
        for case in problems:
            if args.cases and case[0] not in args.cases:
                continue
            methods = list(variants(args, case[2]))
            times = defaultdict(list)
            for r in range(args.repeat):
                for method, flags in methods[::1 if r % 2 == 0 else -1]:
                    result = run(args, case, method, flags, r + 1)
                    if writer is None:
                        writer = csv.DictWriter(out, fieldnames=list(result), lineterminator="\n")
                        writer.writeheader()
                    writer.writerow(result)
                    out.flush()
                    times[method].append(result["seconds"])
                    print(case[0], method, r + 1, result["result"], result["seconds"], flush=True)
            for method, xs in times.items():
                print(case[0], method, "median", median(xs), flush=True)


if __name__ == "__main__":
    main()
