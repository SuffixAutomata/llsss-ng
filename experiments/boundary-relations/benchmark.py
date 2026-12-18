"""Run fresh, alternating LLSSS benchmarks and keep their traces (Linux)."""

import argparse
import csv
from datetime import datetime, timezone
import hashlib
import json
from math import gcd
import os
from pathlib import Path
import re
import resource
import shlex
import signal
from statistics import median
import subprocess
import time

from montage import verify


# Width, W position, rule, geometry, left boundary. Right is background.
CASES = {
    "1": (20, 67, "B3/S12", "3c7-f2b", "odd"),
    "2": (7, 22, "B3578/S24678", "c6d-f2b", "gse"),
    "3": (15, 44, "B36/S125", "3c7-f2b", "odd"),
    "4": (15, 30, "B36/S245", "2c7-f2b", "bg"),
    "5": (15, 41, "B36/S245", "3c7-f2b", "odd"),
    "6": (12, 102, "B35678/S4678", "c5d-f2b", "bg"),
    "7": (12, 200, "B3/S23", "c4-f2b", "odd"),
    "8": (10, 400, "B3/S23", "2c7-f2b", "odd"),
    "9": (15, 50, "B34ar5in/S2i3-i4-nwz5ceny6cei7e8", "2c5-f2b", "odd"),
    "10": (7, 96, "B368/S0135678", "c3-f2b", "odd"),
    "11": (7, 140, "B34578/S01456", "c3-f2b", "odd"),
    "12": (7, 100, "B2456/S5678", "c2-f2b", "odd"),
    "13": (16, 53, "B3/S23", "c4-f2b", "odd"),
    "14": (20, 53, "B3/S23", "c4-f2b", "odd"),
    # Transfer cases. The suite runs these with no length hint.
    "15": (10, 100, "B3/S23", "2c5-f2b", "odd"),
    "16": (14, 100, "B36/S23", "c4-f2b", "odd"),
    "17": (15, 100, "B3/S23", "c4-f2b", "even"),
    "18": (23, 100, "B3/S23", "c4-f2b", "bg"),
    "19": (8, 100, "B3/S23", "c4d-f2b", "bg"),
    "20": (10, 100, "B3/S23", "c5-f2b", "odd"),
}

INPUTS = {"1": "case1_66", "2": "case2_43", "3": "case3_43", "4": "case4_29", "5": "case5_40"}


def parse_trace(stderr):
    rows = {}
    for line in stderr.splitlines():
        if not line.startswith("Row "):
            continue
        match = re.fullmatch(r"Row (\d+).*?, (\d+) nodes, .*?cols: \[(.*)\]", line)
        if not match:
            raise ValueError(line)
        h, nodes, cols = match.groups()
        rows[int(h)] = (int(nodes), tuple(map(int, re.findall(r"\d+", cols))))
    return rows


def alarm(signum, frame):
    raise TimeoutError


def measure(cmd, timeout, output, on_line=None):
    # wait4 gives per-child RSS without the millisecond-scale rounding of
    # subprocess.wait(timeout=...) on older Python versions.
    with output.with_suffix(".out").open("x") as out, output.with_suffix(".log").open("x") as err:
        start = time.monotonic()
        target = out if on_line is None else subprocess.PIPE
        with subprocess.Popen(cmd, stdout=target, stderr=err, text=on_line is not None) as process:
            signal.setitimer(signal.ITIMER_REAL, timeout)
            try:
                if on_line is not None:
                    for line in process.stdout:
                        out.write(line)
                        out.flush()
                        on_line(line)
                _, status, usage = os.wait4(process.pid, 0)
                result = os.waitstatus_to_exitcode(status)
            except TimeoutError:
                process.kill()
                _, status, usage = os.wait4(process.pid, 0)
                result = "timeout"
            except BaseException:
                process.kill()
                raise
            finally:
                signal.setitimer(signal.ITIMER_REAL, 0)
            process.returncode = os.waitstatus_to_exitcode(status)
        elapsed = time.monotonic() - start
    return elapsed, usage.ru_maxrss * 1024, result


def trial(args, case, variant, program, repeat):
    key, *sizes = case.split(":")
    width, goal, rule, geom, left = CASES[key]
    if sizes:
        goal = int(sizes[0])
    if len(sizes) == 2:
        width = int(sizes[1])
    name = f"{variant}-c{case.replace(':', '_')}-{repeat}"
    path = args.output / name
    command = shlex.split(program)
    command[0] = str(Path(command[0]).resolve())
    graph = variant == "width_graph"
    if graph:
        k, p, diagonal = re.fullmatch(r"(\d*)c(\d+)(d?)-f2b", geom).groups()
        tile = gcd(int(k or "1"), int(p)) * (2 if diagonal else 1)
        command.extend([rule, geom, str(width), left, str(goal * tile)])
    else:
        command.insert(1, "llsss")
        command.extend(["--threads", str(args.threads), "--phase-timings", "--save", "none",
                        "--partials", "none", "--max-memory", args.max_memory,
                        "--status-output", str(path.with_suffix(".json"))])
        if args.goal == "return":
            command.extend(["--return-by", str(goal)])
        elif args.goal == "frontier":
            command.extend(["--halts", f"w_pos:{goal}"])
        if args.resume:
            if key not in INPUTS or sizes:
                raise ValueError("use the unmodified IDs 1..5 to resume")
            checkpoint = args.checkpoints / INPUTS[key]
            command.extend(["--load", str(checkpoint.resolve())])
        else:
            command.extend(["--rule", rule, "--filters", "bcaf", "--left-edge", left,
                            "--right-edge", "bg", geom, f"@bg({width})"])
    sha = hashlib.sha256(Path(command[0]).read_bytes()).hexdigest()
    print(datetime.now(timezone.utc).isoformat(), name, flush=True)
    seconds, rss, exit_code = measure(command, args.timeout, path)
    stderr = path.with_suffix(".log").read_text()
    trace = parse_trace(stderr)
    status = {}
    if exit_code == 0 and graph:
        reason, height = path.with_suffix(".out").read_text().splitlines()[0].split()
        status.update(reason=reason, height=int(height))
    elif exit_code == 0:
        status = json.loads(path.with_suffix(".json").read_text())
    elif exit_code != "timeout":
        raise RuntimeError((command, exit_code, stderr[-1000:]))
    populations = ""
    if status.get("reason") == "completion" and not graph and re.fullmatch("B[1-8]*/S[0-8]*", rule):
        k, p, diagonal = re.fullmatch(r"(\d*)c(\d+)(d?)-f2b", geom).groups()
        rle = path.with_suffix(".out").read_text().split("#C llsss completion")[-1].split("!")[0] + "!"
        pops = verify(rle, rule, int(k or "1"), int(p), width, left, bool(diagonal), status["height"])
        populations = "/".join(map(str, pops))
    with (args.output / "commands.jsonl").open("a") as file:
        print(json.dumps(dict(name=name, command=command, sha256=sha, status=status)), file=file)
    record = dict(case=case, variant=variant, threads=1 if graph else args.threads, repeat=repeat,
                  goal="resume" if args.resume else args.goal, reason=status.get("reason", exit_code),
                  height=status.get("height", max(trace, default=0)),
                  cut=status.get("frontier_height", ""), wall_s=round(seconds, 6),
                  rss_mib=round(status.get("max_rss_bytes", rss) / 2**20, 2),
                  peak_nodes=max((n for n, cols in trace.values()), default=""),
                  peak_edges=max((sum(cols[1::2]) for n, cols in trace.values()), default=""),
                  phase_populations=populations, joins=len(re.findall(r"^Terminal cut ", stderr, re.M)),
                  dropped=sum(map(int, re.findall(r"^Cover \d+ dropped (\d+)", stderr, re.M))))
    if args.resume:
        seconds_by_row = re.findall(r"^Row (\d+).*?sec ([0-9.]+), cols:", stderr, re.M)
        record["row_s"] = seconds_by_row[-1][1] if len(seconds_by_row) >= 2 else ""
        if exit_code == 0 and (len(seconds_by_row) != 2 or int(seconds_by_row[-1][0]) != status["height"]):
            raise ValueError(("expected a single step from the given checkpoint", seconds_by_row))
    print(f"  {seconds:.4f}s {record['reason']} at {record['height']}, {record['rss_mib']:.2f} MiB", flush=True)
    return record, trace


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("-v", "--variant", action="append", required=True, help="LABEL=BINARY [EXTRA OPTIONS]")
    parser.add_argument("-o", "--output", type=Path, required=True, help="new output directory")
    parser.add_argument("-c", "--cases", default="1 2 3 4 5", help="space-separated IDs with optional :goal[:width]")
    parser.add_argument("-j", "--threads", type=int, default=20)
    parser.add_argument("-r", "--repeats", type=int, default=1)
    parser.add_argument("--goal", choices=("frontier", "return", "open"), default="frontier",
                        help="frontier sets --halts, return sets --return-by, open gives no height limit")
    parser.add_argument("--exact", action="store_true", help="compare all reported rows against the first variant")
    parser.add_argument("--resume", action="store_true", help="use original single-step checkpoints in cases 1..5")
    parser.add_argument("--checkpoints", type=Path, default=Path("benchmark-artifacts/checkpoints"))
    parser.add_argument("--max-memory", default="12GiB")
    parser.add_argument("--timeout", type=float, default=900)
    parser.add_argument("--limit-gib", type=int, default=34)
    args = parser.parse_args()
    variants = [s.split("=", 1) for s in args.variant]
    if not all(len(v) == 2 and re.fullmatch(r"[\w-]+", v[0]) for v in variants):
        parser.error("variants require LABEL=BINARY [OPTIONS]")
    if len(dict(variants)) != len(variants) or args.repeats < 1:
        parser.error("specify unique variant labels and at least one repeat")
    if (args.exact or args.resume or args.goal != "frontier") and "width_graph" in dict(variants):
        parser.error("the reserved width_graph label is for fresh frontier comparisons only")
    if args.goal != "frontier" and (args.exact or args.resume):
        parser.error("terminal searches do not have an equivalent persistent frontier")
    if args.limit_gib:
        hard = resource.getrlimit(resource.RLIMIT_AS)[1]
        resource.setrlimit(resource.RLIMIT_AS, (args.limit_gib * 2**30, hard))
    args.output.mkdir(exist_ok=False, parents=True)
    signal.signal(signal.SIGALRM, alarm)
    with (args.output / "timings.csv").open("x", newline="") as file:
        writer = None
        for case in args.cases.split():
            if not re.fullmatch(r"\d+(?::\d+){0,2}", case):
                parser.error(f"bad workload {case}")
            times = {v[0]: [] for v in variants}
            reference = None
            for repeat in range(1, args.repeats + 1):
                for label, program in variants[::1 if repeat % 2 else -1]:
                    result, trace = trial(args, case, label, program, repeat)
                    if not writer:
                        writer = csv.DictWriter(file, fieldnames=result.keys(), lineterminator="\n")
                        writer.writeheader()
                    writer.writerow(result)
                    file.flush()
                    if args.exact:
                        stop = result["reason"], result["height"]
                        if stop[0] not in {"completion", "halt", "exhausted"} or not trace:
                            raise ValueError(("incomplete", result))
                        if reference is None:
                            reference = stop, trace
                        diff = [h for h, counts in trace.items() if reference[1].get(h) != counts]
                        if diff or stop != reference[0]:
                            raise ValueError((case, label, stop, reference[0], diff))
                    if result["reason"] in {"completion", "halt", "exhausted", "bounded"}:
                        times[label].append(float(result.get("row_s", result["wall_s"])))
            for label, sample in times.items():
                if len(sample) == args.repeats:
                    print(f"case {case} {label} median {median(sample):.4f}s", flush=True)


if __name__ == "__main__":
    main()
