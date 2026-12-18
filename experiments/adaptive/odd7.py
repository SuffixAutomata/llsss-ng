#!/usr/bin/env python3
"""Run or audit disjoint parts of odd-symmetric HighLife 3c/7 on Linux."""

import argparse
import csv
from datetime import datetime, timezone
from hashlib import sha256
from itertools import groupby
import json
import os
from pathlib import Path
import re
import signal
import sys
from tempfile import NamedTemporaryFile
import time

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "boundary-relations"))
from benchmark import alarm, measure
from montage import recover, verify
sys.path.pop(0)


def require(ok, error):
    if not ok:
        raise ValueError(error)


def save_rle(path, text):
    # The launcher uses a finished RLE as its completion signal. Publish
    # the file only after writing all of it, without replacing old data.
    with NamedTemporaryFile(mode="w", dir=path.parent) as tmp:
        tmp.write(text)
        tmp.flush()
        os.link(tmp.name, path)


def evolve(a, b, c, bits):
    """Direct HighLife count, mirroring through bit zero. Check the outside column too."""
    out = 0
    for x in range(bits + 1):
        center = (b >> x) & 1
        n = sum((row >> abs(j)) & 1 for row in (a, b, c) for j in (x - 1, x, x + 1)) - center
        if n == 3 or n == (2 if center else 6):
            out |= 1 << x
    return out


def first_rows(bits):
    """Rebuild the entire first domain without calling the C++ transfer code."""
    # F(0,0,Y) is the set of centers of triples of consecutive live
    # cells in Y. At the first column the neighbor on each side is Y[1].
    def triples(y):
        return y & (y >> 1) & ((y << 1) | ((y >> 1) & 1))

    def images(x):
        # All possible F(0,x,U) for a fixed x. Read U from left to
        # right. Keep the last pair of U bits and a Python integer whose
        # set bits index all output prefixes possible with that pair.
        states = [1] * 4
        for j in range(bits):
            nxt = [0] * 4
            sides = ((x >> abs(j - 1)) & 1) + ((x >> (j + 1)) & 1)
            center = (x >> j) & 1
            for pair, prefixes in enumerate(states):
                # U[-1] = U[1] at the odd axis. U[bits] = 0 on the right.
                choices = (pair & 1,) if j == 0 else (0,) if j + 1 == bits else (0, 1)
                for u in choices:
                    n = sides + pair.bit_count() + u
                    live = n == 3 or n == (2 if center else 6)
                    nxt[(pair >> 1) | (u << 1)] |= prefixes << (live << j)
            states = nxt
        # With the top row blank the outside column has at most two neighbors.
        return states[0] | states[1]

    initial = {x for x in range(1 << bits) if not triples(x)}
    # At the blank cut the four known-output phases run 0 -> 3 -> 2
    # -> 1 -> 0. Edges leaving 3, 2 and 1 pass through one hidden row.
    domains = [initial] * 4
    changed = True
    while changed:
        changed = False
        for i in (3, 2, 1, 0):
            mask = 0
            for x in domains[i]:
                mask |= images(x)
            reached = set()
            while mask:
                y = (mask & -mask).bit_length() - 1
                reached.add(triples(y) if i else y)
                mask &= mask - 1
            if not domains[i - 1] <= reached:
                domains[i - 1] = domains[i - 1] & reached
                changed = True
    return sorted(domains[0] - {0})


def check_prefix(prefix, selected, bits):
    require(prefix[:14] == [0] * 14, "initial blank window")
    if len(prefix) > 14:
        require(prefix[14] in selected, "prefix outside its part")
    zeros = 0
    for i in range(14, len(prefix)):
        c = prefix[i]
        require(0 <= c < 1 << bits, f"row {i} outside the strip")
        zeros = 0 if c else zeros + 1
        require(zeros < 14, "unexpected return in maximum prefix")
        y = evolve(prefix[i - 14], prefix[i - 7], c, bits)
        require(y == prefix[i - 4], f"HighLife equation failed at row {i}")


def render(width, prefix, complete=False):
    """Render the recorded cut in the solver's seven-phase montage format."""
    h, pad = len(prefix), (width + 3) // 2
    rows = []
    for start in range(0, h, 7):
        panels = []
        for t in range(7):
            i = start + 3 * t % 7
            value = prefix[i] if i < h else 0
            panels.append("".join("o" if value >> abs(x) & 1 else "b" for x in range(-pad, pad + 1)))
        rows.append(("b" * 16).join(panels))
    text = f"#C HighLife 3c/7 odd width {width}. Physical phases 0 to 6 from left to right.\n"
    if complete:
        text += f"#C Completion at {h} flattened rows.\n"
    else:
        text += (f"#C Partial prefix of {h} flattened rows including 14 initial blanks.\n"
                 "#C Cells beyond the cut are unknown. This is an incomplete pattern.\n")
    text += f"x = {len(rows[0])}, y = {len(rows)}, rule = B36/S23\n"
    column = 0
    for symbol, group in groupby("$".join(row.rstrip("b") for row in rows) + "!"):
        n = sum(1 for _ in group)
        token = (str(n) if n > 1 else "") + symbol
        if column + len(token) > 70:
            text += "\n"
            column = 0
        text += token
        column += len(token)
    text += "\n"
    # Decode into physical coordinates, including the phase origins.
    phases = recover(text, "B36/S23", 3, 7, pad + 1, "odd", False, h)
    for t, cells in enumerate(phases):
        expected = {(x, (i - 3 * t) // 7) for i in range(3 * t % 7, h, 7)
                    for x in range(-pad, pad + 1) if prefix[i] >> abs(x) & 1}
        require(cells == expected, f"RLE mismatch at phase {t}")
    return text


def check_completion(text, expected_width):
    width = int(re.search(r"HighLife 3c/7 odd width (\d+)", text)[1])
    h = int(re.search(r"Completion at (\d+) flattened rows", text)[1])
    require(width in range(19, 30, 2) and expected_width in (None, width), "wrong completion width")
    params = text, "B36/S23", 3, 7, (width + 1) // 2 + 2, "odd", False, h
    for cells in recover(*params):
        require(all(abs(x) <= width // 2 and (-x, y) in cells for x, y in cells), "outside odd strip")
    populations = verify(*params)
    print(f"Verified a completion at width {width} with phase populations {populations}.")


def check_part(header, i, r):
    roots, count = header["roots"], header["parts"]
    require(r["part"] == i, "missing or repeated part")
    selected = roots[i::count]
    require(r["selected"] == selected, "missing roots")
    require(("resume" in r or len(selected) <= r["choices"]) and
            0 <= r["loops"] <= r["kept"] <= r["choices"], "impossible counters")
    require(len(r["prefix"]) == r["deepest"] and bool(r["kept"]) == (r["deepest"] > 14), "depth")
    check_prefix(r["prefix"], selected, (header["width"] + 1) // 2)


def audit(header, records, complete):
    width, count, roots = header["width"], header["parts"], header["roots"]
    bits = (width + 1) // 2
    require(header["query"] == "B36/S23 3c7-f2b odd" and width in range(19, 30, 2), "wrong query")
    require(0 < count <= len(roots) and roots == sorted(set(roots)), "invalid root list")
    require(all(0 < x < 1 << bits and not evolve(0, 0, x, bits) for x in roots), "illegal first row")
    require(len(records) <= count, "too many parts")
    for i, r in enumerate(records):
        check_part(header, i, r)
        require("resume" not in r or i == len(records) - 1, "continued past an unfinished part")
    if not complete:
        return
    done = len(records) - int(bool(records and "resume" in records[-1]))
    require(done == count, f"incomplete, only {done}/{count} parts")
    require(roots == first_rows(bits), "independently computed initial domain disagrees")
    total = {k: sum(r[k] for r in records) for k in ("choices", "kept", "loops", "seconds")}
    require(sorted(x for r in records for x in r["selected"]) == roots, "partition coverage")
    total["deepest"] = max(r["deepest"] for r in records)
    total["peak_mib"] = max(r["rss_bytes"] for r in records) / 2**20
    # Where we have a one-process run, the entire search must agree.
    with (HERE / "results" / "deep.csv").open() as stream:
        for row in csv.DictReader(stream):
            if (row["rule"], row["k"], row["p"], row["edge"], int(row["width"]), row["by"], row["mode"]) == (
                    "B36/S23", "3", "7", "odd", bits + 2, "", "auto"):
                require(row["reason"] == "exhausted" and all(
                    int(row[k]) == total[k] for k in ("choices", "kept", "loops", "deepest")),
                    f"disagreement with {row['id']}")
                print("matched unsplit", row["id"])
    print(f"odd width {width}, {len(roots)} roots in {count} parts, exhausted", json.dumps(total))
    print(f"Finished at {total['choices']/total['seconds']/1e6:.2f} M choices/s overall"
          f" | {depth_text(total['deepest'])} | {elapsed_text(total['seconds'])}")


def parse(path, width, part, parts):
    trace = path.with_suffix(".out")
    raw = trace.read_bytes()
    lines = raw.decode().splitlines()
    require(lines and lines[-1].startswith(("empty-part ", "saved-part ")), "missing end record")
    state, *fields = lines[-1].split()
    w, i, n, choices, kept, loops, deepest, *rest = map(int, fields)
    require((w, i, n) == (width, part, parts), "different experiment")
    data = {}
    for key in ("roots", "selected", "prefix"):
        line, = (line for line in lines if line.startswith(key + " "))
        data[key] = list(map(int, line.split()[1:]))
    pending = [line.split()[2:] for line in lines if line.startswith("pending ")]
    if state == "saved-part":
        require(rest == [len(pending)] and pending, "missing pending jobs")
        # An entire suffix is transferred at once. A given prefix
        # can therefore have at most one owner when work stops.
        require(len(set(map(tuple, pending))) == len(pending), "overlapping pending jobs")
        require(max(map(len, pending)) + 14 <= deepest, "pending prefix exceeds recorded depth")
        data["resume"] = dict(trace=trace.name, sha256=sha256(raw).hexdigest(), jobs=len(pending))
    else:
        require(not pending and not rest, "unprocessed work")
    return data.pop("roots"), dict(data, part=i, choices=choices, kept=kept, loops=loops, deepest=deepest)


def resume_trace(path, previous):
    info = previous["resume"]
    trace = path.with_name(info["trace"])
    require(sha256(trace.read_bytes()).hexdigest() == info["sha256"], "corrupt checkpoint trace")
    return trace


def combine(result, previous):
    require(previous["selected"] == result["selected"], "different roots on resume")
    for key in ("choices", "kept", "loops"):
        result[key] += previous[key]
    result["seconds"] = round(previous["seconds"] + result["seconds"], 6)
    result["rss_bytes"] = max(previous["rss_bytes"], result["rss_bytes"])
    result["started"] = previous["started"]
    if previous["deepest"] >= result["deepest"]:
        result.update(deepest=previous["deepest"], prefix=previous["prefix"])


def depth_text(depth):
    return f"deepest {depth} rows (height {(depth + 6) // 7})"


def elapsed_text(seconds):
    hours, left = divmod(int(seconds), 3600)
    return f"{hours}:{left//60:02}:{left%60:02} elapsed"


def progress(width, i, count, records):
    """Aggregate the last worker report and all completed child timings."""
    done = sum(r["choices"] for r in records)
    spent = sum(r["seconds"] for r in records)
    deepest = max((r["deepest"] for r in records), default=14)
    started = time.monotonic()
    label = f"w{width} part {i + 1}/{count}"

    def report(line):
        if not line.startswith("row cycles:"):
            return
        match = re.search(r"at least (\d+) choices.*deepest reported (\d+), (\S+) M choices/s", line)
        if not match:
            print(label, line.rstrip(), flush=True)
            return
        choices = done + int(match[1])
        seconds = spent + (time.monotonic() - started)
        depth = max(deepest, int(match[2]))
        print(f"{datetime.now().astimezone():%H:%M:%S} {label} | {float(match[3]):.2f} M choices/s recent"
              f" | {choices / seconds / 1e6:.2f} M/s overall | {choices:,} tried"
              f" | {depth_text(depth)} | {elapsed_text(seconds)}", flush=True)

    return report


def choices_rate(r):
    return f"{r['choices']:,} in {r['seconds']:.3f}s, {r['choices']/r['seconds']/1e6:.2f} M choices/s"


def run(args, header, records):
    path = args.file.resolve()
    path.parent.mkdir(parents=True, exist_ok=True)
    binary = args.binary.resolve()
    setup = dict(query="B36/S23 3c7-f2b odd", width=args.width, parts=args.parts, threads=args.threads,
                 cpus=sorted(os.sched_getaffinity(0)), sha256=sha256(binary.read_bytes()).hexdigest())
    if header:
        require(setup == {k: v for k, v in header.items() if k != "roots"},
                "the query, partition, binary or CPU allocation changed")
        audit(header, records, False)
    signal.signal(signal.SIGALRM, alarm)
    while True:
        previous = records[-1] if records and "resume" in records[-1] else None
        i = len(records) - int(previous is not None)
        if i == args.parts:
            break
        if args.pause_file and args.pause_file.exists():
            print(f"Paused after {i}/{args.parts} complete parts. The search is incomplete.", flush=True)
            raise SystemExit(0)
        start = datetime.now(timezone.utc)
        trace = path.with_name(f"{path.stem}-{i:03}-{start:%Y%m%dT%H%M%S%f}")
        action = "resuming" if previous else "starting"
        print(start.isoformat(), action, "part", i + 1, "of", args.parts, trace.name, flush=True)
        cmd = [str(binary), str(args.width), str(i), str(args.parts), str(args.threads)]
        if args.interval:
            cmd.extend(["--interval", str(args.interval)])
        if args.pause_file:
            cmd.extend(["--pause-file", str(args.pause_file)])
        if previous:
            cmd.extend(["--resume", str(resume_trace(path, previous))])
        report = progress(args.width, i, args.parts, records) if args.progress else None
        seconds, rss, code = measure(cmd, args.timeout, trace, on_line=report)
        if code == 1:
            line = trace.with_suffix(".out").read_text().splitlines()[-1]
            require(line.startswith("completion "), "missing witness")
            prefix = list(map(int, line.split()[1:]))
            require(prefix[:14] == prefix[-14:] == [0] * 14 and prefix[14], "bad return")
            text = render(args.width, prefix, complete=True)
            check_completion(text, args.width)
            result = path.with_suffix(".completion.rle")
            save_rle(result, text)
            print(f"Saved {result}", flush=True)
            raise SystemExit(0)
        require(code == 0, f"part {i} exited with {code}, inspect {trace}.out and .log")
        roots, result = parse(trace, args.width, i, args.parts)
        if not header:
            header = dict(setup, roots=roots)
        require(roots == header["roots"], "initial domains changed")
        result.update(started=start.isoformat(), seconds=round(seconds, 6), rss_bytes=rss)
        if previous:
            combine(result, previous)
        check_part(header, i, result)
        records[i:] = [result]
        # Install a checked checkpoint or completed part only after a
        # clean exit. A kill leaves the previous trace and manifest intact.
        tmp = path.with_name(trace.name + ".tmp")
        with tmp.open("x") as stream:
            for obj in [header, *records]:
                print(json.dumps(obj, separators=(",", ":")), file=stream)
        tmp.replace(path)
        state = f"saved {result['resume']['jobs']} jobs" if "resume" in result else "empty"
        elapsed = sum(r["seconds"] for r in records)
        tried = sum(r["choices"] for r in records)
        print(f"w{args.width} part {i+1}/{args.parts} {state} | {choices_rate(result)}"
              f" | peak {result['rss_bytes'] / 2**20:.1f} MiB", flush=True)
        print(f"{tried/elapsed/1e6:.2f} M/s overall | {tried:,} tried"
              f" | {depth_text(max(r['deepest'] for r in records))} | {elapsed_text(elapsed)}", flush=True)
    return header


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("file", type=Path, help="JSON Lines manifest, one run per width")
    parser.add_argument("--binary", type=Path, help="run missing parts with odd7, otherwise only audit")
    parser.add_argument("--rle", type=Path, help="save the longest recorded prefix or check an existing RLE")
    parser.add_argument("--width", type=int, choices=range(19, 30, 2))
    parser.add_argument("--parts", type=int, default=16)
    parser.add_argument("--threads", type=int, default=16)
    parser.add_argument("--interval", type=int, default=0, help="checkpoint every N seconds of search")
    parser.add_argument("--progress", action="store_true", help="print recent speed, overall speed and deepest prefix")
    parser.add_argument("--pause-file", type=Path, help="save and stop if this path exists")
    parser.add_argument("--timeout", type=float, default=86400)
    args = parser.parse_args()
    completion = args.file.with_suffix(".completion.rle")
    if completion.exists():
        check_completion(completion.read_text(), args.width)
        return
    header, records = None, []
    if args.file.exists():
        header, *records = map(json.loads, args.file.read_text().splitlines())
        require(args.width in (None, header["width"]), "wrong manifest width")
    if args.binary:
        if not args.width or min(args.parts, args.threads, args.timeout) <= 0 or args.interval < 0:
            parser.error("supply --width, positive part, thread and time limits, and a nonnegative interval")
        header = run(args, header, records)
    elif not header:
        parser.error("a saved manifest or --binary is required")
    audit(header, records, True)
    if args.rle:
        prefix = max((r["prefix"] for r in records), key=len)
        text = render(header["width"], prefix)
        if args.rle.exists():
            require(args.rle.read_text() == text, "saved RLE differs from the deepest prefix")
        else:
            save_rle(args.rle, text)
            print(f"Saved the deepest partial to {args.rle}")


if __name__ == "__main__":
    try:
        main()
    except (ValueError, OSError) as exc:
        raise SystemExit(f"odd7: {exc}") from exc
