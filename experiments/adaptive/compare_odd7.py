"""Recheck selected complete parts of the archived odd width-27 HighLife run."""

import argparse
import csv
from datetime import datetime, timezone
from hashlib import sha256
import json
import os
from pathlib import Path
import signal

import odd7


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--current", type=Path, default=Path("build/odd7"))
    parser.add_argument("--prior", type=Path, help="same executable built with prior_transfer")
    parser.add_argument("--indices", default="1,30,17,6,8,28", help="zero-based part numbers")
    parser.add_argument("--interval", type=int, default=180)
    args = parser.parse_args()

    source = odd7.HERE / "profiles" / "high3c7_odd27.jsonl"
    header, *whole = map(json.loads, source.read_text().splitlines())
    odd7.audit(header, whole, True)
    width, parts, threads = (header[k] for k in ("width", "parts", "threads"))
    indices = list(map(int, args.indices.split(",")))
    if len(set(indices)) != len(indices) or not set(indices) <= set(range(parts)):
        parser.error("expected distinct indices from 0 to 31")
    if sorted(os.sched_getaffinity(0)) != header["cpus"]:
        parser.error("use taskset -c 0-15 to match the archived measurement")
    binaries = [("current", args.current.resolve())]
    if args.prior:
        binaries.insert(0, ("prior_transfer", args.prior.resolve()))
    args.directory.mkdir(parents=True, exist_ok=False)
    signal.signal(signal.SIGALRM, odd7.alarm)
    stats = ("choices", "kept", "loops", "deepest")
    with (args.directory / "measured.csv").open("x", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=[
            "width", "part", "parts", "threads", "mode", "seconds", "peak_mib", *stats,
            "started_utc", "sha256", "checkpoints"], lineterminator="\n")
        writer.writeheader()
        for index, i in enumerate(indices):
            for kind, binary in binaries[::(-1 if index % 2 else 1)]:
                digest = sha256(binary.read_bytes()).hexdigest()
                stamp = datetime.now(timezone.utc).isoformat()
                print(stamp, kind, "part", i, flush=True)
                previous = None
                saves = 0
                while True:
                    trace = args.directory / f"{i}-{kind}-{saves}"
                    cmd = [str(binary), str(width), str(i), str(parts), str(threads),
                           "--interval", str(args.interval)]
                    if previous:
                        cmd.extend(["--resume", str(odd7.resume_trace(trace, previous))])
                    report = odd7.progress(width, i, parts, [previous] if previous else [])
                    seconds, rss, code = odd7.measure(cmd, 3600, trace, on_line=report)
                    odd7.require(code == 0, f"check {trace}.out and .log")
                    roots, result = odd7.parse(trace, width, i, parts)
                    odd7.require(roots == header["roots"], "different initial domain")
                    result.update(started=stamp, seconds=round(seconds, 6), rss_bytes=rss)
                    if previous:
                        odd7.combine(result, previous)
                    odd7.check_part(header, i, result)
                    if "resume" not in result:
                        break
                    previous = result
                    saves += 1
                    print("checkpoint", saves, odd7.choices_rate(result), flush=True)
                odd7.require(all(result[k] == whole[i][k] for k in stats), "different decisions")
                row = dict(width=width, part=i, parts=parts, threads=threads, mode=kind,
                           seconds=result["seconds"], peak_mib=round(result["rss_bytes"] / 2**20, 2),
                           started_utc=stamp, sha256=digest, checkpoints=saves)
                row.update((k, result[k]) for k in stats)
                writer.writerow(row)
                stream.flush()
                print(kind, i, "matched", odd7.choices_rate(result), flush=True)


if __name__ == "__main__":
    main()
