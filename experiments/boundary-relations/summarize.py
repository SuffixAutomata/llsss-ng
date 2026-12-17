"""Validate suite runs, extract terminal join counts and print summary tables."""

import argparse
from collections import defaultdict
import csv
import json
from math import gcd, inf
from pathlib import Path
import re
from statistics import median

from benchmark import CASES
from suite import GROUPS, VARIANTS


def trace_counts(log):
    # Preserve the literal cols string here as an additional check on the
    # numeric comparisons made by the timing driver.
    rows = re.findall(r"^Row (\d+).*?, (\d+) nodes, .*?cols: \[(.*)\]$", log, re.M)
    return {int(h): (int(nodes), cols) for h, nodes, cols in rows}


def collect(root, groups):
    # The join counts are sums over all layers and all joins in one run.
    for group in groups:
        directory = root / group
        reference = {}
        commands = [json.loads(line) for line in (directory / "commands.jsonl").read_text().splitlines()]
        with (directory / "timings.csv").open() as file:
            for record, cmd in zip(csv.DictReader(file), commands, strict=True):
                name = f"{record['variant']}-c{record['case'].replace(':', '_')}-{record['repeat']}"
                if name != cmd["name"]:
                    raise ValueError(("command out of order", group, name))
                log = (directory / f"{name}.log").read_text()
                if "--exact" in GROUPS[group][3]:
                    observed = trace_counts(log)
                    baseline = reference.setdefault(record["case"], observed)
                    if not observed or any(baseline.get(h) != v for h, v in observed.items()):
                        raise ValueError(("different frontier", group, name))
                parts = re.findall(r"^Terminal slice \d+ states (\d+) visits (\d+) emitted (\d+) reused (\d+)", log, re.M)
                fields = ("states", "visits", "emitted", "reused")
                extra = {f"join_{field}": sum(int(line[i]) for line in parts) if parts else ""
                         for i, field in enumerate(fields)}
                excluded = re.findall(r"^Terminal slice .* excluded (\d+)", log, re.M)
                extra["join_excluded"] = sum(map(int, excluded)) if excluded else ""
                blocked = re.findall(r"^Terminal slice .* blocked (\d+)", log, re.M)
                extra["join_blocked"] = sum(map(int, blocked)) if blocked else ""
                for field in ("hits", "writes"):
                    values = re.findall(r"^Terminal slice .* " + field + r" (\d+)", log, re.M)
                    extra["cache_" + field] = sum(map(int, values)) if values else ""
                cuts = re.findall(r"^Terminal cut (\d+) free (\d+) target (\d+) mode (\w+)", log, re.M)
                if len(cuts) != int(record["joins"]):
                    raise ValueError(("join count", name))
                modes = "/".join(c[3] for c in cuts)
                queries = "/".join(f"{h}+{free}->{end}" for h, free, end, _ in cuts)
                phases = dict(re.findall(r"^(.+) >> ([0-9.]+)$", log, re.M))
                yield dict(group=group, **record, mode=modes, queries=queries, **extra,
                           end_s=phases.get("end-tag propagation", ""),
                           terminal_s=phases.get("terminal boundary join", ""),
                           limited=log.count("exceeded limits"), binary_sha256=cmd["sha256"])


def cross_check(records):
    """A smaller right-background witness also fits every wider strip."""
    positives, negatives = defaultdict(set), defaultdict(set)
    for row in records:
        case, *sizes = row["case"].split(":")
        width, goal, rule, geom, left = CASES[case]
        if sizes:
            goal = int(sizes[0])
        if len(sizes) == 2:
            width = int(sizes[1])
        k, p, diagonal = re.fullmatch(r"(\d*)c(\d+)(d?)-f2b", geom).groups()
        tile = gcd(int(k or 1), int(p)) * (2 if diagonal else 1)
        target = goal * tile
        key = rule, geom, left
        reason, h = row["reason"], int(row["height"])
        if reason == "completion":
            if h % tile or (row["goal"] != "open" and h > target):
                raise ValueError(("invalid return height", key, h, target))
            positives[key].add((width, h))
            if row["variant"] == "original":
                # Ordinary earliest detection, including its restart tests.
                negatives[key].add((width, h - tile))
        elif reason == "exhausted":
            negatives[key].add((width, inf))
        elif reason == "bounded":
            negatives[key].add((width, target))
        elif reason == "halt":
            if h != target:
                raise ValueError(("halt at wrong height", key, h, target))
            negatives[key].add((width, h))
    for key, answers in positives.items():
        for width, height in answers:
            for w, h in negatives[key]:
                if width <= w and height <= h:
                    raise ValueError(("contradictory results", key, (width, height), (w, h)))


def validate(records, groups):
    by_key = defaultdict(list)
    programs = {}
    for row in records:
        key = row["group"], row["case"], row["variant"]
        by_key[key].append(row)
        kind = VARIANTS[row["variant"]][0]
        digest = row["binary_sha256"]
        if programs.setdefault(kind, digest) != digest:
            raise ValueError(("mixed executables", kind))
        reason = row["reason"]
        if reason == "memory_cap" and row["group"] in ("miss", "transfer", "larger", "budget", "budget_end",
                                                       "sharing_big", "deeper", "long_bounds", "reflect_big",
                                                       "reflect_hit", "highlife", "long_phase", "room",
                                                       "asymmetric", "open25", "room23", "room25", "middle16",
                                                       "high_bound", "high_open", "compact25"):
            continue  # Inconclusive resource-limited trial.
        if reason not in {"completion", "halt", "bounded", "exhausted", "timeout"}:
            raise ValueError(("incomplete run", key, reason))
        if ((reason == "bounded" and row["goal"] != "return") or
                (reason == "halt" and row["goal"] in {"open", "return"})):
            raise ValueError(("invalid outcome for this goal", key, reason))
        if reason == "completion" and kind != "graph":
            geometry = CASES[row["case"].split(":")[0]][3]
            period = int(re.search(r"c(\d+)", geometry)[1])
            populations = row["phase_populations"].split("/")
            if len(populations) != period or any(int(n) <= 0 for n in populations):
                raise ValueError(("unverified completion", key))
    expected = set()
    for group in groups:
        cases, variants, repeats, _ = GROUPS[group]
        for case in cases.split():
            for variant in variants.split():
                key = group, case, variant
                expected.add(key)
                if [int(r["repeat"]) for r in by_key[key]] != list(range(1, repeats + 1)):
                    raise ValueError(("missing or unordered trials", key))
                if any(r["goal"] == "resume" and not r.get("row_s") for r in by_key[key]):
                    raise ValueError(("missing step time", key))
    if set(by_key) != expected:
        raise ValueError(("unexpected trials", set(by_key) - expected))
    # These controls replace local arithmetic only. Compare the actual
    # query paths and totals, without requiring cache hits to repeat.
    local = {}
    for row in records:
        if row["group"] in ("cache", "masks"):
            totals = tuple(str(row[k]) for k in ("height", "reason", "queries", "mode", "join_visits",
                                                "join_states", "join_emitted", "join_reused"))
            if local.setdefault(row["case"], totals) != totals:
                raise ValueError(("different join work", row["case"], row["variant"]))
    cross_check(records)
    return by_key


def summary(by_key):
    for (group, case, variant), trials in by_key.items():
        seconds = [float(row.get("row_s") or row["wall_s"]) for row in trials]
        memory = [float(row["rss_mib"]) for row in trials]
        states = sorted({r["reason"] + ("" if r["reason"] == "timeout" else "@" + str(r["height"])) for r in trials})
        yield dict(group=group, case=case, variant=variant, trials=len(trials), results="/".join(states),
                   median_s=round(median(seconds), 6), min_s=min(seconds), max_s=max(seconds),
                   median_mib=median(memory), max_mib=max(memory))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path, help="output directory from suite.py or exported runs.csv")
    parser.add_argument("--groups", nargs="+", choices=GROUPS, default=list(GROUPS))
    parser.add_argument("--export", type=Path, help="save a single CSV of individual observations")
    args = parser.parse_args()
    if args.source.is_dir():
        records = list(collect(args.source, args.groups))
    else:
        with args.source.open() as file:
            records = [r for r in csv.DictReader(file) if r["group"] in args.groups]
    checked = validate(records, args.groups)
    if args.export:
        fields = list(dict.fromkeys(k for row in records for k in row))
        with args.export.open("w", newline="") as file:
            writer = csv.DictWriter(file, fieldnames=fields, lineterminator="\n")
            writer.writeheader()
            writer.writerows(records)
    print(f"{'group':<11} {'case':<10} {'variant':<12} {'n':>2} {'median s':>10} {'min s':>10} {'max s':>10} "
          f"{'med MiB':>10} {'max MiB':>10}  outcomes")
    for row in summary(checked):
        print("{group:<11} {case:<10} {variant:<12} {trials:>2} {median_s:>10.5f} {min_s:>10.5f} {max_s:>10.5f} "
              "{median_mib:>10.2f} {max_mib:>10.2f}  {results}".format(**row))


if __name__ == "__main__":
    main()
