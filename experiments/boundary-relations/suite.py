"""Reproduce one or more groups of the boundary-search measurements."""

import argparse
from pathlib import Path
from shlex import quote
import subprocess
import sys


# Program, switches. The original build is from b3e98b4.
VARIANTS = {
    "original": ("old", ""),
    "default": ("new", ""),
    "one": ("new", "--boundary-rows 1"),
    "two": ("new", "--boundary-rows 2"),
    "three": ("new", "--boundary-rows 3"),
    "gap3": ("new", "--boundary-rows 3 --boundary-gap 3"),
    "gap4": ("new", "--boundary-rows 3 --boundary-gap 4"),
    "strip2": ("new", "--return-strip 2"),
    "strip3": ("new", "--return-strip 3"),
    "combined": ("new", "--return-strip 2 --boundary-gap 3"),
    "cover": ("new", "--rolling-cover 1"),
    "cover3": ("new", "--boundary-rows 3 --boundary-gap 3 --rolling-cover 1"),
    "bounded": ("new", ""),
    "probe": ("new", "--probe-returns 12"),
    "probe_strip": ("new", "--probe-returns 12 --return-strip 3"),
    "probe4": ("new", "--probe-returns 4 --return-strip 3"),
    "probe6": ("new", "--probe-returns 6 --return-strip 3"),
    "probe8": ("new", "--probe-returns 8 --return-strip 3"),
    "probe9": ("new", "--probe-returns 9 --return-strip 3"),
    "probe10": ("new", "--probe-returns 10 --return-strip 3"),
    "probe11": ("new", "--probe-returns 11 --return-strip 3"),
    "probe13": ("new", "--probe-returns 13 --return-strip 3"),
    "tail0": ("new", "--terminal-rows 0"),
    "tail8": ("new", "--terminal-rows 8"),
    "width_graph": ("graph", ""),
    "signature": ("signature", ""),
    "failures": ("failures", ""),
    "adjacent": ("adjacent", ""),
    "both_masks": ("combined_mask", ""),
    "mirror": ("mirror", ""),
    "edge_join": ("new", "--return-strip 3 --boundary-gap 3"),
    "mirror_edge": ("mirror", "--return-strip 3 --boundary-gap 3"),
    "probe_both": ("new", "--probe-returns 12 --return-strip 3 --boundary-gap 3"),
    "walks": ("walks", "--boundary-rows 3"),
    "walks2": ("walks2", "--boundary-rows 3"),
    "walk_probe": ("walks", "--probe-returns 12 --return-strip 3"),
    "fixed_join": ("layered", "--probe-returns 12 --return-strip 3"),
    "fixed_walk": ("walks_layered", "--probe-returns 12 --return-strip 3"),
    "limb12": ("limb16", "--terminal-rows 12"),
    "limb14": ("limb16", "--terminal-rows 14"),
    "limb16": ("limb16", "--terminal-rows 16"),
    "roomy": ("roomy", ""),
    "large_cap": ("large_cap", "--return-strip 3 --boundary-gap 3"),
    "mirror_cap": ("mirror_cap", "--return-strip 3 --boundary-gap 3"),
    "mirror16": ("mirror16", "--terminal-rows 16 --return-strip 3 --boundary-gap 3"),
    "compact": ("compact", "--return-strip 3 --boundary-gap 3"),
    "mirror_short": ("mirror_compact", "--return-strip 3 --boundary-gap 3"),
    "long_edge": ("limb16", "--terminal-rows 16 --return-strip 3 --boundary-gap 3"),
    "long_probe": ("limb16", "--probe-returns 10 --terminal-rows 16 --return-strip 3"),
    "layered": ("layered", ""),
    "always": ("force_sharing", ""),
    "concrete": ("concrete", ""),
    "no_history": ("no_history", ""),
    "no_probe": ("no_probe", ""),
    "box12": ("new", "--terminal-rows 12"),
    "single12": ("concrete", "--terminal-rows 12"),
    "no_hist12": ("no_history", "--terminal-rows 12"),
    "no_probe12": ("no_probe", "--terminal-rows 12"),
}

# Cases, programs, repeats, extra benchmark arguments.
GROUPS = {
    "fresh": ("1 2 3 4 5 7", "original three", 5, "--exact"),
    "hard": ("6 8 13", "original three", 3, "--exact"),
    "resume": ("1 2 3 4 5", "original one", 5, "--exact --resume"),
    "open": ("7 13", "original three probe probe_strip", 3, "--goal open"),
    "miss": ("1 9", "original three probe", 3, "--goal open --timeout 50"),
    "bound": ("1:84 2:36 3:68 4:55 5:65 5:67 7:81 7:82 8:75 13:52 13 6:111", "bounded", 3, "--goal return"),
    "gap": ("1 3 4 5", "gap4", 3, ""),
    "gap_long": ("6 8", "gap3", 3, ""),
    "pairs": ("1 8", "strip2", 3, ""),
    "triples": ("7 13", "strip3", 3, ""),
    "cyclic": ("10 11 12", "original cover cover3", 3, "-j 1 --timeout 10"),
    "cycles_base": ("10 11 12", "one three gap3", 3, "-j 1 --timeout 10"),
    "wide": ("4:24:15 4:24:60 4:24:240", "original three width_graph", 5, "-j 1"),
    "wide20": ("4:24:15 4:24:60 4:24:240", "original three", 5, ""),
    "schedule": ("7 13", "probe4 probe6 probe8 probe9 probe10 probe11 probe_strip probe13", 3, "--goal open"),
    "larger": ("14", "probe_strip", 3, "--goal open"),
    "ablation": ("1 2 3 4 5", "default two", 3, "--exact"),
    "cuts": ("7:81 13:52 13", "tail0 tail8 bounded", 3, "--goal return"),
    "sharing": ("3:68 5:65", "bounded layered", 3, "--goal return"),
    "sharing_big": ("13:52 13", "bounded always", 3, "--goal return --timeout 45"),
    "phase": ("7:82", "box12 single12 no_hist12 no_probe12", 3, "--goal return"),
    "phase_big": ("13", "box12 single12 no_hist12 no_probe12", 3, "--goal return --timeout 60"),
    "transfer": ("15 16 17 18 19 20", "three probe", 2, "--goal open --timeout 15"),
    "decision": ("1:84 7:81 8:75", "original three", 3, "--exact"),
    "mixed": ("8", "combined", 3, ""),
    "budget": ("3:68 4:55 5:65", "original three", 2, "--max-memory 1GiB --timeout 90"),
    "compatible": ("5:65 8:75 13", "bounded signature", 3, "--goal return"),
    "budget_end": ("3:68 4:55 5:65", "bounded", 2, "--goal return --max-memory 1GiB --timeout 90"),
    "deeper": ("2:43 3:75 4:65 5:73", "bounded", 2, "--goal return --timeout 180"),
    "long_bounds": ("6:120 8:150", "bounded", 2, "--goal return --timeout 300"),
    "reflected": ("4:55 18:49", "bounded mirror", 3, "--goal return --timeout 90"),
    "reflect_big": ("18:53", "edge_join mirror_edge", 2, "--goal return --max-memory 12GiB --timeout 120"),
    "reflect_hit": ("18:53:25", "mirror_edge", 2, "--goal return --max-memory 14GiB --timeout 160"),
    "highlife": ("16", "probe_both", 1, "--goal open --max-memory 8GiB --timeout 120"),
    "learn": ("7:82 16:38", "three walks walks2", 3, "--timeout 60"),
    "learn_open": ("7 13", "probe_strip walk_probe", 2, "--goal open --timeout 60"),
    "long_phase": ("7:82 13", "box12 limb12 limb14 limb16", 2, "--goal return --max-memory 8GiB --timeout 90"),
    "room": ("5:73 2:43", "roomy", 2, "--goal return --timeout 165"),
    "asymmetric": ("18:53 18:53:24 18:52:25 18:53:25", "long_edge", 2,
                   "--goal return --max-memory 12GiB --timeout 120"),
    "open25": ("18:100:25", "long_probe", 2, "--goal open --max-memory 10GiB --timeout 120"),
    "no_share": ("4:55 18:49", "layered", 3, "--goal return --timeout 90"),
    "room23": ("18:53", "large_cap compact", 2, "--goal return --max-memory 12GiB --timeout 90"),
    "room25": ("18:53:25", "large_cap mirror_cap mirror_short", 2, "--goal return --max-memory 14GiB --timeout 90"),
    "middle16": ("18:53:24 18:53:25", "mirror16", 2, "--goal return --max-memory 12GiB --timeout 120"),
    "high_bound": ("16:54 16:55", "bounded long_edge", 2, "--goal return --max-memory 10GiB --timeout 90"),
    "high_open": ("16", "three probe probe_both", 1, "--goal open --max-memory 10GiB --timeout 120"),
    "compact25": ("18:53:25", "compact", 2, "--goal return --max-memory 14GiB --timeout 90"),
    "learn_control": ("13", "fixed_join fixed_walk", 3, "--goal open --timeout 60"),
    "cache": ("5:65 7:82 8:75 13", "bounded failures", 3, "--goal return --timeout 90"),
    "masks": ("5:65 7:82 8:75 13", "bounded adjacent signature both_masks", 3, "--goal return --timeout 90"),
}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--old", type=Path, required=True, help="baseline rlife")
    parser.add_argument("--new", type=Path, required=True, help="rlife with the boundary solver")
    parser.add_argument("--graph", type=Path, help="standalone width_graph, needed for wide")
    parser.add_argument("--controls", type=Path, help="directory of alternative builds from controls.py")
    parser.add_argument("--checkpoints", type=Path, help="directory of input files for the resume group")
    parser.add_argument("-o", "--output", type=Path, required=True)
    parser.add_argument("groups", nargs="+", choices=GROUPS)
    args = parser.parse_args()
    for group in args.groups:
        cases, variants, repeats, flags = GROUPS[group]
        cmd = [sys.executable, "-B", Path(__file__).with_name("benchmark.py"),
               "-o", args.output / group, "-c", cases, "-r", str(repeats), *flags.split()]
        if "--max-memory" not in cmd:
            cmd.extend(["--max-memory", "16GiB"])
        if args.checkpoints and group == "resume":
            cmd.extend(["--checkpoints", args.checkpoints])
        for label in variants.split():
            program, switches = VARIANTS[label]
            if program in ("old", "new", "graph"):
                path = getattr(args, program)
            else:
                path = args.controls and args.controls / program / "rlife"
            if not path or not path.is_file():
                parser.error(f"missing binary for {label}")
            cmd.extend(["-v", f"{label}={quote(str(path.resolve()))} {switches}"])
        print(f"Group {group}", flush=True)
        subprocess.run(cmd, check=True)


if __name__ == "__main__":
    main()
