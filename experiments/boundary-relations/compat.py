"""Exercise old-to-new and new-to-old restart paths using two real binaries."""

import argparse
import json
from pathlib import Path
import subprocess
import tempfile

from benchmark import parse_trace


def search(directory, binary, args, limit, save=None, block=False):
    status = directory / "status.json"
    command = [binary, "llsss", "--threads", "3", "--partials", "none",
               "--halts", f"w_pos:{limit}", "--status-output", status, *args]
    if block:
        command.extend(["--boundary-rows", "3"])
    if save:
        command.extend(["--savedir", directory, "--search-name", save, "--save", "final"])
    else:
        command.extend(["--save", "none"])
    run = subprocess.run(command, text=True, capture_output=True, cwd=directory, timeout=60)
    if run.returncode:
        raise ValueError((command, run.stderr[-400:]))
    info = json.loads(status.read_text())
    if info["reason"] not in ("completion", "halt", "exhausted"):
        raise ValueError(info)
    return (info["reason"], info["height"]), parse_trace(run.stderr)


def agree(reference, run):
    end, trace = reference
    other_end, other = run
    if other_end != end or not other or any(trace.get(h) != row for h, row in other.items()):
        raise ValueError((reference, run))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("old", type=Path)
    parser.add_argument("new", type=Path)
    args = parser.parse_args()
    old, new = args.old.resolve(), args.new.resolve()
    cases = [
        ("B3/S12", "3c7-f2b", "odd", 12, 25, 34),
        ("B3578/S24678", "c6d-f2b", "gse", 6, 14, 17),
        ("B3/S23", "c4d-f2b", "bg", 6, 19, 29),
        ("B34ar5in/S2i3-i4-nwz5ceny6cei7e8", "2c5-f2b", "odd", 10, 25, 34),
    ]
    checks = 0
    with tempfile.TemporaryDirectory() as temp:
        directory = Path(temp)
        for num, (rule, geometry, edge, width, cut, goal) in enumerate(cases):
            fresh = ["--filters", "bcaf", "--rule", rule, "--left-edge", edge, geometry, f"@bg({width})"]
            target = search(directory, old, fresh, goal)
            for tag, sender, receiver in (("forward", old, new), ("backward", new, old)):
                name = f"x{num}{tag}"
                (reason, h), _ = search(directory, sender, fresh, cut, save=name, block=sender == new)
                if reason != "halt":
                    raise ValueError((name, reason, h))
                saved = directory / f"{name}_{h}"
                agree(target, search(directory, receiver, ["--load", saved], goal, block=receiver == new))
                checks += 1
                if num == 0:
                    parts = directory / name
                    subprocess.run([sender, "partition", "--load", saved, "--parts", "2",
                                    "--boundary-slack", "0", "--output", parts],
                                   check=True, cwd=directory, capture_output=True, timeout=60)
                    files = list(parts.glob("*.rlp"))
                    if len(files) != 2:
                        raise ValueError(files)
                    for part in files:
                        load = ["--load", part]
                        agree(search(directory, old, load, goal), search(directory, new, load, goal, block=True))
                        checks += 1
    print(f"{checks} cross-version comparisons passed")


if __name__ == "__main__":
    main()
