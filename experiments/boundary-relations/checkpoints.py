"""Verify the local historical inputs, recreate them or check the published counts."""

import argparse
import csv
import hashlib
from pathlib import Path
import subprocess
import tempfile

from benchmark import CASES, INPUTS


# The solver serializes job options, including paths. A regenerated file
# can represent the same search and have a different byte checksum.
SHA256 = {
    "1": "a21e1b1148a688ee84373bdb321f8d884f25e44b21451ac6b78e09f40e3e97b2",
    "2": "f2aa4221da5b95b82f4aa07ecf6a7c4d8e3e82ca1957f95bab5cf2d9cd3d0744",
    "3": "5ebc076a62f3dac03aed87c9a52cab9c642d8be912bfb3c759305dfa3bb48541",
    "4": "2c3bd91f38027729c6f5dd58cfce481b3a718bd64ce35096a7b03d89b1a72c9e",
    "5": "a63fbffff23485a1f5457b6d1c615b50724b65009797b2440a7a6b4d187fd963",
}


def regenerate(solver, case, path, block=None, log=None):
    name, start = path.name.split("_")
    width, goal, rule, geometry, left = CASES[case]
    options = ["--boundary-rows", str(block)] if block else []
    with tempfile.TemporaryDirectory(dir=path.parent) as temp:
        subprocess.run([solver, "llsss", "--rule", rule, "--filters", "bcaf", "--left-edge", left,
                        "--threads", "20", "--partials", "none", "--right-edge", "bg",
                        "--halts", f"w_pos:{goal}", "--save", f"every:{start}", "--savedir", temp,
                        "--search-name", name, *options, geometry, f"@bg({width})"], check=True, stdout=log)
        (Path(temp) / path.name).rename(path)


def reference(file, name):
    with Path(__file__).with_name(file).open() as stream:
        return [row[1:] for row in csv.reader(stream) if row[0] == name]


def measure(probe, mode, *paths):
    process = subprocess.run([probe, f"--{mode}", *paths], text=True, check=True, stdout=subprocess.PIPE)
    return [row for row in csv.reader(process.stdout.splitlines()) if row[0] in (mode, "forced")]


def compare(probe, path, product):
    labels, = reference("window_labels.csv", path.name)
    observed, = measure(probe, "labels", path)
    if observed[1:] != [labels[0], *labels[2:6]]:
        raise ValueError(("labels", path, labels, observed))
    columns = reference("column_histories.csv", path.name)
    got = [row[1:] for row in measure(probe, "columns", path)]
    if len(got) != 2 or [r + ["0"] * (len(columns[0]) - len(r)) for r in got] != columns:
        raise ValueError(("columns", path, columns, got))
    if product:
        pairs = reference("window_matches.csv", path.name)
        expected = [["product", *row] for row in pairs] or [["forced", labels[0], labels[1], labels[7]]]
        got = measure(probe, "product", path)
        if got != expected:
            raise ValueError(("product", path, expected, got))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--create", type=Path, metavar="ORIGINAL_RLIFE", help="generate inputs in a new directory")
    parser.add_argument("--probe", type=Path, metavar="WINDOW_PRODUCT", help="check label and history counts")
    parser.add_argument("--product", action="store_true", help="also check rolling path products (large)")
    parser.add_argument("--cases", nargs="+", choices=INPUTS, default=list(INPUTS))
    args = parser.parse_args()
    if args.product and not args.probe:
        parser.error("--product needs --probe")
    if args.create:
        args.directory.mkdir(parents=True)
    for case in args.cases:
        path = args.directory / INPUTS[case]
        if args.create:
            regenerate(args.create, case, path)
        if args.probe:
            compare(args.probe, path, args.product)
        elif not args.create:
            sha = hashlib.sha256()
            with path.open("rb") as stream:
                for block in iter(lambda: stream.read(1048576), b""):
                    sha.update(block)
            if sha.hexdigest() != SHA256[case]:
                raise ValueError(("different from original input", path, sha.hexdigest()))
        print(path, "OK", flush=True)


if __name__ == "__main__":
    main()
