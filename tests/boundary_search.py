"""End-to-end tests for joint extensions and small rolling cuts."""

import json
import os
from pathlib import Path
import re
import signal
import subprocess
import sys
import tempfile


binary = Path(sys.argv[1]).resolve()


def require(condition, detail):
    if not condition:
        raise RuntimeError(detail)


def run(*args, rows=None, workers=1, halt=32, save="none", partials="none"):
    cmd = [binary, "llsss", "--threads", str(workers), "--phase-timings",
           "--partials", partials, "--save", save,
           "--halts", f"w_pos:{halt}", "--status-output", root / "status.json", *args]
    if rows is not None:
        cmd.extend(["--boundary-rows", str(rows)])
    result = subprocess.run(cmd, capture_output=True, text=True, cwd=root, timeout=40)
    require(result.returncode == 0, (cmd, result.stdout[-500:], result.stderr[-500:]))
    status = json.loads((root / "status.json").read_text())
    trace = {int(h): (int(n), cols) for h, n, cols in
             re.findall(r"^Row (\d+).*?, (\d+) nodes, .*?cols: (.*)", result.stderr, re.M)}
    return (status["reason"], status["height"]), trace, result.stdout, result.stderr


def compare(args, halt, *, partials="none", must_step=False):
    expected, counts, _, _ = run(*args, halt=halt, partials=partials)
    for rows, workers in [(1, 3), (2, 1), (3, 3)]:
        outcome, actual, _, log = run(*args, rows=rows, workers=workers, halt=halt, partials=partials)
        require(outcome == expected, (args, expected, outcome))
        require(actual and all(counts.get(h) == value for h, value in actual.items()), (args, counts, actual))
        if rows == 1:
            require(actual == counts, ("one-row sweep", args, counts, actual))
        if must_step:
            require("boundary append" in log, ("boundary path not exercised", args, log[-300:]))


def equivalence():
    bcaf = ["--filters", "bcaf"]
    compare([*bcaf, "--rule", "B3/S12", "--left-edge", "odd", "3c7-f2b", "@bg(12)"], 34, must_step=True)
    compare([*bcaf, "--rule", "B3578/S24678", "--left-edge", "gse", "c6d-f2b", "@bg(6)"], 17, must_step=True)
    compare([*bcaf, "--rule", "B3/S23", "c4d-f2b", "@bg(6)"], 30, must_step=True)
    compare([*bcaf, "--rule", "B2/S", "3c6-f2b", "@bg(8)"], 12)
    compare([*bcaf, "--rule", "B3578/S24678", "--left-edge", "gso", "2c4d-f2b", "@bg(5)"], 8)
    compare([*bcaf, "--rule", "B34ar5in/S2i3-i4-nwz5ceny6cei7e8", "--left-edge", "odd", "2c5-f2b", "@bg(10)"], 34)
    compare(["--filters", "none", "--rule", "B3/S23", "--ends", "none", "c4-f2b", "@bg(7)"], 21, must_step=True)
    compare([*bcaf, "--rule", "B2457/S57", "--left-edge", "odd", "--no-halt-on-ends", "c2-f2b", "@bg(6)"], 27)
    compare([*bcaf, "--rule", "B356/S245", "--left-edge", "odd", "--right-edge", "even", "c3-f2b", "@bg(5)"], 30)
    start = root / "start.txt"
    start.write_text("........\n" * 10 + "..????..\n")
    compare([*bcaf, "--rule", "B35678/S4678", "c5-f2b", start], 18, partials="every:4")


def completions():
    for gap in [[], ["--boundary-gap", "3"]]:
        outcome, _, _, log = run("--filters", "bcaf", "--rule", "B3/S23", *gap,
                                 "--partial-output", root / "glider.rle", "--savedir", root,
                                 "--search-name", "ship", "c4d-f2b", "@bg(6)",
                                 rows=3, halt=29, save="final", workers=3)
        require(outcome == ("completion", 48) and "boundary append" in log, outcome)
        require("Sparse return at 48" in log, "sparse return not exercised")
        # The checkpoint is ordinary even when the last extension was joint.
        outcome, _, _, _ = run("--load", root / "ship_48", "--partial-output", root / "loaded.rle")
        require(outcome == ("completion", 48), outcome)
        require((root / "glider.rle").read_bytes() == (root / "loaded.rle").read_bytes(), "completion reload")
        (root / "ship_48").unlink()

    # The first positive case also has repeated contexts before its solution.
    for rule, geom, width, result, height in [
        ("B24567/S568", "c3-f2b", 7, "completion", 92),
        ("B2/S458", "c2-f2b", 6, "exhausted", None),
        ("B2568/S4567", "c3-f2b", 6, "exhausted", None),
    ]:
        for rows in (1, 3):
            opts = ["--boundary-gap", "3"] if rows == 3 else []
            outcome, _, _, log = run("--filters", "bcaf", "--rule", rule, "--left-edge", "odd",
                                     "--rolling-cover", "1", *opts, geom, f"@bg({width})",
                                     halt=125, rows=rows, workers=2)
            require(outcome[0] == result and (not height or outcome[1] == height), (rule, rows, outcome))
            require(re.search(r" dropped [1-9]", log), ("no rolling-window pruning", rule, rows))


def checkpoints():
    args = ["--filters", "bcaf", "--rule", "B3/S12", "--left-edge", "odd", "3c7-f2b", "@bg(12)"]
    _, reference, _, _ = run(*args, halt=34)
    _, actual, _, log = run(*args, "--savedir", root, "--search-name", "a", workers=3,
                            rows=3, save="every:5", halt=30, partials="every:5")
    require("boundary append" in log and {20, 25, 30} <= actual.keys(), "scheduled outputs")
    for h in [20, 25, 30]:
        require((root / f"a_{h}").is_file(), f"missing checkpoint at {h}")
        _, resumed, _, _ = run("--load", root / f"a_{h}", halt=34, workers=1)
        require(all(reference.get(k) == v for k, v in resumed.items()), f"ordinary resume at {h}")
    run(*args, "--savedir", root, "--search-name", "b", halt=22, save="final")
    _, resumed, _, _ = run("--load", root / "b_22", halt=34, rows=3, workers=3)
    require(all(reference.get(k) == v for k, v in resumed.items()), "joint resume from serial")

    subprocess.run([binary, "partition", "--load", root / "a_25", "--parts", "2",
                    "--boundary-slack", "0", "--output", root / "parts"],
                   cwd=root, check=True, capture_output=True, timeout=30)
    specs = list((root / "parts").glob("*.rlp"))
    require(len(specs) == 2, specs)
    for spec in specs:
        compare(["--load", spec], 34)


def invalid_arguments():
    for args in [["--boundary-rows", "4"], ["--boundary-rows", "3junk"],
                 ["--boundary-gap", "3"], ["--boundary-rows", "3", "--boundary-gap", "2"],
                 ["--boundary-rows", "3", "--boundary-gap", "3", "--rule", "B0/S23"],
                 ["--return-strip", "1"], ["--return-strip", "4"],
                 ["--return-strip", "2", "--boundary-rows", "2"], ["--return-strip", "2", "--rule", "B0/S"],
                 ["--rolling-cover", "0"], ["--rolling-cover", "1", "--no-halt-on-ends"]]:
        cmd = [binary, "llsss", "--save", "none", "--halts", "w_pos:15", *args, "c4-f2b", "@bg(6)"]
        result = subprocess.run(cmd, capture_output=True, cwd=root, timeout=10)
        require(result.returncode == 2, args)


def terminal():
    def bounded(rule, geometry, width, edge, bound, free, *, workers=3, options=()):
        status_file = root / "terminal.json"
        rle = root / "terminal.rle"
        cmd = [binary, "llsss", "--threads", str(workers), "--phase-timings",
               "--rule", rule, "--left-edge", edge,
               "--partial-output", rle, "--status-output", status_file, *options,
               geometry, f"@bg({width})"]
        if bound is not None:
            cmd.extend(["--return-by", str(bound)])
        if free is not None:
            cmd.extend(["--terminal-rows", str(free)])
        result = subprocess.run(cmd, capture_output=True, text=True, cwd=root, timeout=40)
        require(result.returncode == 0, (cmd, result.stdout[-400:], result.stderr[-400:]))
        data = json.loads(status_file.read_text())
        require(data.get("return_by_w_position") == bound and data["checkpoint"] is None, data)
        if data["reason"] == "completion":
            require(data["completion"] and (bound is None or data["w_position"] <= bound), data)
            require(rle.read_text().startswith("#C llsss completion "), "missing terminal RLE")
        else:
            require(not data["completion"] and not rle.read_bytes(), data)
        return data, result.stderr

    # A glider needs exactly 24 complete W tiles. The terminal cut is
    # allowed between subtiles. Later bounds may recover the same glider.
    for bound, free in [(15, 1), (23, 12), (24, 0), (24, 5), (24, None), (27, 7)]:
        data, log = bounded("B3/S23", "c4d-f2b", 6, "bg", bound, free)
        if bound < 24:
            require(data["reason"] == "bounded" and not data["exhausted"], data)
        else:
            require(data["reason"] == "completion" and data["height"] == 48, data)
            require(data["frontier_height"] < 48 and "mode shared" in log, data)
    for rule, geom, edge, width, goal, free, mode in [
        ("B3/S23", "c4d-f2b", "gse", 5, 24, 5, "shared"),
        ("B356/S01247", "2c6-f2b", "gso", 5, 23, 11, "shared"),
        ("B35/S1268", "2c6-f2b", "gse", 5, 21, 10, "shared"),
        ("B24567/S568", "c3-f2b", "odd", 7, 92, 6, "layered"),
    ]:
        for workers in (1, 3):
            data, log = bounded(rule, geom, width, edge, goal, free, workers=workers,
                                options=("--rolling-cover", "1", "--boundary-gap", "3"))
            require(data["reason"] == "completion" and data["w_position"] == goal and "mode " + mode in log, data)

    # The history can exceed a packed word between subtiles. Retry the
    # last complete tile instead. Unsupported edges use the row search.
    data, log = bounded("B3/S23", "2c8d-f2b", 4, "gso", 24, 9)
    require("Terminal cut 56 free 8" in log and data["reason"] == "bounded", data)
    data, log = bounded("B356/S245", "c3-f2b", 5, "odd", 57, 8, options=("--right-edge", "even", "--rolling-cover", "1"))
    require("Terminal cut" not in log and data["reason"] == "completion" and data["height"] == 57, data)
    data, _ = bounded("B3/S23", "c4d-f2b", 6, "bg", 24, 5, options=("--max-memory", "1"))
    require(data["reason"] == "memory_cap", data)

    for bound in (None, 23, 24, 100):
        data, log = bounded("B3/S23", "c4d-f2b", 6, "bg", bound, 3, options=("--probe-returns", "1"))
        require(data["probe_interval"] == 1 and log.count("Terminal cut") > 1, data)
        if bound == 23:
            require(data["reason"] == "bounded", data)
        else:
            require(data["height"] == 48 and data["reason"] == "completion" and data["frontier_height"] < 48, data)
    for m in ("2", "3"):
        data, log = bounded("B24567/S568", "c3-f2b", 7, "odd", None, 6,
                            options=("--probe-returns", "6", "--return-strip", m, "--rolling-cover", "1"))
        require(data["reason"] == "completion" and data["height"] >= 92, data)
        require("Return strip " in log and "Terminal cut " in log, "missing strip or probe")
    data, log = bounded("B3/S23", "2c5-f2b", 5, "odd", None, None,
                        options=("--probe-returns", "3", "--rolling-cover", "1", "--return-strip", "2"))
    require(data["reason"] == "exhausted" and "Terminal cut " in log, data)

    # First bounds independently enumerated on whole physical boards.
    # These cover all three nontrivial p7 velocities and an unreduced
    # period-eight example with two subtiles.
    for rule, geom, edge, width, first in [
        ("B346/S125678", "3c7-f2b", "odd", 6, 63),
        ("B358/S03478", "2c7-f2b", "even", 7, 61),
        ("B357/S017", "c7-f2b", "even", 7, 76),
        ("B34/S346", "c8-f2b", "odd", 6, 68),
        ("B37/S014568", "2c8-f2b", "odd", 6, 38),
        ("B3457/S12456", "2c8-f2b", "bg", 8, 36),
        ("B2e3ai4r5i/S2ace3ejnq4ij", "3c8-f2b", "odd", 5, 55),
    ]:
        for engine in ("rows", "slices"):
            for goal in (first - 1, first):
                data, _ = bounded(rule, geom, width, edge, goal, None,
                                  workers=3 if goal == first else 1, options=(f"--adaptive-returns={engine}",))
                require(data["return_engine"] == engine, data)
                if goal < first:
                    require(data["reason"] in ("bounded", "exhausted"), data)
                else:
                    require(data["reason"] == "completion" and data["w_position"] == first, data)

    # More than 32 rows of old history above this 8-row ending. Several
    # parents disappear at every step, so following old indices after
    # compacting the reconstruction links would lose the witness.
    data, log = bounded("B357/S017", "c7-f2b", 7, "even", 76, 8, options=("--adaptive-returns=slices",))
    require(data["reason"] == "completion" and data["w_position"] == 76, data)
    require("mode layered" in log and "Terminal trace " in log, log)

    # The T's first return lies just beyond the old prefix. Force a
    # four-bit phase at a layered cut and consult the actual two-column
    # contexts to its left. Padding still has to reconstruct the T.
    data, log = bounded("B2e3ai4r5i/S2ace3ejnq4ij", "3c8-f2b", 5, "odd", 90, 25,
                        options=("--adaptive-returns=slices", "--phase-progress"))
    require(data["reason"] == "completion" and data["w_position"] == 55, data)
    require("mode layered" in log and re.search(r"Terminal contexts .* avoided [1-9]\d* depth 2", log), log)

    # Exercise both wide phase products with a known witness. The
    # diagonal case first exceeds the factor size limit, then retries
    # on the still-intact frontier and recovers the glider.
    for rule, geom, edge, width, goal, span in [
        ("B346/S125678", "3c7-f2b", "odd", 6, 63, 28),
        ("B3457/S12456", "2c8-f2b", "bg", 8, 36, 32),
    ]:
        data, log = bounded(rule, geom, width, edge, goal, span, options=("--adaptive-returns=slices",))
        require(data["reason"] == "completion" and data["w_position"] == goal, data)
        require(f" free {span} target " in log and "exceeded limits" not in log, log)
        require("mode shared" in log and re.search(r"Terminal contexts .* depth 2", log), log)
    data, log = bounded("B3/S23", "c4d-f2b", 6, "bg", 25, 16, options=("--adaptive-returns=slices",))
    require(data["reason"] == "completion" and data["w_position"] == 24, data)
    require("exceeded limits" in log and " free 14 target 50" in log, log)

    for rule, geom, width, expected in [
        ("B2/S458", "c2-f2b", 6, "exhausted"),
        ("B2568/S4567", "c3-f2b", 6, "exhausted"),
        ("B24567/S568", "c3-f2b", 7, "completion"),
    ]:
        data, _ = bounded(rule, geom, width, "odd", None, None, options=("--adaptive-returns=rows",))
        require(data["reason"] == expected and data["exhausted"] == (expected == "exhausted"), data)
    data, _ = bounded("B3/S23", "c8-f2b", 5, "odd", None, None, options=("--adaptive-returns",))
    require(data["return_engine"] == "rows" and data["reason"] == "exhausted" and data["deepest_prefix"] > 16, data)
    data, _ = bounded("B3/S23", "c8-f2b", 5, "odd", 32, None, options=("--adaptive-returns",))
    require(data["reason"] == "bounded" and not data["exhausted"], data)
    data, _ = bounded("B3/S23", "c8-f2b", 5, "odd", None, None, options=("--adaptive-returns", "--max-memory", "1"))
    require(data["reason"] == "memory_cap" and not data["exhausted"], data)
    data, log = bounded("B357/S017", "c7-f2b", 7, "even", None, None, options=("--adaptive-returns=slices",))
    require(data["reason"] == "completion" and "Terminal work " in log, data)
    require(0 < data["no_return_through_w_position"] < data["w_position"], data)
    data, _ = bounded("B3/S23", "c4d-f2b", 6, "bg", 24, None, options=("--adaptive-returns",))
    require(data["return_engine"] == "rows" and data["reason"] == "completion", data)
    for rule, geom, width, edge, goal, engine in [
        ("B3/S23", "c8d-f2b", 5, "gse", None, "rows"),
        ("B3/S23", "2c8-f2b", 7, "gso", None, "rows"),
        ("B3578/S24678", "c6d-f2b", 7, "gse", 37, "slices"),
        ("B3/S23", "c5d-f2b", 12, "bg", 27, "rows"),
        ("B3/S23", "c5d-f2b", 17, "bg", 20, "slices"),
    ]:
        data, _ = bounded(rule, geom, width, edge, goal, None, options=("--adaptive-returns",))
        require(data["return_engine"] == engine and data["reason"] in ("bounded", "exhausted"), data)

    for geom, width, edge in [("c4d", 17, "bg"), ("2c6", 14, "gso"), ("c4d", 15, "gse"),
                              ("c9d", 6, "bg"), ("c4d", 6, "gso"), ("2c6d", 6, "gse")]:
        cmd = [binary, "llsss", "--adaptive-returns=rows", "--return-by", "16",
               "--symmetry", edge, f"{geom}-f2b", f"@bg({width})"]
        result = subprocess.run(cmd, capture_output=True, cwd=root, timeout=10)
        require(result.returncode == 2, cmd)

    for args in [["--return-by", "0"], ["--terminal-rows", "3"], ["--return-by", "15", "--terminal-rows", "13"],
                 ["--adaptive-returns=rows", "--probe-returns", "1"],
                 ["--adaptive-returns=slices", "--return-by", "25", "--terminal-rows", "17"],
                 ["--adaptive-returns=rows", "--terminal-rows", "2"], ["--adaptive-returns", "--save", "final"],
                 ["--adaptive-returns=rows", "--left-edge", "gse"], ["--adaptive-returns", "--halts", "w_pos:15"],
                 ["--adaptive-returns=invalid"], ["--adaptive-returns", "--rule", "B0/S23"],
                 ["--probe-returns", "0"], ["--probe-returns", "3", "--right-edge", "odd"],
                 ["--probe-returns", "1", "--save", "final"],
                 ["--return-by", "20", "--rule", "B0/S23"], ["--return-by", "20", "--halts", "w_pos:20"],
                 ["--return-by", "20", "--load", root / "a_25"], ["--return-by", "20", "--save", "final"],
                 ["--return-by", "20", "--ends", "none"], ["--return-by", "20", "--partials", "every:3"],
                 ["--return-by", "20", "--filters", "none"]]:
        cmd = [binary, "llsss", *args, "c4-f2b", "@bg(6)"]
        result = subprocess.run(cmd, capture_output=True, cwd=root, timeout=10)
        require(result.returncode == 2, args)
    for geom in ("c4d-f2b", "2c4-f2b", "3c7-f2b"):
        cmd = [binary, "llsss", "--return-strip", "3", "--halts", "w_pos:16", geom, "@bg(6)"]
        result = subprocess.run(cmd, capture_output=True, cwd=root, timeout=10)
        require(result.returncode == 2, geom)


def interruptions():
    if os.name != "posix":
        return
    for engine, marker, extra in [
        ("rows", "row cycles:", []),
        ("slices", "Terminal cut ", ["--return-by", "64"]),
    ]:
        dest = root / f"stop-{engine}.json"
        cmd = [binary, "llsss", "--rule", "B3/S23", "--left-edge", "odd", "--threads", "3",
               "--phase-timings", "--status-output", dest, "--max-memory", "512MiB",
               f"--adaptive-returns={engine}", *extra, "c8-f2b", "@bg(10)"]
        with subprocess.Popen(cmd, cwd=root, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True) as proc:
            try:
                for line in proc.stdout:
                    if marker in line:
                        proc.send_signal(signal.SIGINT)
                        break
                output, _ = proc.communicate(timeout=30)
                require(proc.returncode == 130, (cmd, proc.returncode, output[-500:]))
            finally:
                if proc.poll() is None:
                    proc.kill()
        data = json.loads(dest.read_text())
        require(data["reason"] == "interrupted" and data["checkpoint"] is None, data)
        require(not data["exhausted"] and not data["completion"] and "no_return_through_w_position" not in data, data)


with tempfile.TemporaryDirectory() as temp:
    root = Path(temp)
    equivalence()
    completions()
    checkpoints()
    terminal()
    interruptions()
    invalid_arguments()
    print("Boundary search regression passed")
