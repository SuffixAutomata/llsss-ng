"""Exercise both adaptive checkpoint formats and the real partition manager."""

import json
import os
from pathlib import Path
import signal
import subprocess
import sys
import tempfile
import time


binary = Path(sys.argv[1]).resolve()
manager = [sys.executable, Path(__file__).resolve().parents[1] / "scripts/rlife_manager.py"]


def read(path):
    return json.loads(Path(path).read_text())


def run(*args, code=0, interrupt=None, delay=0):
    with subprocess.Popen(args, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True) as proc:
        try:
            if interrupt:
                for line in proc.stdout:
                    if interrupt in line:
                        if delay:
                            time.sleep(delay)
                        proc.send_signal(signal.SIGINT)
                        break
            output, _ = proc.communicate(timeout=60)
            assert proc.returncode == code, (args, proc.returncode, output[-1500:])
        finally:
            if proc.poll() is None:
                proc.kill()


def deepest_output():
    # The c/3 search sets a depth record beyond the eventual solution.
    # Even a throttled writer must replace that prefix with the verified RLE.
    deepest = Path("deepest.rle")
    for engine, args in [
        ("rows", ["--rule", "B24567/S568", "--symmetry", "odd", "c3-w9"]),
        ("frontier", ["--rule", "B37/S24678", "--symmetry", "odd", "--return-by", "82", "2c9-w7"]),
        ("rows", ["--symmetry", "gse", "--return-by", "24", "c4d-w8hd"]),
        ("rows", ["--slices-first", "10", "--return-by", "24", "c4d-f2b", "@bg(6)"]),
    ]:
        deepest.write_text("previous record\n")
        run(binary, "llsss", f"--adaptive-returns={engine}", "--threads", "1",
            "--deepest-output", deepest, "--deepest-every", "3600",
            "--partial-output", "solution.rle", "--status-output", "solution.json", *args)
        status = read("solution.json")
        assert status["reason"] == "completion", status
        if "c3-w9" in args:
            assert status["deepest_prefix"] > status["height"], status
        if "--slices-first" in args:
            assert status["return_engine"] == "slices", status
        assert deepest.read_bytes().startswith(b"#C llsss completion ")
        assert deepest.read_bytes() == Path("solution.rle").read_bytes()
        assert not Path("deepest.rle.tmp").exists()

    run(binary, "llsss", "--adaptive-returns=rows", "--rule", "B3/S23", "--symmetry", "odd",
        "--threads", "1", "--deepest-output", deepest, "--deepest-every", "3600",
        "--status-output", "prefix.json", "c8-w5")
    status = read("prefix.json")
    assert status["reason"] == "exhausted", status
    assert deepest.read_text().startswith(f"#C llsss deepest prefix flattened_depth={status['deepest_prefix']} ")


def rows():
    # Exercise the timer, then a user pause, then recursive disk splits.
    # One byte forces a split before any new choices, down to one job.
    run(*manager, "start", "rows", "--binary", binary, "--max-memory", "none",
        "--parts", "3", "--checkpoint-seconds", "1", "--", "--adaptive-returns",
        "--symmetry", "odd", "--threads", "1", "c7-f2b", "@bg(9)",
        interrupt="checkpoint saved:", code=130)
    first = read("rows/attempts/00000001.status.json")
    assert first["reason"] == "interrupted" and first["choices"] > 0
    assert first["return_engine"] == "rows" and first["partition_units"] > 1
    checkpoint = Path(first["checkpoint"])
    # Stop immediately on load, before the first job can set a new record.
    run(binary, "llsss", "--load", checkpoint, "--max-memory", "1", "--save", "none",
        "--status-output", "reset.json", "--partial-output", "reset.rle")
    reset = read("reset.json")
    assert reset["reason"] == "memory_cap" and first["deepest_prefix"] > reset["deepest_prefix"] == 0
    assert reset["choices"] == first["choices"] and not Path("reset.rle").read_bytes()
    damaged = bytearray(checkpoint.read_bytes())
    damaged[-1] ^= 1
    Path("bad").write_bytes(damaged)
    run(binary, "llsss", "--load", "bad", code=2)
    run(binary, "llsss", "--load", checkpoint, "--rule", "B36/S23", code=2)
    run(*manager, "resume", "rows", "--max-memory", "1", code=75)
    state = read("rows/state.json")
    assert state["pause_reason"]["kind"] == "memory" and state["stack"]
    assert state["outcome"] is None
    run(*manager, "resume", "rows", "--max-memory", "none", "--threads", "4")
    state = read("rows/state.json")
    assert state["outcome"] == "exhausted" and not state["stack"]
    children = [read(p) for p in Path("rows/attempts").glob("*.status.json")]
    done = [first] + [s for s in children if s["reason"] == "exhausted"]
    # Uninterrupted Life c/7 odd search (o4).
    assert sum(s["choices"] for s in done) == 43034611
    assert sum(s["kept"] for s in done) == 22630161
    assert max(s["deepest_prefix"] for s in done) == 355


def lattice():
    # Pause in the rolling search after the initial work has split.
    # The current prefix may end at either member of a glide pair.
    for geom, edge, width, bound in [("c8d", "gse", 6, 80), ("2c8", "gso", 8, None)]:
        args = [binary, "llsss", "--adaptive-returns=rows", "--symmetry", edge,
                f"{geom}-f2b", f"@bg({width})"]
        if bound:
            args += ["--return-by", str(bound)]
        run(*args, "--threads", "2", "--save", "pause", "--status-output", "pause.json", "--search-name", geom,
            interrupt="row cycles:", delay=.04, code=130)
        first = read("pause.json")
        assert first["reason"] == "interrupted" and first["partition_units"] > 1, first
        run(binary, "partition", "--materialize", "--parts", "2", "--output", geom,
            "--load", first["checkpoint"], "--", "--status-output", "{name}.json")
        done = [first]
        for i in (1, 2):
            part = read(f"{geom}-{i}.json")
            run(binary, "llsss", "--load", part["checkpoint"], "--threads", "3", "--status-output", "part.json")
            result = read("part.json")
            assert result["return_engine"] == "rows" and result.get("return_by_w_position") == bound
            assert result["reason"] == ("bounded" if bound else "exhausted")
            done.append(result)
        run(*args, "--threads", "4", "--status-output", "base.json")
        base = read("base.json")
        for field in ("choices", "kept"):
            assert sum(s[field] for s in done) == base[field]
        assert max(s["deepest_prefix"] for s in done) == base["deepest_prefix"]


def slices():
    # Interrupt inside a speculative join. Its frontier must still be
    # intact, with no negative proof until every column has been joined.
    run(binary, "llsss", "--adaptive-returns=slices", "--save", "pause", "--threads", "2",
        "--phase-timings", "--symmetry", "odd", "--status-output", "stop.json",
        "--return-by", "74", "3c7-f2b", "@bg(11)", interrupt="Terminal cut ", code=130)
    first = read("stop.json")
    assert first["reason"] == "interrupted" and "no_return_through_w_position" not in first
    run(binary, "llsss", "--load", first["checkpoint"], "--status-output", "whole.json")
    assert read("whole.json")["reason"] == "bounded"
    run(binary, "partition", "--materialize", "--parts", "2", "--output", "children",
        "--load", first["checkpoint"], "--", "--status-output", "{name}.json")
    for i in (1, 2):
        child = read(f"save-{i}.json")
        assert child["height"] == first["height"] + 1 and child["reason"] == "row_limit"
        run(binary, "llsss", "--load", child["checkpoint"], "--threads", "1",
            "--status-output", "child.json")
        result = read("child.json")
        assert result["return_by_w_position"] == 74 and result["reason"] in ("bounded", "exhausted")

    # A diagonal witness and its immediate predecessor bound.
    for w, outcome in [(23, "bounded"), (24, "completion")]:
        path = Path(f"glider{w}")
        run(*manager, "start", path, "--binary", binary, "--max-memory", "1", "--",
            "--adaptive-returns=slices", "--return-by", str(w), "c4d-f2b", "@bg(6)", code=75)
        run(*manager, "resume", path, "--max-memory", "none")
        assert read(path / "state.json")["outcome"] == outcome
        assert bool((path / "results.rle").read_text().strip()) == (outcome == "completion")


if os.name == "posix":
    with tempfile.TemporaryDirectory() as work:
        os.chdir(work)
        deepest_output()
        rows()
        lattice()
        slices()
