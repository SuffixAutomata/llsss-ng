"""Exercise the standalone runner's pause, interruption and recovery paths on width 21."""

import argparse
import json
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

from odd7 import require


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path, nargs="?", default=Path("build/odd7"))
    args = parser.parse_args()
    with TemporaryDirectory() as work:
        root = Path(work)
        manifest, pause, partial = root / "parts.jsonl", root / "pause", root / "partial.rle"
        audit = [sys.executable, "-B", "-u", str(Path(__file__).with_name("odd7.py")),
                 str(manifest), "--width", "21", "--rle", str(partial)]
        launch = [*audit, "--binary", str(args.binary), "--parts", "1", "--threads",
                  str(min(16, len(os.sched_getaffinity(0)))), "--progress", "--interval", "1"]

        def check(cmd, message, ok):
            result = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                                    text=True, timeout=180)
            require((result.returncode == 0) == ok and message in result.stdout, result.stdout)
            return result.stdout

        # Request a stop after the child has started. Even with one
        # part, a manifest with pending branches must fail verification.
        with subprocess.Popen([*launch, "--pause-file", str(pause)], text=True,
                              stdout=subprocess.PIPE) as runner:
            require("starting part" in runner.stdout.readline(), "no first part")
            pause.touch()
            log = runner.communicate(timeout=30)[0]
            require(runner.returncode == 0 and "Paused after 0/1" in log, log)
        initial = manifest.read_bytes()
        _, result = map(json.loads, initial.splitlines())
        info = result["resume"]
        require(info["jobs"] > 0, "no pending jobs")
        check(audit, "incomplete", False)

        # A corrupt trace and a timeout must both leave the manifest
        # and the original set of pending choices intact.
        trace = root / info["trace"]
        saved = trace.read_bytes()
        trace.write_bytes(saved[:-1])
        check(launch, "corrupt checkpoint trace", False)
        trace.write_bytes(saved)
        check([*launch, "--timeout", "0.01"], "timeout", False)
        require(manifest.read_bytes() == initial and not partial.exists(), "lost original checkpoint")

        log = check(launch, "matched unsplit d49", True)
        require("saved " in log and "resuming part" in log, "did not exercise periodic checkpointing")
        check(audit, "matched unsplit d49", True)
        partial.write_text(partial.read_text() + "x")
        check(audit, "saved RLE differs", False)
        print("Checkpoint recovery matched width 21. Incomplete and damaged results were rejected.")


if __name__ == "__main__":
    main()
