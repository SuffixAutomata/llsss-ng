"""Run one solver at a time. Include startup, shutdown, I/O and discarded work."""
import csv
import json
import os
from pathlib import Path
import re
import resource
import signal
import subprocess
import time


def run(binary, directory, args, *, timeout=900, status='status.json', code=0, env=None):
    directory.mkdir(parents=True, exist_ok=False)
    args = [str(binary.resolve()), *map(str, args)]
    if status:
        args.extend(['--status-output', status])
    (directory/'args.json').write_text(json.dumps(args) + '\n')
    # Linux preserves ru_maxrss over exec. Fork from a tiny process to
    # avoid reporting the Python driver's memory (especially after a
    # queue audit) as the solver's high water mark. No arguments are
    # interpolated into shell code. Include the launcher in CPU and wall.
    command = ['/bin/sh', '-c', '"$@"; result=$?; exit "$result"', 'measure', *args]
    with (directory/'log').open('wb') as stream:
        before = resource.getrusage(resource.RUSAGE_CHILDREN)
        start = time.perf_counter()
        with subprocess.Popen(command, cwd=directory, stdout=stream, stderr=subprocess.PIPE,
                              start_new_session=True,
                              env={**os.environ, 'OMP_DYNAMIC': 'FALSE', **(env or {})}) as result:
            try:
                _, errors = result.communicate(timeout=timeout)
            except (subprocess.TimeoutExpired, KeyboardInterrupt):
                os.killpg(result.pid, signal.SIGINT)
                try:
                    _, errors = result.communicate(timeout=120)
                except subprocess.TimeoutExpired:
                    os.killpg(result.pid, signal.SIGKILL)
                    _, errors = result.communicate()
                stream.write(errors)
                raise
        wall = time.perf_counter()-start
        after = resource.getrusage(resource.RUSAGE_CHILDREN)
        stream.write(errors)
    if result.returncode != code:
        raise RuntimeError((args, result.returncode, (directory/'log').read_text()[-1000:]))
    info = {'wall': round(wall, 6), 'user': round(after.ru_utime-before.ru_utime, 6),
            'system': round(after.ru_stime-before.ru_stime, 6)}
    (directory/'time.json').write_text(json.dumps(info) + '\n')
    return read(directory, status)


def read(directory, status='status.json'):
    result = json.loads((directory/'time.json').read_text())
    if status:
        result.update(json.loads((directory/status).read_text()))
    for line in (directory/'log').read_text().splitlines():
        for label, prefix in [('frontier rounds=', ''), ('row-cycle jobs=', 'row_'),
                              ('frontier priority ', 'pass_'), ('frontier depth=', 'layer_'),
                              ('frontier selector ', 'join_'), ('frontier rebuild ', 'build_')]:
            if line.startswith(label):
                result.update((prefix+k, int(v)) for k, v in re.findall(r'(\w+)=(\d+)(?= |$)', line))
    return result


def write(path, rows):
    with path.open('w') as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)
