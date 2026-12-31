"""Run complete searches from blank, record resources and evolve every returned ship."""
import argparse
from dataclasses import dataclass
import hashlib
import json
from pathlib import Path
import sys

sys.dont_write_bytecode = True
from measure import run, read, write

sys.path.insert(0, str(Path(__file__).resolve().parents[2]/'boundary-relations'))
from montage import verify


@dataclass(frozen=True)
class Case:
    rule: str
    k: int
    p: int
    edge: str
    width: int
    limit: int
    expected: str = ''
    step: int = 16
    probe: int = 24
    cache: int = 0
    threshold: int = 32768

    @property
    def geometry(self):
        return f'{self.k if self.k > 1 else ""}c{self.p}-w{self.width}'

    def check(self, result, folder):
        reason = result['reason']
        assert result['return_engine'] == 'frontier'
        assert (result.get('return_by_w_position') or 0) == self.limit
        assert reason in ('completion', 'bounded' if self.limit else 'exhausted'), (folder, reason)
        assert not self.expected or reason == self.expected, (folder, reason)
        assert result['frontier_count'] == 0
        if reason == 'completion':
            height = result['height']
            assert not self.limit or height <= self.limit
            edge = self.edge if self.edge != 'asymmetric' else 'bg'
            width = self.width+4 if edge == 'bg' else self.width//2 + 3
            cells = verify((folder/'ship.rle').read_text(), self.rule, self.k, self.p,
                           width, edge, False, height)
            return height, cells[0]
        return 0, 0


cases = {
    # Development cases. Adjacent W limits share almost all their work.
    'P422': Case('B36/S245', 2, 5, 'odd', 19, 422, 'completion'),
    'N421': Case('B36/S245', 2, 5, 'odd', 19, 421, 'bounded'),
    'E192': Case('B36/S245', 3, 8, 'even', 18, 192, 'bounded'),
    'H160': Case('B36/S23', 3, 7, 'asymmetric', 12, 160, 'bounded'),
    'O120': Case('B36/S245', 4, 9, 'odd', 23, 120, 'bounded'),
    'P63': Case('B346/S125678', 3, 7, 'odd', 7, 63, 'completion', 12, 16, 0, 1),
    # A cyclic positive and negative without the duplicate cache, plus
    # an exhaustion outside the speed range of the experimental passes.
    'C13': Case('B34678/S025678', 2, 5, 'odd', 13, 0, 'completion', 8, 10, 0, 1),
    'C11': Case('B268/S345678', 2, 5, 'odd', 11, 0, 'exhausted', 8, 10, 0, 1),
    'C3': Case('B34578/S01456', 1, 3, 'odd', 9, 0, 'exhausted', 4, 8, 65536),
    # Whole search configurations withheld from development and tuning.
    'L7': Case('B3/S23', 3, 7, 'odd', 19, 128),
    'L8': Case('B3/S23', 3, 8, 'even', 18, 128),
    'O19': Case('B36/S245', 4, 9, 'odd', 19, 120),
    'C15': Case('B34678/S025678', 2, 5, 'odd', 15, 0, '', 8, 10, 0, 1),
}

modes = ['off', 'cutoff', 'grid', 'scaled', 'delayed', 'selective', 'projected']
fields = ('wall user system max_rss_bytes choices kept deepest_prefix rounds peak peak_bytes '
          'probes rejected capped duplicates donated pending_peak postponed ranges forwarded proved '
          'row_loops row_joins row_deferred row_reordered '
          'join_immediate join_delayed join_skipped pass_jobs pass_priced pass_scoring_ns pass_elapsed_ns pass_turns '
          'pass_choices pass_probes pass_trials pass_hits pass_cursors pass_retries').split()


def arguments(case, mode, workers):
    args = ['llsss', '--adaptive-returns=frontier', '--rule', case.rule, '--symmetry', case.edge,
            case.geometry, '--threads', workers, '--frontier-order', 'projected' if mode == 'projected'
            else 'chronological', '--frontier-step', case.step, '--frontier-lookahead', case.probe,
            '--frontier-cache', case.cache]
    pairs = mode.removesuffix('-zstd')
    if pairs in ('scaled', 'delayed', 'selective'):
        args.extend(['--frontier-pairs', pairs])
    if mode in ('control', 'cutoff', 'grid'):
        args.extend(['--frontier-pass', mode, '--frontier-min-product', case.threshold,
                     '--frontier-turn', 8192, '--frontier-points', 1024])
    if mode in ('zstd', 'selective-zstd'):
        args.extend(['--frontier-storage', 'zstd'])
    if case.limit:
        args.extend(['--return-by', case.limit])
    return [*args, '--phase-timings', '--phase-progress', '--partials', 'none',
            '--partial-output', 'ship.rle', '--save', 'pause', '--savedir', 'saves', '--max-memory', '4GiB']


def summarize(name, mode, rep, workers, folder, info):
    case = cases[name]
    height, cells = case.check(info, folder)
    assert info['workers'] == workers
    if mode in ('control', 'cutoff', 'grid') and 'pending_peak' in info:
        # At high water each worker can still commit a private batch.
        # Idle workers permit up to eight batches per in-flight block.
        batches = 8 if 'ranges' in info else 1
        # After the first batch a worker can also forward unopened
        # neighbors of the same record, at most one block per worker.
        extra = 256 if 'forwarded' in info else 0
        assert info['pending_peak'] <= workers*(128 + batches*32*256 + extra)
        assert info.get('ranges', 0)+info.get('forwarded', 0) <= info['donated']
    if mode in ('control', 'cutoff', 'grid'):
        if mode == 'control':
            assert not info['pass_jobs']
        assert info['pass_hits'] <= info['pass_turns'] <= 1024*info['pass_jobs']
        assert info['pass_choices'] <= (8192*info['pass_turns'] + 8*1024*info['pass_jobs'])
    if name in ('C3', 'C11', 'C13') and mode == 'off' and workers == 1:
        assert info['row_loops'] > 0
    return dict(case=name, rule=case.rule, geometry=case.geometry, edge=case.edge, bound=case.limit,
                workers=workers, rep=rep, mode=mode, answer=info['reason'], height=height, cells=cells,
                witness=hashlib.sha256((folder/'ship.rle').read_bytes()).hexdigest() if height else '',
                **{field: info.get(field, 0) for field in fields})


def main(args):
    output = args.out.resolve()
    output.mkdir(parents=True, exist_ok=True)
    manifest = output/'binaries.json'
    digests = {str(b.resolve()): hashlib.sha256(b.read_bytes()).hexdigest()
               for b in [args.binary, args.original] if b}
    if manifest.exists():
        assert json.loads(manifest.read_text()) == digests
    else:
        manifest.write_text(json.dumps(digests, indent=2) + '\n')
    rows = []
    verdict = {}
    for rep in range(1, args.repeats+1):
        for i, name in enumerate(args.cases):
            batch = args.modes
            if name == 'C3':
                batch = [m for m in batch if m in ('original', 'off', 'projected', 'zstd')]
            if not batch:
                continue
            # Keep the serial rotation independent of which CPU lane
            # got this case. Each lane runs its own copy of the driver.
            start = list(cases).index(name) if args.workers == 1 else i
            offset = (start + (rep-1)*max(1, len(batch)//args.repeats)) % len(batch)
            for mode in batch[offset:]+batch[:offset]:
                folder = output/f'{name}-{rep}-{mode}'
                binary = args.original if mode == 'original' else args.binary
                cmd = arguments(cases[name], mode, args.workers)
                if args.action == 'check' or (args.action == 'resume' and folder.exists()):
                    previous = json.loads((folder/'args.json').read_text())
                    assert previous == [str(binary.resolve()), *map(str, cmd), '--status-output', 'status.json']
                    info = read(folder)
                else:
                    info = run(binary, folder, cmd, timeout=args.timeout)
                row = summarize(name, mode, rep, args.workers, folder, info)
                assert verdict.setdefault(name, row['answer']) == row['answer']
                rows.append(row)
                write(output/'search.csv', rows)
                print(name, rep, mode, row['answer'], row['height'], row['wall'],
                      row['max_rss_bytes'], row['choices'], row['row_loops'], flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('binary', type=Path)
    parser.add_argument('out', type=Path)
    parser.add_argument('--workers', type=int, default=1)
    parser.add_argument('--repeats', type=int, default=3)
    parser.add_argument('--original', type=Path)
    parser.add_argument('--timeout', type=int, default=2400)
    parser.add_argument('--cases', nargs='+', choices=cases, default=[c for c in cases if c != 'O120'])
    parser.add_argument('--modes', nargs='+', choices=[*modes, 'control', 'zstd', 'selective-zstd', 'original'],
                        default=modes)
    parser.add_argument('--action', choices=['run', 'resume', 'check'], default='run')
    args = parser.parse_args()
    if 'original' in args.modes and not args.original:
        parser.error('supply --original to time the pre-change binary')
    main(args)
