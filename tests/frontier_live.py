"""Check bounded turns, reactivation, compressed blocks and exact range ownership."""
from collections import Counter
import json
from pathlib import Path
import re
import struct
import subprocess
import sys
import tempfile

sys.dont_write_bytecode = True
root = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(root/'experiments/frontier'))
sys.path.insert(0, str(root/'experiments/boundary-relations'))
from replay_policy import records
from montage import verify
from live.seeds import checksum

exe = Path(sys.argv[1]).resolve()
zstd = '--zstd' in sys.argv
common = ['--phase-timings', '--phase-progress', '--partials', 'none', '--frontier-cache', '0',
          '--frontier-order', 'chronological', '--frontier-step', '12', '--frontier-lookahead', '16']
settings = ['--frontier-points', '16', '--frontier-min-product', '1', '--frontier-turn', '31']


def solve(name, *args, code=0, timeout=50):
    cmd = [exe, 'llsss', *map(str, args), '--savedir', name, '--status-output', name+'.json',
           '--partial-output', name+'.rle']
    proc = subprocess.run(cmd, capture_output=True, text=True, timeout=timeout)
    assert proc.returncode == code, (cmd, proc.stdout[-800:], proc.stderr[-800:])
    if code:
        return proc.stderr
    return json.loads(Path(name+'.json').read_text()), proc.stdout


def stats(output, label):
    line, = [s for s in output.splitlines() if s.startswith('frontier '+label+' ')]
    return {k: int(v) for k, v in re.findall(r'(\w+)=(\d+)', line)}


def at_cut(spec, sym, cut, order='auto'):
    return ['--adaptive-returns=frontier', '--rule', 'B36/S245', '--symmetry', sym, spec,
            *common, '--frontier-until', str(cut), '--frontier-pairs', order]


def check_ranges():
    for spec, sym, cut, bits, domains, pairs in [
            ('2c5-w17', 'odd', 30, 9, 3, 'auto'), ('3c7-w15', 'odd', 36, 8, 4, 'delayed'),
            ('3c8-w14', 'even', 38, 7, 5, '16'), ('4c9-w15', 'odd', 40, 8, 5, 'scaled')]:
        args = at_cut(spec, sym, cut, pairs)
        base, log = solve('base', *args)
        expected = Counter(records(Path(base['checkpoint']), free_bits=bits, domain_count=domains))
        assert len(expected) == base['frontier_count'] > 0
        for mode, allowance in [('grid', 1), ('cutoff', 31), ('grid', 31), ('grid', 8192)]:
            result, output = solve('turn', *args, *settings, '--frontier-pass', mode,
                                   '--frontier-turn', allowance)
            assert result['reason'] == 'row_limit'
            counts = stats(output, 'priority')
            assert 0 < counts['jobs'] and counts['turns'] <= 16*counts['jobs']
            assert counts['choices'] <= counts['jobs']*16*8 + allowance*counts['turns']
            if mode == 'grid' and allowance == 31:
                assert counts['retries'] > 0 and counts['hits'] > 0 and counts['cursors'] >= counts['retries']
            got = Counter(records(Path(result['checkpoint']), free_bits=bits, domain_count=domains))
            assert got == expected, (spec, mode, allowance, counts)
        high, log = solve('skip', *args, '--frontier-pass', 'grid', '--frontier-min-product', 4294967295)
        assert stats(log, 'priority')['jobs'] == 0 and high['choices'] == base['choices']
        control, log = solve('control', *args, '--frontier-pass', 'control', '--threads', 2)
        assert stats(log, 'priority')['priced'] == 0
        assert Counter(records(Path(control['checkpoint']), free_bits=bits, domain_count=domains)) == expected


def check_short_turns():
    # The eighth choice can itself be a trial. Its incoming proof may
    # reach past the entire cut and into the middle of the probe.
    stop, _ = solve('short', *at_cut('3c8-w14', 'even', 26, 'selective'))
    for probe in (0, 16):
        args = ['--load', stop['checkpoint'], '--frontier-until', 34, '--threads', 1,
                '--frontier-step', 8, '--frontier-lookahead', probe, '--phase-timings']
        base, log = solve('short-base', *args)
        assert stats(log, 'selector')['immediate'] > 0
        expected = Counter(records(Path(base['checkpoint']), free_bits=7))
        assert len(expected) == base['frontier_count'] > 0
        for mode in ('cutoff', 'grid'):
            result, log = solve('short-turn', *args, *settings, '--frontier-pass', mode, '--frontier-turn', 1)
            counts = stats(log, 'priority')
            assert counts['turns'] == counts['trials'] > 0
            assert bool(counts['retries']) == bool(probe)
            assert Counter(records(Path(result['checkpoint']), free_bits=7)) == expected


def check_sharing():
    # The fourth block contains 64 records. One costs over 100k choices.
    # Extract it through the ordinary partitioner. Other workers must
    # wait for a handoff before they can contribute to this round.
    # Scalar cross-checks under sanitizers make generating this initial
    # frontier substantially slower than the individual handoff cases.
    seed, _ = solve('share-seed', *at_cut('3c8-w16', 'even', 26), '--threads', 1,
                    '--frontier-step', 16, timeout=240)
    subprocess.run([exe, 'partition', '--load', seed['checkpoint'], '--materialize',
                    '--parts', str(seed['partition_units']), '--part', '4', '--output', 'share-input',
                    '--', '--status-output', 'owner.json', '--partial-output', 'owner.rle'],
                   capture_output=True, text=True, check=True, timeout=20)
    owner = json.loads(Path('owner.json').read_text())
    assert owner['partition_units'] == 1 and owner['frontier_count'] == 64
    args = ['--load', owner['checkpoint'], '--frontier-until', 42, '--phase-timings']
    base, _ = solve('share-base', *args, '--threads', 1)
    expected = Counter(records(Path(base['checkpoint']), free_bits=8))
    assert len(expected) == 477
    for mode in ('control', 'grid', 'cutoff'):
        result, log = solve('shared', *args, '--threads', 2, '--frontier-pass', mode,
                            '--frontier-points', 64, '--frontier-min-product', 1, '--frontier-turn', 400)
        assert re.search(r'\bdonated=[1-9]', log), log
        if mode != 'control':
            priority = stats(log, 'priority')
            assert priority['hits'] and priority['retries']
        assert Counter(records(Path(result['checkpoint']), free_bits=8)) == expected


def check_endings():
    for mode in ('cutoff', 'grid'):
        for limit in (62, 63):
            stop, _ = solve('start', '--adaptive-returns=frontier', '--rule', 'B346/S125678',
                            '--symmetry', 'odd', '3c7-w7', *common, '--frontier-until', 24,
                            '--frontier-lookahead', 0, '--return-by', limit)
            assert stop['reason'] == 'row_limit'
            result, log = solve('end', '--load', stop['checkpoint'], '--frontier-pass', mode, *settings,
                                '--frontier-rebuild', 'intersect', '--phase-timings', '--threads', 2)
            assert stats(log, 'rebuild')['jobs']
            assert result['reason'] == ('bounded' if limit == 62 else 'completion'), result
            if limit == 63:
                verify(Path('end.rle').read_text(), 'B346/S125678', 3, 7, 6, 'odd', False, 63)


def check_cycles():
    # The independent rolling graph has 1,514,602 reachable windows.
    # An uncapped probe can confirm a prefix that only continues around
    # a loop. Drain it with the shared cache disabled.
    for mode in ('off', 'grid', 'cutoff'):
        result, log = solve('cyclic-no', '--adaptive-returns=frontier', '--rule', 'B268/S345678',
                            '--symmetry', 'odd', '2c5-w11', *common, '--threads', 1,
                            '--frontier-step', 8, '--frontier-lookahead', 10, '--frontier-pass', mode,
                            '--frontier-min-product', 1)
        assert result['reason'] == 'exhausted' and result['frontier_count'] == 0
        assert re.search(r'\bloops=[1-9]', log)
        if mode != 'off':
            assert stats(log, 'priority')['hits'] > 0

    # This open case revisits actual windows and has a physical return.
    # Exercise both path-local cycle removal and a populated shared cache.
    rule = 'B34678/S025678'
    for slots in (0, 65536):
        paused, _ = solve('cycle', '--adaptive-returns=frontier', '--rule', rule, '--symmetry', 'odd',
                          '2c5-w13', *common, '--threads', 1, '--frontier-step', 8, '--frontier-lookahead', 10,
                          '--frontier-cache', slots, '--frontier-until', 24, '--frontier-pass', 'grid', *settings)
        assert paused['reason'] == 'row_limit'
        for mode in ('off', 'grid', 'cutoff'):
            info, log = solve('cyclic', '--load', paused['checkpoint'], '--frontier-pass', mode,
                              *settings, '--phase-timings', '--threads', 1)
            assert info['reason'] == 'completion'
            verify(Path('cyclic.rle').read_text(), rule, 2, 5, 9, 'odd', False, info['height'])
            if mode == 'off':
                metric = 'duplicates' if slots else 'loops'
                assert re.search(rf'\b{metric}=[1-9]', log), log


def check_storage():
    args = at_cut('3c8-w14', 'even', 38)
    base, _ = solve('plain', *args)
    if not zstd:
        assert 'RLIFE_ZSTD' in solve('z', *args, '--frontier-storage', 'zstd', code=2)
        return
    compressed, _ = solve('z', *args, '--frontier-storage', 'zstd')
    cp = Path(compressed['checkpoint'])
    assert cp.stat().st_size < Path(base['checkpoint']).stat().st_size
    split = subprocess.run([exe, 'partition', '--load', cp, '--materialize', '--parts', '3',
                            '--output', 'parts', '--', '--status-output', '{name}.json',
                            '--frontier-storage', 'plain'], capture_output=True, text=True, timeout=20)
    assert not split.returncode, split.stderr
    joined = Counter()
    for i in (1, 2, 3):
        part = json.loads(Path(f'save-{i}.json').read_text())
        assert part['choices'] == part['kept'] == 0
        joined.update(records(Path(part['checkpoint']), free_bits=7))
    assert joined == Counter(records(Path(base['checkpoint']), free_bits=7))
    # Transcode without taking a single step. Compare the complete
    # normalized file including all graph metadata and the checksum.
    restored, _ = solve('to-plain', '--load', cp, '--frontier-storage', 'plain', '--frontier-until', 1)
    before = Path(restored['checkpoint']).read_bytes()
    raw, _ = solve('to-plain', '--load', base['checkpoint'], '--frontier-until', 1)
    assert before == Path(raw['checkpoint']).read_bytes()
    a, _ = solve('a', '--load', base['checkpoint'], '--threads', 1)
    b, _ = solve('b', '--load', cp, '--threads', 1)
    assert a['reason'] == b['reason'] == 'exhausted'
    for key in ('choices', 'kept'):
        assert a[key] == b[key]
    for index in (-1, len(cp.read_bytes())//2):
        damaged = bytearray(cp.read_bytes())
        damaged[index] ^= 1
        Path('bad').write_bytes(damaged)
        solve('bad-load', '--load', 'bad', code=2)
    # Also exercise the decoder with a *valid* outer checksum. A frame
    # cannot request an unbounded allocation, use the word padding as
    # another frame or silently drop malformed data.
    raw = cp.read_bytes()
    pos = raw.index(b'YNRF') + 29 + 5*4 + 6*8 + 8
    while struct.unpack_from('<Q', raw, pos+24)[0] != (1 << 64)-1:
        pos += 8*(1 + struct.unpack_from('<Q', raw, pos)[0])
    for offset, value in [(32, 1 << 40), (40, 0), (48, 0)]:
        bad = bytearray(raw[:-8])
        struct.pack_into('<Q', bad, pos+offset, value)
        Path('bad').write_bytes(bad + checksum(bad))
        error = solve('bad-load', '--load', 'bad', '--frontier-storage', 'plain', code=2)
        assert 'frontier block' in error and 'checksum' not in error, error


def check_manager():
    manager = [sys.executable, root/'scripts/rlife_manager.py']
    args = [*at_cut('3c8-w14', 'even', 26, 'selective'), *settings,
            '--frontier-pass', 'grid', '--frontier-rebuild', 'intersect']
    if zstd:
        args.extend(['--frontier-storage', 'zstd'])
    subprocess.run([*manager, 'start', 'managed', '--binary', exe, '--max-memory', '1GiB', '--', *args],
                   capture_output=True, check=True, timeout=20)
    state = Path('managed/state.json')
    assert json.loads(state.read_text())['state'] == 'paused'
    proc = subprocess.run([*manager, 'resume', 'managed', '--threads', '2'], capture_output=True,
                          check=True, text=True, timeout=20)
    for option in ['--frontier-turn 31', '--frontier-points 16', '--frontier-pass grid',
                   '--frontier-min-product 1', '--frontier-rebuild intersect']:
        assert option in proc.stdout, (option, proc.stdout)
    assert json.loads(state.read_text())['outcome'] == 'exhausted'


def check_errors():
    args = at_cut('3c8-w14', 'even', 38)
    for extra in [['--frontier-points', 3], ['--frontier-points', 131072], ['--frontier-turn', 0],
                  ['--frontier-order', 'irregular'], ['--frontier-pass', 'approx'],
                  ['--frontier-storage', 'none'], ['--frontier-rebuild', 'forget']]:
        assert 'frontier' in solve('invalid', *args, '--frontier-pass', 'grid', *extra, code=2)
    for spec in ['c4-w6', '3c8-w16']:
        assert '2k' in solve('invalid', '--adaptive-returns=frontier', *common, spec, '--frontier-pass', 'grid', code=2)


if __name__ == '__main__':
    import os
    with tempfile.TemporaryDirectory() as directory:
        os.chdir(directory)
        check_errors()
        check_ranges()
        check_short_turns()
        check_sharing()
        check_endings()
        check_cycles()
        check_storage()
        check_manager()
    print('Frontier live scheduling passed')
