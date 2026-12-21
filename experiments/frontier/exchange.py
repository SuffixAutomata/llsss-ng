"""Verify the two paths that merge inside the h=1682 even-20 checkpoint."""
import argparse
import csv
from pathlib import Path
import subprocess

from check_replays import literal
from queue_stats import trajectory
from replay_families import inverse


ROOT = Path(__file__).parent
ENGINE = ROOT/'search-results/engine'
REFERENCE = ROOT/'ships/b36s245-3c8-w20even-span2120.rle'


def valid(rows):
    return (rows[:16] == [0]*16 and rows[16] and all(0 <= x < 1024 for x in rows)
            and all(literal(rows[h-16], rows[h-8], rows[h]) == rows[h-5]
                    for h in range(16, len(rows))))


def switches(rows, delta):
    # A changed row can be top, middle, bottom, or output. Test every
    # affected equation, then verify each positive result from scratch.
    affected = sorted({j+d for j, mask in enumerate(delta) if mask for d in (0, 5, 8, 16)})
    for start in range(16, len(rows)-len(delta)-16+1):
        other = rows.copy()
        for i, mask in enumerate(delta):
            other[start+i] ^= mask
        if all(other[h] in inverse(other[h-16], other[h-8], other[h-5])
               for h in (start+j for j in affected)):
            assert valid(other)
            yield start


def check():
    with (ENGINE/'even20-exchange.csv').open() as stream:
        data = list(csv.DictReader(stream))
    assert [int(r['index']) for r in data] == list(range(1682))
    a, b = ([int(r[key]) for r in data] for key in ('first', 'second'))
    assert valid(a) and valid(b)
    assert a[:1521] == b[:1521] and a[1560:] == b[1560:]
    delta = [a[i] ^ b[i] for i in range(1521, 1560)]
    assert delta[0] and delta[-1] and all(x < 8 for x in delta)
    assert all((u & v) == u for u, v in zip(a, b))
    assert sum(x.bit_count() for x in delta) == 40
    assert sum(bool(x) for x in delta) == 26
    # The extra cells depend on the common background. In isolation
    # they fail three of the local equations, even with a blank halo.
    change = [u ^ v for u, v in zip(a, b)]
    failures = [h for h in range(16, len(change))
                if literal(change[h-16], change[h-8], change[h]) != change[h-5]]
    assert failures == [1526, 1531, 1536]
    repeated = [h for h in range(1522, 1683) if a[h-16:h] == b[h-16:h]]
    assert repeated == list(range(1576, 1683))
    k, p, rule, width, edge, ship = trajectory(REFERENCE)
    assert (k, p, rule, width, edge) == (3, 8, 'B36/S245', 20, 'even')
    assert valid(ship)
    assert list(switches(a, delta)) == list(switches(b, delta)) == [1521]
    assert not list(switches(ship, delta))
    print('Two valid partials, 40 added bits in 26 rows, 107 equal windows after divergence.')
    print('The added cells alone fail the equations at indices', *failures)
    print('No placement of this exact change works on the supplied return.')
    return a, b


def continuations(binary, a, b):
    """Refute a return after the merge without any saved solver domains."""
    def test(rows, cutoff):
        run = subprocess.run([binary.resolve(), 'even', '1', str(cutoff), '--window', *map(str, rows)],
                             capture_output=True, text=True, timeout=120)
        if run.returncode not in (0, 1):
            raise RuntimeError((run.returncode, run.stdout, run.stderr))
        lines = run.stdout.splitlines()
        assert lines[0] == f'width 10 edge even cutoff {cutoff} threads 1 rule B36/S245 speed 3c/8'
        last = lines[-1].split()
        assert last[:4] == ['window', 'inconclusive' if run.returncode else 'empty', 'even', '10']
        return run.returncode, dict(zip(last[4::2], last[5::2]))

    for h in (1576, 1682):
        window = a[h-16:h]
        assert window == b[h-16:h]
        status, counts = test(window, 400)
        assert status == 0 and h+int(counts['deepest'])-16 == 1733
        print(f"Shared window at {h} has no extension past 1733. Trials {counts['choices']}.")

    # A true tail extends indefinitely, including through a blank
    # next choice. This only tests feasibility, not uniqueness.
    ship = trajectory(REFERENCE)[-1]
    assert ship[2136] == 0 and any(ship[2120:2136])
    assert test(ship[2120:2136], 72)[0] == 1


def draw(a, b, output):
    ink, gray, orange, light = '#173951', '#53697b', '#c2491d', '#e7eff3'
    svg = ['<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 920 824" width="920" height="824">',
           '<title>Two partial histories that merge after a 39-row change</title>',
           '<desc>The first and second histories agree outside rows 1521 through 1559. '
           'The right panel shows the eight physical phases with the additions in orange.</desc>',
           '<rect width="920" height="824" fill="white"/>',
           '<g font-family="DejaVu Sans, sans-serif">']

    def label(x, y, content, size=13, color=ink, weight=400, anchor='start'):
        svg.append(f'<text x="{x}" y="{y}" text-anchor="{anchor}" font-size="{size}" '
                   f'font-weight="{weight}" fill="{color}">{content}</text>')

    def board(x, y, s, cells, width, height):
        shapes = {0: [], 1: [], 2: []}
        for j in range(height):
            for i in range(width):
                value = cells(i, j)
                shapes[value].append(f'M{x+i*s} {y+j*s}h{s-1}v{s-1}h{1-s}z')
        for state, color in enumerate((light, ink, orange)):
            svg.append(f'<path fill="{color}" d="{"".join(shapes[state])}"/>')

    label(24, 34, 'Two partial histories with the same continuation', 23, weight=700)
    label(24, 59, 'B36/S245    ·    3c/8    ·    even width 20', 14, gray)
    label(363, 59, 'Shared live cells', 14, ink, 700)
    label(575, 59, 'Extra cells in B', 14, orange, 700)
    label(24, 98, 'Unrolled half-strip', 17, weight=700)
    label(363, 98, 'Physical phases near the change', 17, weight=700)
    label(24, 120, 'Column 0 touches the mirror axis.', 12, gray)
    label(363, 120, 'Each panel shows both halves at the same physical coordinates.', 12, gray)
    y0 = 155
    for x0, letter, path in [(76, 'A', a), (207, 'B', b)]:
        label(x0+45, 146, letter, 14, weight=700, anchor='middle')

        def value(i, j):
            return ((path[1505+j] >> i) & 1) + (((path[1505+j] ^ a[1505+j]) >> i) & 1)

        board(x0, y0, 9, value, 10, 71)
    for h in [1505, 1513, 1521, 1529, 1537, 1545, 1553, 1560, 1568, 1575]:
        label(67, y0+9*(h-1505)+8, str(h), 11, gray, anchor='end')
    for h in (1521, 1560):
        y = y0+9*(h-1505)-0.5
        svg.append(f'<path d="M73 {y}H300" stroke="{orange}" stroke-dasharray="4 3"/>')
    additions = 0
    for t in range(8):
        x0, top = 363+272*(t % 2), y0+165*(t//2)
        label(x0, top-8, f'Phase {t}', 13, weight=700)

        def physical(i, j):
            nonlocal additions
            index = 8*(187+j) + 3*t
            bit = 9-i if i < 10 else i-10
            extra = ((a[index] ^ b[index]) >> bit) & 1
            additions += extra
            return ((b[index] >> bit) & 1) + extra

        board(x0, top, 12, physical, 20, 9)
    assert additions == 80
    label(363, 797, 'A and B agree for 16 rows on either side of the change.', 13, gray)
    output.write_text('\n'.join([*svg, '</g></svg>', '']))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--svg', type=Path)
    parser.add_argument('--verifier', type=Path, help='independent B36/S245 width-10 verify_strip binary')
    args = parser.parse_args()
    histories = check()
    if args.verifier:
        continuations(args.verifier, *histories)
    if args.svg:
        draw(*histories, args.svg)
