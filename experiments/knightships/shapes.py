"""Count distinct projected rectangles, existentially quantifying the remaining cells."""
import json
import re
from collections import Counter
from pathlib import Path
from local import config, new, delete, query, literal, cell, rule
from unroll import names, phases, project, verify, patch, occurrences

LEFT, RIGHT = -12, 19


def options(s, x, y, h, k):
    ctx = new(config)

    def run(q):
        result = query(ctx, q.encode()).decode().strip()
        if 'error' in result:
            raise RuntimeError(result)
        return result

    try:
        lines = ['(set-option :timeout 60000)']
        for j in range(-8, h):
            for i in range(LEFT, RIGHT+1):
                b = cell(i, j)
                lines.append(f'(declare-const {b} Bool)')
                if j <= 0 or (j <= 4 and not 0 <= i <= 8):
                    lines.append('(assert '+literal(b, (i+x, j+y) in s)+')')
            if j >= 0:
                # Every equation with the full stencil inside the box.
                lines.extend(rule(i, j-4) for i in range(LEFT+3, RIGHT-2))
        assert not run('\n'.join(lines))
        vs = [cell(i, j) for j in range(1, k) for i in range(9)]
        values = '(get-value ('+' '.join(vs)+'))'
        seen = set()
        while True:
            result = run('(check-sat)')
            if result == 'unsat':
                break
            if result != 'sat':
                raise RuntimeError('incomplete enumeration: '+result)
            assignment = re.findall(r'\((b-?\d+_\d+) (true|false)\)', run(values))
            assert [key for key, _ in assignment] == vs
            word = ''.join('*' if v == 'true' else '.' for _, v in assignment)
            assert word not in seen
            seen.add(word)
            # Block the projected word, regardless of all other assignments.
            ban = ' '.join(literal(key, v == 'false') for key, v in assignment)
            run('(assert (or '+ban+'))')
        observed = patch(s,x,y,9,k)
        assert ''.join(observed[1:]) in seen
        # Aggregate all prefix heights without double-counting distinct longer words.
        result = {}
        for length in range(5,k+1):
            distinct = {z[:9*(length-1)] for z in seen}
            counts = Counter('/'.join([observed[0]]+[z[i:i+9] for i in range(0,36,9)])
                             for z in distinct)
            result[str(length)] = dict(sorted(counts.items(), key=lambda z: (-z[1],z[0])))
        return result
    finally:
        delete(ctx)


def main():
    motif = patch(project(phases(names[0])),3,8,9,5)
    runs = []
    for name in names:
        a = phases(name)
        s = project(a)
        verify(a,s)
        for x,y in occurrences(s,motif):
            for h in (7,10,14,18,22,26):
                k = 9 if h in (14,18) else 5
                data = options(s,x,y,h,k)
                counts = data[str(k)]
                print(name,x,y,h,k,len(counts),counts['/'.join(motif)],
                      sum(counts.values()),flush=True)
                runs.append(dict(name=name,u=x,v=y,h=h,counts=data))
    Path('extensions.json').write_text(json.dumps(runs,indent=2)+'\n')


if __name__ == '__main__':
    main()
