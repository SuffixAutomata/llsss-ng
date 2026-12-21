"""Analyze exact sets at complete layers of a local projected-row expansion."""
import csv
from pathlib import Path
from statistics import median
import sys


def layers(file):
    """Yield a cut, its summary and a list of complete layers."""
    cut, data = None, []
    with file.open() as stream:
        for line in stream:
            label, *values = line.split()
            xs = list(map(int, values))
            if label == 'C':
                if cut is not None:
                    yield cut, data
                cut = xs
                data = []
            elif label == 'L':
                data.append((xs, []))
            elif label == 'W':
                data[-1][1].append(xs)
            else:
                raise ValueError(line)
    if cut is not None:
        yield cut, data


def split(windows, bits, width, depth):
    # Encode the newly chosen rows in a single integer. The omitted rows
    # are constant at one cut. No truncation or probabilistic equality.
    keys = [sum(x << (j*bits) for j, x in enumerate(w[-depth:])) for w in windows]
    if len(set(keys)) != len(keys):
        raise ValueError('duplicate windows')
    stride = sum(1 << (j*bits) for j in range(depth))
    for x in range(1, bits-width):
        left = stride * ((1 << x)-1)
        seam = stride * (((1 << width)-1) << x)
        groups = {}
        for word in keys:
            l, s = word & left, word & seam
            groups.setdefault(s, {}).setdefault(l, []).append(word ^ l ^ s)
        # Within each separator value, compare exact sets of right
        # contexts. Grouping equal lists gives disjoint rectangles.
        arcs = rects = pairs = products = trivial = 0
        for by_left in groups.values():
            rights = set()
            classes = {}
            for values in by_left.values():
                rights.update(values)
                key = tuple(sorted(values))
                classes[key] = classes.get(key, 0)+1
            products += len(by_left)*len(rights)
            if len(by_left) == 1 or len(rights) == 1:
                trivial += 1
            if len(classes) == 1:
                pairs += 1
            rects += len(classes)
            # Charge the cheaper of listing pairs or storing both
            # sides of a product separately. This ignores metadata.
            arcs += sum(min(n*len(r), n+len(r)) for r,n in classes.items())
        yield x, len(groups), trivial, pairs, products-len(keys), rects, arcs


def writer(stream, names):
    result = csv.writer(stream, lineterminator='\n')
    result.writerow(names.split())
    return result


def analyze(root, out):
    out.mkdir(parents=True, exist_ok=True)
    with (root/'cases.csv').open() as cases, (out/'layers.csv').open('w') as lf, \
            (out/'splits.csv').open('w') as sf, (out/'cuts.csv').open('w') as cf:
        lc = writer(lf, 'case cut depth trials paths windows first')
        sc = writer(sf, 'case cut depth windows x groups trivial exact extra classes cost')
        cc = writer(cf, 'case cut limit alternatives survive32 unknown32')
        for info in csv.DictReader(cases):
            key, bits, p = info['case'], int(info['bits']), int(info['p'])
            counts, depths, profile = [], [], []
            for (cut, limit, yes, unknown), data in layers(root/(key+'.raw')):
                first = data[0][0][-1] - 1
                if len(data) != limit or yes+unknown > first:
                    raise ValueError((key, cut, limit))
                counts.append((first,yes,unknown))
                depths.append(limit)
                cc.writerow([key,cut,limit,first,yes,unknown])
                for row, words in data:
                    d, trials, paths, num, roots = row
                    lc.writerow([key,cut,*row])
                    if d in (4,8,2*p) or d == limit < 4:
                        if len(words) != num:
                            raise ValueError((key, cut, d))
                        for vals in split(words,bits,2,d):
                            sc.writerow([key,cut,d,num,*vals])
                    if d == 2*p:
                        profile.append(num)
            print(key, len(depths), median(depths), len(profile), depths.count(32),
                  'first/yes/unknown', *map(sum,zip(*counts)),flush=True)
            offsets = [0, 5] if key.startswith('b36s245-3c8-') else [0]
            if len(depths) != sum((int(info['span'])-32-o)//11+1 for o in offsets):
                raise ValueError('truncated measurement')


if __name__ == '__main__':
    analyze(Path(sys.argv[1]), Path(sys.argv[1])/'results')
