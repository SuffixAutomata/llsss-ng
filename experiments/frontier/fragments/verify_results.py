"""Check the saved tables, without a solver, a checkpoint or a build."""
from collections import defaultdict
from csv import DictReader
from pathlib import Path
import sys

BASE = Path(__file__).resolve().parent.parent
ROOT = Path(sys.argv[1]) if len(sys.argv) > 1 else BASE / "search-results/fragments"
LATE = BASE / "search-results/engine/late"
GEOMETRY = {"E20": (8, 3), "O21": (8, 3), "A12": (8, 3), "O25": (9, 4), "L27": (7, 3)}


def read(name, root=ROOT):
    with (root / (name + ".csv")).open() as f:
        rows = list(DictReader(f))
    assert rows and all(None not in x and None not in x.values() for x in rows), name
    return rows


def select(rows, **values):
    return [r for r in rows if all(r[k] == str(x) for k, x in values.items())]


def one(rows, **values):
    match, = select(rows, **values)
    return match


def total(rows, k):
    return sum(int(r[k]) for r in rows)


def cols(r, keys):
    return [int(r[k]) for k in keys.split()]


def by(rows, keys):
    groups = defaultdict(list)
    for r in rows:
        groups[tuple(r[k] for k in keys.split())].append(r)
    return groups


def nonincreasing(a):
    return a == sorted(a, reverse=True)


def check_archive(series, p, k):
    data = lambda name: read(series + "." + name)
    levels = data("levels")
    sources = data("sources")
    assert total(sources, "records") == total(levels, "records")
    assert int(levels[-1]["h"]) == max(int(r["hi"]) for r in sources)
    for r in data("continuations"):
        assert levels[int(r["h"])]["prefixes"] == r["observed"]
        assert nonincreasing(cols(r, "observed reach1 reach4 reach8 reach16 reach24 reach32 reach40 reach64"))
    tips = one(data("domains"), cohort="tips", min_size=0)
    assert int(tips["lists"]) == total(levels, "tips") * (p-k)
    for rows in by(data("loss"), "cohort min_size").values():
        a = [int(r["joined_values"]) for r in rows]
        assert nonincreasing(a) and a[-1] == int(rows[0]["values"])
    for row in data("families"):
        n, split, entries = cols(row, "members split_members factor_values")
        assert split <= n and entries <= n
    for r in data("causal"):
        count, ports, cyclic, upper, phase = cols(r, "variables ports cyclic feedback phase")
        assert upper <= phase and ports + cyclic <= count
        assert int(r["ambiguous"]) <= int(r["groups"]) - int(r["acyclic"])
    for rows in by(data("spread"), "horizon").values():
        a = rows[p-k]
        assert not any(int(r["changed"]) for r in rows[:p-k])
        assert a["pairs"] == a["changed"] == a["cross_fails"]
        assert int(a["min_hamming"]) <= int(a["first_hamming"])
    pairs = int(one(data("spread"), age=0, horizon=p*3)["pairs"])
    methods = data("implications")
    sample = "all"
    if series == "E20":
        sample = "late"
        older = one(methods, sample="earlier", age=p, method="influence")
        pairs -= int(older["events"])
        for r in data("components"):
            n, a, b = cols(r, "events connected split")
            assert a+b == n and b == sum(cols(r, "both_mixes one_mix no_mix"))
            assert int(r["initial_bits"]) <= int(r["all_bits"])
        for group in by(data("motifs"), "method").values():
            for r in group:
                assert nonincreasing(cols(r, "events repeated unrelated"))
        for r in data("predict"):
            assert nonincreasing(cols(r, "test known_key any top64 top16 top8 top4 top1"))
        for r in data("reaction"):
            assert nonincreasing(cols(r, "events violations seen top64 top16 top4 top1"))
        for r in data("reuse"):
            if r["cohort"] == "all":
                assert nonincreasing(cols(r, "target repeated outside16 outside64"))
                if r["old_all"]:
                    assert nonincreasing(cols(r, "target either old_all old_tips"))
    assert int(one(methods, sample=sample, age=p, method="influence")["events"]) == pairs
    for r in methods:
        n, changes, forced, nonunit, hits, misses = cols(
            r, "events revealed_changes forced nonunit first missed")
        assert changes == forced + nonunit == sum(int(r["w" + str(i)]) for i in range(1, 11))
        assert hits + misses == nonunit and n <= changes <= int(r["available_changes"])
        assert forced == int(r["w1"]) and nonincreasing(cols(r, "events first_only units_only"))


def check_policy(name):
    data = lambda suffix: read(name + "." + suffix)
    # Independent constructions should agree on 141 tagged root joins.
    starts = select(data("policy_inputs"), population="lag")
    irregular = select(data("irregular"), cohort="lag")
    assert len(irregular) == 141
    for r in irregular:
        a = one(starts, shape=r["shape"])
        assert cols(a, "members pairs common") == cols(r, "members join seams")
        assert int(a["arms"]) == sum(cols(r, "left right"))
        assert nonincreasing(cols(r, "join members upper lower seams"))
    for r in select(data("seams"), cohort="lag", condition="domain"):
        assert one(starts, shape=r["shape"] * 8)["pairs"] == r["join"]
    scores = data("policy")
    for r in scores:
        fee = round(16 * float(r["fee"]))
        score, raw, moved = cols(r, "charged_x16 raw moved_paths")
        assert score == raw * 16 + fee * moved
        assert int(r["partial"]) <= int(r["mixed"]) <= int(r["parents"])
        if r["sync"] != "free":
            assert int(r["mixed"]) == 0
    for rows in by(scores, "population metric set stride").values():
        baseline = int(one(rows, sync="fixed")["charged_x16"])
        for group in by(rows, "fee").values():
            opt = [int(one(group, sync=k)["charged_x16"]) for k in ("level", "siblings", "free")]
            assert nonincreasing([baseline] + opt)
    keys = "population metric set stride sync fee"
    for fields, part in by(data("policy_depth"), keys).items():
        s = one(scores, **dict(zip(keys.split(), fields)))
        assert len(part) == int(s["levels"])
        for field in ("pairs", "raw", "charged_x16", "moved_paths", "partial"):
            assert total(part, field) == int(s[field])


def check_cases(name, block, k):
    data = lambda suffix: read(name + "." + suffix)
    before = one(read("replay", LATE), block=block)
    traces = select(read("traces"), root=name)
    a, lag, ok = [one(traces, set=x) for x in ("all", "lag", "ok16")]
    assert cols(before, "generated probes kept capped") == cols(a, "members probe kept capped")
    lift = one(read("probe", LATE), block=block, fail=7)
    assert cols(lift, "count trials") == cols(ok, "members probe")
    assert all(r["parents"] == lag["members"] for r in select(
        read("graph", LATE), block=block, periods=4))
    outcome = one(read("outcomes"), root=name)
    assert total(select(read("necessary"), root=name), "work") == int(outcome["failed_work"])
    deg = data("degree")
    cubes = data("cubes")
    faces = data("faces")
    for f in data("flips"):
        d = select(deg, group=f["group"], type=f["type"])
        assert total(d, "vertices") == int(f["vertices"])
        assert sum(int(r["degree"])*int(r["vertices"]) for r in d) == 2*int(f["edges"])
        for i in range(2):
            group = select(cubes, group=f["group"], type=f["type"], reverse=i)
            assert total(group, "members") == int(f["vertices"])
            assert all(int(r["members"]) == int(r["cubes"]) << int(r["dimension"]) for r in group)
        if f["type"] == "literal":
            r = one(faces, population=f["group"], order=2, disjoint=1)
            assert cols(r, "sets present") == cols(f, "separate separate_closed")
            if f["group"] == "lag":
                x = one(read("interaction"), level=0, cohort=name)
                assert cols(x, "pairs closed") == cols(r, "sets present")
    ex = one(data("corners"), population="lag", order=k)
    checks = data("corner_check")
    assert [int(r["mask"]) for r in checks] == list(range(1 << k))
    assert [r["supported_index"] for r in checks[:-1]] == ex["present_indices"].split()
    assert not checks[-1]["supported_index"] and checks[-1]["kept"] == "0"
    for r in data("peel"):
        if r["metric"].startswith("r"):
            assert int(r["peak"]) <= 20
    for group in ("lag", "all", "kept"):
        rows = select(data("peel"), population=group)
        pins = select(rows, metric="end")
        assert nonincreasing([int(r["sum"]) for r in pins])
        assert nonincreasing([int(r["zero"]) for r in pins][::-1])
        assert int(pins[-1]["sum"]) == 0
        assert one(rows, metric="any_first")["sum"] == one(rows, metric="chronological_reveal")["sum"]
        assert len(select(data("diagrams"), sample=group)) == 17
    check_policy(name)

def check_completion():
    cases = read("cases", BASE / "results")
    assert len(cases) == 7
    complete, islands = read("complete"), read("islands")
    for r in complete:
        known = one(cases, case=r["name"])
        assert r["height"] == known["span"] and r["live"] == r["revealed_live"]
        if r["closure"] == "1":
            a = one(islands, name=r["name"], policy=r["policy"])
            assert cols(a, "steps failed open") == cols(r, "steps failed open")
            assert nonincreasing(cols(a, "open retained failed"))
            assert int(a["max_retained"]) <= int(r["max_open"])
            assert int(a["max_optional_live"]) == 0
            assert r["steps"] == r["binary"]
    for r in read("prefixes"):
        assert int(r["fewer"]) + int(r["tied"]) <= int(r["records"])
        assert int(r["skipped_live"]) == int(r["live"]) - int(r["revealed_live"])
        assert nonincreasing(cols(r, "peak_max peak_p95 peak_p50"))
        if r["policy"] == "rows":
            assert int(r["tied"]) == int(r["records"])


def check_exclusions():
    global_rows = read("global.semantic")
    count = total([r for r in read("E20.continuations") if int(r["h"]) >= 24], "reach40")
    assert all(int(r["positives"]) == count for r in global_rows)
    for name in ["A", "B", "pool", "controlA", "controlB", "global"]:
        for suffix in ["clauses", "semantic"]:
            if name == "global" and suffix == "clauses":
                continue
            key = "feature" if suffix == "semantic" else "region"
            for rows in by(read(name + "." + suffix), "cohort " + key).values():
                assert nonincreasing([int(r["hit_work"]) for r in rows][::-1])
                for row in rows:
                    if name in {"A", "B", "pool"}:
                        assert int(row["hit_kept"]) == 0
                    if name == "global" and int(row["k"]) <= 2:
                        assert not int(row["hit"])
                    assert int(row["hit_work"]) - int(row["hit_kept_work"]) <= int(row["rejected_work"])
    for h in [16, 40]:
        for r in read(f"partitions{h}"):
            assert sum(cols(r, "caught unclassified")) == int(r["rejected"])
            assert nonincreasing(cols(r, "other_work hit_work clean_work"))
            assert int(r["first_work"]) + int(r["different19_work"]) <= int(r["work"])


def check_steps():
    """Independently check every disclosure with signed neighbor counts."""
    summaries = one(read("complete"), height=2120, closure=1, policy="old125")
    steps = read("E20.steps")
    assert len(steps) == 1 + int(summaries["binary"])
    known = {}
    active = set()
    opened = set()
    touches = defaultdict(list)
    terms = []
    for t in range(2120+32):
        for x in range(11):
            inputs = defaultdict(int)
            for y in (t-16, t-8, t):
                for i in range(x-1, x+2):
                    if i < 10:
                        inputs[10*y+max(0, i)] += 9 if y == t-8 and x == i else 1
            if x < 10:
                inputs[10*(t-5)+x] += 18
            for i in inputs:
                if i >= 0:
                    touches[i].append(len(terms))
            terms.append(list(inputs.items()))

    valid = 0
    for j in range(36):
        live = j % 9 in ({2, 4, 5} if j // 9 % 2 else {3, 6})
        if live == (j >= 18):
            valid |= 1 << j

    def sums(f, extra=None):
        possible, base, seen = 1, 0, False
        for site, weight in terms[f]:
            if site < 0:
                seen = True
            elif site in known:
                seen = True
                base += known[site]*weight
            elif extra and site in extra:
                seen = True
                base += extra[site]*weight
            else:
                possible |= possible << weight
        return possible << base, bool(valid & (1 << base)), seen

    def refresh(f):
        possible, ok, seen = sums(f)
        assert possible & valid
        (opened.add if seen and possible & ~valid else opened.discard)(f)
        (active.discard if ok else active.add)(f)

    for f in range(16*11):
        refresh(f)
    first = 0
    pressure, high = 0, 0
    for i, r in enumerate(steps):
        answers = list(map(int, r["answers"].split()))
        assert int(r["step"]) == i-1
        if i:
            assert len(active) == int(r["broken"]) and len(opened) == int(r["open"])
            high = max(high, len(opened))
            lo, hi, signal = cols(r, "first last factor")
            assert (lo, hi) == (min(opened)//11, max(opened)//11)
            counts = [0]*(hi-lo+1)
            for f in active:
                counts[f//11-lo] += 1
            assert counts == [int(c, 16) for c in r["by_row"]]
            asked = abs(answers[0])-1
            if signal < 0:
                pressure += 1
                assert not r["clause"] and len(opened) > 200 and asked == first
            else:
                clause = {int(v): 0 for v in r["clause"].split()}
                assert signal in active and len(opened) <= 200
                assert asked in clause and not known.keys() & clause.keys()
                assert not sums(signal, clause)[0] & valid
        for j, answer in enumerate(answers):
            key, bit = abs(answer)-1, int(answer > 0)
            assert key in touches and key not in known
            # Every additional disclosure is an actual local implication.
            forced = any(not sums(f, {key: 1-bit})[0] & valid for f in touches[key])
            assert forced == (j != 0)
            known[key] = bit
            while first in known:
                first += 1
            for f in touches[key]:
                refresh(f)
    assert not active and sum(known.values()) == int(summaries["live"])
    assert [pressure, high] == cols(summaries, "pressure_choices max_open")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without Python's -O flag to enable checks")
    for series, (p, k) in GEOMETRY.items():
        check_archive(series, p, k)
    check_cases("A", 7986, 6)
    check_cases("B", 7927, 5)
    check_completion()
    check_steps()
    check_exclusions()
    print("Checked five queue archives, both late trace families and seven complete ships")
