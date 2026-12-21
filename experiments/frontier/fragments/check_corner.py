"""Independent check of recorded high-order holes. No rule simulation."""
import csv
import struct
import sys
from pathlib import Path

ROOT = Path(sys.argv[1]) if len(sys.argv) > 1 else Path("experiments/frontier/search-results/fragments")
PHASE = (5, 3, 6, 4, 7)


def verify(case, source):
    with (ROOT / f"{case}.corners.csv").open() as f:
        example = max((row for row in csv.DictReader(f) if row["population"] == "lag"),
                      key=lambda row: int(row["order"]))
    positions = [tuple(map(int, pair.split("."))) for pair in example["row.x"].split()]
    assert all(t >= 19 and 0 <= x < 10 for t, x in positions)
    assert all(t != s or abs(x-y) > 2 for i, (t, x) in enumerate(positions)
               for s, y in positions[:i])
    original = list(map(int, example["origin_rows"].split()))
    assert len(original) == 24
    # Directly scan the recorded compressed keys. All the edited sites
    # are in stored positions. Check omission of the one missing corner
    # without building or probing an unobserved configuration.
    def packed_bit(t, x):
        return 32 * PHASE.index(t % 8) + 10 * (t // 8) + x

    def index(k):
        return sum(((k >> b) & 1) << i for i, b in enumerate(positions_index))

    positions_index = [packed_bit(*pair) for pair in positions]
    size = 1 << len(positions)
    key = sum(original[t] << packed_bit(t, 0) for t in range(24) if t % 8 in PHASE)
    common = ~sum(1 << b for b in positions_index)
    hits = {}
    data = Path(f"build/wave/lag4-{source}--1.bin").read_bytes()
    assert len(data) % 20 == 0
    for i in range(0, len(data), 20):
        v = int.from_bytes(data[i:i+20], "little")
        diff = v ^ key
        if not diff & common:
            assert index(diff) not in hits
            hits[index(diff)] = i // 20
    expected = list(map(int, example["present_indices"].split()))
    assert len(hits) == size - 1 and size - 1 not in hits
    assert [hits[i] for i in range(size-1)] == expected

    # Independently match full records in the chronological probe trace.
    observed, work = {}, {}
    cols = [16*t+x for t, x in positions]
    common = ~sum(1 << b for b in cols)
    key = int.from_bytes(struct.pack("<24H", *original), "little")
    data = Path(f"build/wave/check-{source}.trials").read_bytes()
    assert len(data) % 52 == 0
    for i in range(0, len(data), 52):
        diff = int.from_bytes(data[i:i+48], "little") ^ key
        if not diff & common:
            idx = sum(((diff >> b) & 1) << j for j, b in enumerate(cols))
            assert idx not in observed
            observed[idx] = i // 52
            work[idx] = struct.unpack_from("<HBB", data, i+48)
            if idx == size - 1:
                assert work[idx][1:] == (0, 0)
    print(case, "positions", positions, "supported", len(hits), "recorded trials", len(observed),
          "missing corner trial", observed.get(size-1), "probe", work.get(size-1))
    with (ROOT / f"{case}.corner_check.csv").open("w") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(("mask", "supported_index", "trial_index", "probe", "kept", "capped"))
        for i in range(size):
            writer.writerow((i, hits.get(i), observed.get(i), *work.get(i, (None,)*3)))


if __name__ == "__main__":
    verify("A", "7986-54")
    verify("B", "7927-243")
