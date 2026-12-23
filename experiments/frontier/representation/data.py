"""Scratch formats shared by the offline scripts."""
from pathlib import Path
import os
import numpy as np

ROOT = Path(os.environ.get("REPRESENTATION_DIR") or "build/representation")
TAGS = {"A": "7986-54", "B": "7927-243"}
TRIAL = np.dtype([("path", "<u2", (24,)), ("cost", "<u2"), ("kept", "u1"), ("cap", "u1")])
FEATURE = np.dtype([("ids", "<u4", (5,)), ("sizes", "<u2", (5,)), ("varying", "<u2", (5,)),
                    ("pairs", "<u4", (5,)), ("fixed", "<u4"), ("product", "<u8"), ("cycles", "<u8")])
assert TRIAL.itemsize == 52 and FEATURE.itemsize == 80


def arrays(f):
    trials = np.memmap(f"build/wave/check-{TAGS[f]}.trials", mode="r", dtype=TRIAL)
    features = np.memmap(ROOT / (f+".features"), mode="r", dtype=FEATURE)
    assert trials.size == features.size
    ref = np.zeros(trials.size, bool)
    if f == "A":
        ref[817249] = True
        x = (ROOT / "ships/b36s245-3c8-w20even-span2120.rows").read_text().splitlines()[1]
        assert np.array_equal(np.fromstring(x, sep=" ", dtype=np.uint16)[1882:1906], trials["path"][817249])
    return trials, features, ref


MARK = np.dtype([(k, "<u4") for k in
                 "id depth remaining final a4 a8 a16 a24 a64 copies reference bound".split()] +
                [("product", "<u8"), ("cycles", "<u8"), ("sizes", "<u2", (5,)), ("variation", "<u2", (5,))] +
                [(k, "<u2") for k in "live extent occupied changes mirror outside".split()])
assert MARK.itemsize == 96


def archive(f):
    return np.memmap(ROOT / (f+".marks"), mode="r", dtype=MARK)


def cohorts(rows):
    depths, start = np.unique(rows["depth"], return_index=True)
    for h, i, j in zip(depths, start, list(start[1:])+[len(rows)]):
        yield int(h), rows[i:j]


SIGNAL = np.dtype([(k, "<u2") for k in
                   "n population changes active outer extent uncertainty projected".split()])
HISTORY = np.dtype([("past", SIGNAL, (4,)), ("future", SIGNAL, (4,)),
                    ("visited", "<u4"), ("stopped", "<u4")])
assert HISTORY.itemsize == 136


def histories():
    return np.memmap(ROOT / "E20.history", mode="r", dtype=HISTORY)


BOUND = np.dtype([("visited", "<u2"), ("attempted", "<u2")] +
                 [(k, "<u2", (4,)) for k in ("entropy","population","extent","changes")])


def bounds(series):
    return np.memmap(ROOT / (series+".bound"), mode="r", dtype=BOUND)

STOP = np.dtype([("trial", "<u4")]+[(name, "<u2") for name in
                "spent depth peak open rest bound frames log_count high sum others alternatives".split()])
assert STOP.itemsize == 28


def stops(series):
    return np.memmap(ROOT / (series+".stop"), mode="r", dtype=STOP)
