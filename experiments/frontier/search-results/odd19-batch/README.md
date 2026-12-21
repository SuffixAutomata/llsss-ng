# B36/S245 at 2c/5, odd width 19

18 fresh runs with 16 workers yielded three distinct verified ships.
All trials used the same search order policy. An idle worker can take
untried siblings from another worker, and the first completion stops
the search. The sampling seed selects observations only. Parallel
scheduling can change the winner even with identical search parameters.

| Active span | Completion depth | Ordinary | Instrumented | Single-phase RLE |
|---:|---:|---:|---:|---|
| 463 | 483 | 5 | 9 | [Ship A](b36s245-2c5-w19odd-span463.rle) |
| 586 | 606 | 0 | 3 | [Ship B](b36s245-2c5-w19odd-span586.rle) |
| 1,191 | 1,211 | 1 | 0 | [Ship C](b36s245-2c5-w19odd-span1191.rle) |

The saved RLEs use a minimum-population phase. The validation checks
all five rendered phases against simulation, allowing for the vertical
origins of the display tiles. It checks displacement (0, −2) on the
infinite plane after five generations and rules out earlier translation.
The exact trimmed sequence of half-rows at indices 5y + 2t identifies
each ship up to translation and phase. The two longer ships agree for
their first 44 active-span rows. Ship A and the supplied 402-row ship
agree for 37. None of the 18 runs returned the supplied ship.

## Timing

| Mode | Trials | Median wall time | Range | Median million choices/s |
|---|---:|---:|---:|---:|
| Ordinary | 6 | 0.968 s | 0.872–2.269 s | 93.13 |
| Every 16 local, every 32 global | 12 | 1.638 s | 1.562–3.631 s | 52.90 |

The [raw timings](times.csv) include process startup, the launcher in
the instrumented runs, and writing samples. Postprocessing and separate
ship verification are excluded. Runs were serialized on CPUs 0–15 of
the i7-12700. Each group of three contains one control whose position
rotates. Dense trials use distinct seeds. Different search trees make
wall time alone noisy. Dividing total time by total choices in each
mode gives a cost ratio of 1.79. This is an observed average, not a
runtime ceiling. Peak RSS includes process high-water effects and can
reflect memory inherited from the launcher.

No global observation buffer overflowed. The dense runs wrote 5,584 MiB
of observations in total. These frequencies are expensive for longer
searches. They were chosen after short calibration runs, which are
excluded from the table.

## Correlations

[Newest-block groups](blocks.csv) captured 21,868,758 observations.
Within each run we compare the full ten-row window at all depths.
Summing those within-run counts gives 30 extra visits at the same
depth and 28 extra depth occurrences of previously seen windows.
Of 21,866,164 distinct newest-five-row blocks summed over runs,
2,488 had multiple older blocks. The sample is of visited search
prefixes and stops at the first solution. It cannot establish how
many descendants an exact visited set would have saved.

[Separator groups](positions.csv) use the same scoring as the
[global analysis](../../SEARCH.md#global-correlations-across-branches).
For each position a deterministic hash of the whole separator, depth,
position and run seed samples groups at about 1 in 224. The other stream
selects newest blocks at about 1 in 32. Each table entry below pools
counts across runs, weighting by observed windows and keeping the
families from different runs separate.

| Pair start from axis (zero-based) | Entry savings | Extra savings from pooling across older blocks |
|---:|---:|---:|
| 1 | 0.14% | −0.10% |
| 2 | 0.64% | −0.15% |
| 3 | 1.81% | 0.25% |
| 4 (center) | 2.98% | 0.79% |
| 5 | 3.61% | 1.18% |
| 6 | 2.90% | 1.23% |
| 7 | 0.65% | 0.28% |

Pair 5–6 won on total savings in all twelve runs (3.36–3.88%).
This revises the earlier sparse estimate favoring 6–7. The difference
from the center is small. These are representation costs, with no
allowance for computing or updating the representation.

[Local continuation counts](local.csv) cover 43,735,235 sampled
prefixes. At eight rows, 5,725,488 survived and 34 were censored.
At 32 rows, 452,150 survived and 1,143 were censored. A layer is
censored when the local expansion exceeds 8,192 paths. The local
replay uses chronological projected support. Survival does not
guarantee an eventual return.

## Reproduction

Use a fresh output directory. The batch script times and verifies the
searches. Worker scheduling varies, so observed ships and times may
differ. Run the analysis separately, after timing.

```sh
make -j4
bash experiments/frontier/build-valley.sh
export OMP_NUM_THREADS=16 OMP_THREAD_LIMIT=16
taskset -c 0-15 python3 -B experiments/frontier/odd19_batch.py build/odd19-repeat 6 16 32
for cfg in build/odd19-repeat/run*/config.json; do
    d=$(dirname "$cfg")
    python3 -B experiments/frontier/valley.py global "$d"
    build/valley/replay B36/S245 2 5 odd 10 8192 --counts <"$d/epoch-0.dat" >"$d/local.csv"
done
```

The single-epoch command applies to these short runs. If a checkpoint
was reached, concatenate the committed epochs in sequence before replay.
