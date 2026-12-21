# Sampling a running row search

The first [experiment](README.md) starts on known ships. This one counts
every decision in an ordinary open projected search and samples the
surviving prefixes, including those about to die. It uses a separate
instrumented binary. The normal build leaves the observer out.

## Running the 3c/8 even width 20 experiment

From the repository root, use a new directory. The build uses CMake,
GCC and OpenMP on Linux. The script uses Python 3 and the standard library.

```sh
bash experiments/frontier/build-valley.sh
python3 -B experiments/frontier/valley.py start runs/even20
```

This searches B36/S245 at 3c/8 even width 20 with 16 workers. It stops
on the first ship or exhaustion. It writes a checkpoint every 180 seconds
and on Ctrl+C. Wait for the save before resuming. A found ship goes to
`ship.rle`. No partial RLEs are printed. The search runs in the foreground.

```sh
python3 -B experiments/frontier/valley.py status runs/even20
python3 -B experiments/frontier/valley.py report runs/even20
python3 -B experiments/frontier/valley.py resume runs/even20
```

Status and report use completed snapshots, even while the search runs.
The first report may have to wait for the first snapshot. Report replays
the snapshots from scratch on one CPU. Run it during a pause if CPU
allocation matters. Keep the whole directory. The analysis needs
`config.json` and `epoch-*.dat`. Resume also needs `save_latest`. A crash
can leave a final measurement ahead of the last solver checkpoint. When
that interval is searched again the new measurement replaces it by
starting choice count. An old status can refer to a previous pause.

Change the rule, speed, width, symmetry, threads, average sample interval
or checkpoint interval when starting. For example the short negative
control can be reproduced with

```sh
python3 -B experiments/frontier/valley.py start runs/high12 3c7-w12 \
  --rule B36/S23 --symmetry asymmetric --threads 16 --every 8192 --seconds 1
python3 -B experiments/frontier/valley.py report runs/high12
```

Use coprime orthogonal speeds with 2k < p ≤ 8 and 10–15 independent bits
at an odd, even or unrestricted edge. The ten-bit c/7 and c/8 searches
use dense pairs and are excluded. This launcher uses the row checkpoint
queue directly. It does not run the partition manager.

The default probability is 1/1,048,576 per eligible prefix. This gave
a projected 50,000 samples per hour at the early 3c/8 rate, assuming
it persists. Snapshots accumulate on disk. Short runs can use denser
sampling. The pilot with `--every 8192` and `--seconds 5` recorded 36,137
samples in about 4 MiB. Space depends on domain sizes. Every worker
buffers its samples until the next snapshot.

## Interpreting the files

Open `analysis-8192/valley.svg` in a browser. The upper strip shows
survival after eight chronological steps. Below it, darker pairs have
more repeated sets of compatible suffixes. Hover for the denominator.
An edge position is measured from the axis, or from the left for an
unrestricted strip. Each foreground report produces these tables.

| File | Unit of observation |
|---|---|
| depth.csv | Every decision at each depth, excluding the initial blank window. Counts include trials, kept choices, open gaps, eligible prefixes and samples. |
| layers.csv | Sampled prefixes grouped by depth and lookahead. Death means no projected continuation to that horizon. |
| splits.csv | Counts of compatible contexts and cost at every interior two-column separator, summed over complete nonempty families. |
| families.csv | Eight-row entry counts grouped by population at four rows and survival through 32. Columns center, pilot and oracle give remaining costs. |
| summary.csv | Savings weighted by the number of distinct windows per family. Fixed and oracle use hindsight. Pilot chooses at four rows. |

The paired fields use the [same exact context grouping](README.md#procedure)
as the known-ship study. All savings refer to the entry-count model.
The report discards incomplete layers individually. To try more than
8,192 paths per layer, rerun `report runs/even20 --cap 65536`. The report
goes to a separate directory. This does not touch the running search.

A sample is taken after any swapped pair has closed, before choosing the
next order, after loop and completion checks. It contains the exact last
2p rows and the live projected domains, including any restrictions from
job splitting. Each worker draws geometric gaps independently. Assignment
to workers and thus the samples can change across runs. The replay uses
the same support code with chronological local decisions. It omits
ancestor loop checks, the early orientation filter and any later work
donations. A local continuation can still fail later. Each sample is a
separate family. This measures opportunities inside visited subtrees and
does not merge different prefixes into a global BFS frontier.

## Two checks on the hypothesis

In a [20-second sample](search-results/even20/summary.csv) of 3c/8 even
width 20, the solver tried 504,856,576 choices. Of 36,137 sampled prefixes,
5,276 had an eight-row continuation and 282 had a 32-row continuation.
None hit the layer cap. The adaptive pair reduced eight-row entry count
by 4.37%, against 3.68% at the center and 5.32% with hindsight per cut.

The [size breakdown](search-results/even20/families.csv) explains that
small lead. Four samples with 256–511 choices of four appended rows
and a surviving 32-row continuation saved 263 additional entries.
Across all samples the net advantage was only 232. A promising test is
to use a fixed pair unless a cheap estimate shows a particularly wide
family. More of the search is needed to see how often that opportunity
recurs. This was an early DFS sample, with no conclusion about existence
or the rest of the search.

The [complete HighLife control](search-results/highlife12/summary.csv)
at unrestricted width 12 and 3c/7 exhausted after 511,695,227 choices
and 174,316,970 kept. I interrupted and resumed with one-second checkpoints
and obtained the same totals as uninterrupted searches. Among 21,092
samples, 716 survived eight rows. Here the four-row choice saved 10.46%
against 12.82% at the best fixed pair. Two separate uninterrupted timing
runs per build with 16 workers on CPUs 0–15 and default sampling took
6.154 and 6.151 seconds normally, 6.271 and 6.257 seconds instrumented.
These numbers include startup and exclude offline reporting.

## Global correlations across branches

Use the separate build above, rebuilding it if it predates global sampling.
The following short test usually finds a ship very quickly on the test host.

```sh
python3 -B experiments/frontier/valley.py start runs/odd19-global 2c5-w19 \
  --rule B36/S245 --symmetry odd --every 4096 --global-every 1024
python3 -B experiments/frontier/valley.py global runs/odd19-global
```

`--every` controls the original independent samples. The optional
`--global-every N` adds two streams of **whole groups**. At an eligible
prefix let A and B be the older and newer p rows. Each stream retains
the complete 2p rows. Hashes select observations only. Grouping compares
the actual bits.

* The first stream selects each B with probability about 1/N. All visits
  with that B are included, even at different depths, on different
  workers, or after resuming. This allows us to distinguish equal AB
  from different histories giving the same B. Equal B alone is
  insufficient for merging.
* The second stream selects groups defined by depth, position x and the
  entire two-column separator at x in AB. There are m interior positions,
  each using probability about 1/(mN). All visits to a selected group are
  recorded. The choice of groups is deterministic for a given sampling seed.
  Use a different positive `--sample-seed` on each new run to vary key
  selection. This also changes the local samples. Resume retains the seed.

The analysis uses a temporary SQLite file to sort samples from all epochs.
It needs scratch space in the run directory. The `global` subcommand also
works on existing runs, using independent observations when the extra
streams are absent. Independent sampling at rate 1/N retains both of a
pair of visits with probability 1/N². Consequently those results can
severely understate sharing. Neither mode enumerates an entire BFS layer.

The tables under `global/` are

- `blocks.csv` and `depth.csv`. The former counts full windows, newer
  blocks and newer blocks with multiple older blocks over the whole run.
  The latter applies these definitions per depth. `same` counts visits
  beyond the first at a depth, and `earlier` counts distinct windows at
  that depth that also appear at smaller depths.
- `positions.csv` and `pairs.csv`. The latter retains depth. A group
  with variation on both sides is nontrivial. A nontrivial group that
  contains the entire Cartesian product is closed. `extra` counts absent
  combinations that forgetting compatibility would introduce. `cross`
  counts groups with multiple A blocks. `cost` scores the pooled windows
  using the [entry model](README.md#procedure). `separate` applies the
  same model after subdividing each group by A. A positive pooling delta,
  (separate − cost) / words, measures the extra savings across histories.
  Pooling can also break up formerly identical suffix lists. Check
  `largest` against `words` before drawing conclusions from a position.

The short width-19 example produced about 6 MiB per run. For long runs
start with `--every 1048576 --global-every 65536` and check disk usage.
A worker buffers at most 524,288 global observations per checkpoint.
On overflow the search continues and the global report refuses the
incomplete groups. Shorter checkpoint intervals reduce this risk.

On the 16-worker HighLife 3c/7 asymmetric width-12 control, with
`--every 4096 --global-every 16384`, the instrumented build ran in
7.041 and 7.072 seconds, versus 6.116 and 6.107 seconds normally.
All searches exhausted in 511,695,227 choices. An interrupted run with
one-second checkpoints and a resume produced identical global tables.
Analysis time is separate. Run `python3 -B experiments/frontier/check_global.py`
to verify the grouping on a synthetic product.

Two [width-19 samples](search-results/odd19-global/) reached the first
completion at depth 483, including 20 blank rows. They saw different
amounts of the tree before stopping. Both favored columns 6 and 7,
counting from zero at the axis. For example in dense1, of 6,934 windows
in the selected groups for that position, processing each A separately
cost 6,767 entries and pooling cost 6,530. The largest group had 825
windows. These counts concern the visited families under a particular
schedule. They do not measure speedup from using that separator.


## Dense short-run timings

See the [18-run width-19 batch](search-results/odd19-batch/README.md)
for the denser follow-up. The launcher now accepts local intervals below
1,024. Reserve these settings for short, monitored runs. The local sample
buffer grows until the next checkpoint and can exhaust memory on a long
search. The global buffer has a separate overflow flag.
