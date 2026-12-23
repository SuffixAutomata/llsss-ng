# Choosing a two-column separator along a known ship

For the broader question of what the frontier should retain, start
with the [representation survey](REPRESENTATION.md). Its
[interactive experiments](search-results/representation/explorer.html)
compare phase orders, candidate counts and incomplete selection.
The [hidden row counts](representation/WEIGHTS.md) help
[choose a family](representation/VOLUME.md) and prioritize
[a short pass within it](representation/GRID.md). The
[saved routes panel](search-results/representation/explorer.html#archive)
shows how the policy affects later layers. The
[sibling groups panel](search-results/representation/explorer.html#siblings)
shows [what it costs](representation/TURNS.md) to finish the
selected branches or stop at their first witnesses.
The [reproduction guide](representation/README.md) includes checks
that work without the local checkpoint archives.

For measurements on ordinary search branches, see [Sampling a running row search](SEARCH.md).
For the new solver, see [breadth-first search](../../ADAPTIVE_SEARCH.md#breadth-first-frontier)
and the [ARM runs](search-results/engine/README.md).
The [roadmap assessment](ROADMAP.md) compares alternative operations
on the same saved inputs and explains what these measurements can establish.
The [late even-20 experiment](LATE.md) tests which histories can be
merged and how many continuations share the same local calculations.
The [cell and neighborhood measurements](FRAGMENTS.md) compare moving
seams with local repairs and joint propagation between overlapping
updates. The [offline viewer](search-results/fragments/viewer.html)
replays a supplied ship one decision at a time.
The [transfer and selection timings](CONTACTS.md) test whether choosing
a local representation pays for itself on the late even-20 traces.
The [temporary seam bounds](TEMPORARY_SEAMS.md) estimate how much
work could be shared within a group of siblings.

The experiment asks whether four rows of local alternatives predict a useful
place to split a family of eight-row continuations. The strongest example
with good coverage is 3c/8 even in B36/S245. The improvement over a well
chosen fixed pair was small and varied with sampling offset. The measurements
favor keeping an inexpensive fixed fallback.

## What was measured

[Ships](ships/) and [verified dimensions](results/cases.csv) are included.
The three supplied RLEs have filenames giving the width over all phases
and the active span in flattened rows. The original Life 3c/7 file said
w27. Phases 2 through 6 reach width 29. The 262-row starting image of
3c/8 occupies 2,120 flattened positions from −3 through 2,116 inclusive
before adding any blank windows. The 2c/5 example occupies 402.

The slow controls are Paul Tooke's c/5 and Andrew J. Wade's c/6 extracted
from Golly 4.2's `Patterns/Life/Spaceships/short-thin.rle`, plus the two
[2×2 c/6 patterns posted by DroneBetter](https://conwaylife.com/forums/viewtopic.php?p=224449)
on March 18, 2024. The latter give a matched comparison of odd and even
symmetry at eight independent bits. The Life controls have unrestricted
edges. Rule, effective width, symmetry and speed vary, so the table cannot
isolate the effect of speed.

Each row of the following table uses the complete eight-step layers only.
Coverage gives the number of those layers over all sampled cuts. The last
four columns give the percentage of flat pair entries saved, weighted by
layer population. Larger is better. Neither memory in bytes nor elapsed
solver time was measured by this score.

| Rule | Speed and width | Coverage | Center | Best fixed | Four-row choice | Best at each cut |
|---|---|---:|---:|---:|---:|---:|
| B36/S245 | 2c/5 odd 19 | 33/34 | 10.23 | 10.23 | 10.33 | 12.88 |
| B36/S245 | 3c/8 even 20 | 154/190 | 12.53 | 12.65 | 15.08 | 19.30 |
| B36/S245 | 3c/8 even 20, offset 5 | 149/190 | 13.89 | 13.89 | 14.62 | 20.27 |
| B3/S23 | 3c/7 odd 29 | 9/85 | 26.17 | 38.77 | 32.77 | 42.97 |
| B3/S23 | c/5 unrestricted 11 | 28/38 | 20.78 | 28.94 | 31.68 | 34.36 |
| B3/S23 | c/6 unrestricted 12 | 26/86 | 15.52 | 32.18 | 31.99 | 36.46 |
| B36/S125 | c/6 odd 15 | 15/20 | 4.72 | 5.49 | 4.72 | 7.51 |
| B36/S125 | c/6 even 16 | 19/25 | 3.39 | 8.05 | 4.82 | 8.42 |

![Separator savings for 3c/8 by position and cut](results/even.svg)

The two 3c/8 samples use different cuts of the same ship. Their lookahead
intervals overlap. At the central separator, 277 of the 303 complete
eight-row layers would admit extra combinations if we simply recombined
all left and right sides sharing the pair. In all, the recombination adds
520,021 combinations to 348,775 observed windows. This measures loss of
the current support constraints. Some missing combinations might satisfy
the equations internal to the eight rows. The test does not decide
whether they extend to ships.

## Procedure

1. [Simulate](ships.py) the RLE in the infinite plane, check the least
   translation period and displacement, and check reflection over every
   phase. For these coprime speeds use index `p*y+k*t` with y increasing
   towards the rear. Omit the reflected half. Column zero is nearest the
   axis or is the leftmost column for unrestricted strips.
2. [Replay](probe.cpp) the verified trajectory through the blank return,
   using chronological `ProjectedCycle` for all ships. Keep both orientations
   for unrestricted strips. This includes the special 3c/8 lower-row test.
   It is a controlled comparison using the same row representation even
   where the default solver would choose a different one.
3. Every 11 rows, beginning at cut 0 or 5, freeze the prefix and enumerate
   **all** supported successors locally, including departures from the
   reference. Stop sampling 32 rows before the end. The blank starting
   window is excluded from cut numbers. At cut zero require first activity.
   Complete layers up to 32, discarding a layer and all deeper results
   once it exceeds 8,192 paths. The reference window must appear at each
   complete layer. These are local expansions along a known positive
   trajectory. They do not estimate the global breadth-first population.
   Large layers are preferentially censored, especially for Life 3c/7.
4. [Group](report.py) each window into left part L, separator S of two
   columns and right part R. Keep at least one independent column on each
   side. At fixed S group L values by identical exact lists of R values.
   Each class is a genuine product of size a×b and costs min(ab, a+b)
   entries here. Sum across all classes. This ignores indexing overhead,
   different entry widths, compilation cost and reuse between layers.
   It is a constructive encoding, with no claim of minimal Boolean rank.
5. [Choose](summary.py) the cheapest position at depth four, breaking ties
   towards the center and then the smaller column. Score that position
   at depth eight. Both best fixed and best per cut use hindsight at
   depth eight. A fixed position is optimized separately for each sample.
   The heatmap shows the offset-zero sample.

## Reproduction

Run from the repository root on Linux with GCC, OpenMP and Python 3.

```sh
OMP_NUM_THREADS=12 OMP_THREAD_LIMIT=16 taskset -c 0-15 bash experiments/frontier/run.sh
```

The script writes to `build/frontier`. [Independent checks](check.py)
recompute scalar evolution on the unrolled ships, test the two extreme
separator examples and validate the first, middle and last windows of
each saved layer where available. The checked-in [results](results/) include

- [Cuts](results/cuts.csv) with the deepest complete layer and the number
  of alternative first rows after one step. For 32-step survival, exclude
  the reference first row. Where enumeration was capped, try up to 2,048
  further candidate tests per still unresolved alternative. Survivors
  have a 32-step witness. Unknowns ran out of budget.
- [Layers](results/layers.csv) with candidate trials, supported paths,
  distinct full rolling windows and distinct first rows including the
  reference. Beyond 2p steps, 6,855,824 path endpoints were checked with
  zero same-layer duplicates within a cut. This comparison excludes
  visits at different depths and between cuts.
- [Splits](results/splits.csv) at depths 4, 8 and 2p where available, or
  at the last complete depth below 4. Groups count distinct S, trivial
  groups have a single L or R, exact groups allow the full product,
  extra counts missing combinations, classes counts distinct R lists
  summed over S, and cost is the entry score.
- [Policy comparison](results/summary.csv) with coverage and savings.

The standard sampler uses only the supplied and extracted trajectories.
It never launches an open search or changes a solver checkpoint.
