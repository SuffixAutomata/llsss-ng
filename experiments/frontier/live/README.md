# Live tests of frontier representation and scheduling

These runs implement the [next stage of the representation survey](../REPRESENTATION.md#what-i-would-build-and-what-would-change-my-mind).
They charge the work of discovering children outside the saved paths.
See the [solver options and invariants](../../../ADAPTIVE_SEARCH.md#optional-storage-and-reactivation)
and the [reproduction instructions](#reproduce). The [cost tables](results/costs.md)
give elapsed time, CPU, peak resident memory, choices and the range of
paired time ratios for each setting. [Open the comparison locally](results/explorer.html)
to switch between complete searches, prefix coverage, queue checks,
checkpoint costs and reactivation. The page embeds the measurements
and works offline.

## What I would run

**Keep the existing defaults.** Use the new settings for specific
jobs. Across these runs the best choice depended on the speed,
width and the cost of a local test.

The clearest win was the wide bounded negative. On the final build,
selective joins plus compression took **355 s and 209 MB** against
**486 s and 332 MB** for plain chronological search. Both certified
no return through W = 120. The same join policy took longer in
the adjacent positive and negative controls at a different speed.

The [445 complete searches](results/costs.md#complete-searches)
covered 13 configurations, with 141 returns, 256 bounded negatives
and 48 exhaustions. All runs for a given configuration agreed.
The four distinct RLE files contain three physical phase sequences.
Each wide setting ran once per build. The smaller searches and the
two archived jobs had three repetitions per setting.

* For **4c/9 odd-23**, try `--frontier-pairs selective` or
  `--frontier-pairs scaled`. Selective saved 27% of total CPU on
  the wide bounded search in three series. Delayed joins were faster
  on the narrower held-out 4c/9 case with one worker.
* For the **late 3c/8 even-20** jobs, use scaled joins. They saved
  time even after paying for the larger queue and a common follow-up.
  Automatic pairs already use the scaled check at 3c/8 with 9 or
  10 free bits, including both even-18 and even-20.
* If queue size limits a run, try **Zstandard**. With automatic pairs
  on the final wide run it saved 83 MB of peak RSS at a cost of
  1.54 s over eight minutes. Plain checkpoints remain the portable choice.
* Leave **rebuild** off for a one-row restart. Intersecting replayed
  lists cut choices but took longer on all four archived partitions.
* Use **grid** to sample a broader set of early survivors. Its extra
  coverage did not bring the recorded ship forward. For a full answer
  include the cost of draining all remaining work. Untried siblings
  must stay recoverable, even in a family that has already produced
  a hit.

To run the combined policy on the wide case after building with
Zstandard, start from the repository root.

```sh
build/live/rlife llsss --adaptive-returns=frontier --rule B36/S245 \
  --symmetry odd 4c9-w23 --return-by 120 --threads 8 --max-memory 4GiB \
  --frontier-order chronological --frontier-step 16 --frontier-lookahead 24 \
  --frontier-cache 0 --frontier-pairs selective --frontier-storage zstd \
  --phase-progress --phase-timings --partials none
```

For the chronological control on this case, change the pair setting
to `auto` and storage to `plain`. To reproduce the two priority
variants, add `--frontier-pass grid` or `--frontier-pass cutoff`
to that control. The [driver](search.py) also separates output paths
and records process costs.

## Measurements

### Storing and splitting the queue

The [checkpoint commands](results/cold.csv) ran three times per
archive. Each split wrote four children. Every restored plain file
matched the normalized original byte for byte. Every child sequence
reproduced the parent's complete blocks in order, with multiplicity.

| Archive | Plain → Zstd MB | Save s | Load s | Split s | Previous plain split s | Restore s |
|---|---:|---:|---:|---:|---:|---:|
| E20-h1874 | 410.2 → 299.4 | 1.097 → 1.575 | 0.596 → 0.439 | 1.100 → 0.806 | 3.101 | 1.269 |
| O25-h28 | 825.8 → 206.7 | 2.204 → 2.680 | 1.261 → 0.332 | 2.188 → 0.554 | 6.226 | 2.053 |
| O21-h330 | 14.0 → 11.3 | 0.063 → 0.091 | 0.043 → 0.040 | 0.056 → 0.048 | 0.133 | 0.074 |
| L27-h24 | 21.6 → 11.3 | 0.098 → 0.153 | 0.069 → 0.055 | 0.075 → 0.049 | 0.188 | 0.117 |

Arrows run from plain to Zstandard. Save includes reading the
source. Load can leave blocks encoded. Restore includes decoding
every block and writing the plain file. These are elapsed medians
on local storage with an uncontrolled OS page cache.

**The new partitioner helps even with compression off.** It reads
and checks the parent once and transfers complete blocks to children.
The previous partitioner took 2.36–2.85 times as long for plain
files. On O25 the peak resident size during a split fell from 852.6
to 233.5 MB when the new partitioner operated on compressed blocks.

**When does coding pay for itself?** Add the save and first split
within each repetition, then take the median. The O25 total fell
from 4.438 to 3.239 s. It rose from 2.197 to 2.380 on E20,
0.118 to 0.138 on O21 and 0.173 to 0.201 on L27. Saving space
helped every archive. Only O25 recovered the extra encoding time
in a single split.

### Reactivating inactive partitions

We reopened one real partition per archive and advanced one
chronological row without probing. The table shows plain storage
and automatic pairs. Each time is the median of three runs in
milliseconds. Both columns include reading and saving the partition.

| Archive | Input jobs | Plain ms | With replay ms | List entries removed | Choices before → after | Output before → after |
|---|---:|---:|---:|---:|---:|---:|
| E20-h1874 | 18,793 | 63.66 | 103.26 | 8,254 | 42,328 → 40,666 | 35,662 → 35,626 |
| O25-h28 | 6,313 | 55.35 | 65.05 | 3,071 | 22,884 → 21,337 | 18,978 → 18,978 |
| O21-h330 | 2,568 | 35.28 | 50.25 | 618 | 5,399 → 5,355 | 4,791 → 4,781 |
| L27-h24 | 2,025 | 76.17 | 81.54 | 7,128 | 26,427 → 23,128 | 18,658 → 18,658 |

Across [all 24 comparisons](results/activate.csv) of four archives,
three pair policies and two storage formats, replay reduced choices
and refuted **zero** whole input jobs. The ratio of median wall times
with and without replay ranged from 1.07 to 1.66. A longer advance
could amortize the cost. This test measures the first row only.
For a fixed rebuild and pair policy, both storage formats produced
exactly the same records, including bounds, lists and multiplicity.

Shrinking an input list can also change which later joins pass the
product gate. On E20 with automatic pairs, replay lost 40 short
histories and gained four. The known ship survived every run.
The [literal comparison](results/reopened.csv) on this partition
tested all six pair and replay combinations at h = 1,899. The
policies disagreed on the presence of 169 paths and on the lists
of 3,838 shared paths. No physical continuation of another 57 rows
could distinguish the six queues. This extra check applies only to
the even-20 rule and width.

### Early coverage and the known route

The two full jobs are A (block 7,986, record 54) and B (block 7,927,
record 243) in the B36/S245 3c/8 even-20 archive. A contains the
known ship. The control generated 2,993,096 and 3,506,360 trials.
After merging the early and remaining streams, **all 6,499,456
trials** agreed with the original rows, costs and verdicts, including
491 capped probes. The jobs retained 30,632 and 15,216 records.

At each actual first-pass budget below, cells give **confirmations /
distinct eight-row families**. After cutoff finishes, its chronological
drain continues to count against the larger grid budget.

| Job | Total generation and probe choices | Chronological | Cutoff | Grid |
|---|---:|---:|---:|---:|
| A | 399,307 | 73 / 8 | 26 / 26 | 31 / 31 |
| A | 599,454 | 103 / 12 | 67 / 29 | 48 / 48 |
| B | 536,493 | 69 / 6 | 27 / 27 | 35 / 35 |
| B | 761,791 | 88 / 6 | 76 / 28 | 48 / 48 |

Grid spreads its hits across more families. At its two budgets the
largest chronological families alone contribute 42 and 49 hits.
The chronological effective counts are 3.93 and 2.25 families.
Grid reaches 48 in both cases. It also pays for 162 of 311 turns
in A and 190 of 405 in B that never reach a trial. Grid prices
4,267 and 5,814 candidate rows, compared with 2,306 and 3,274 for
cutoff. The two grid passes leave 86 and 96 cursors, including
17 and 15 interrupted probes.

**What did missing branches cost?** The [offline bounds](../representation/TURNS.md#bounding-the-number-of-first-hits)
put the grid at 0–59 confirmations and 436,896–3,802,688 choices
on A, and 1–56 confirmations and 493,163–4,585,642 choices on B.
The live results fit both bounds. All four selections reproduce the
[predicted totals](../search-results/representation/prefix_costs.csv)
for families that have trials, including all their confirmations,
ordinary caps and probe costs. The live turns that never generated
a trial were relatively cheap. For grid they used 15,154 choices
on A and 16,262 on B, less than 3% of either pass.

The costly misses came from productive families. Grid selected
80 such families in A and 78 in B. Of the 32 and 30 that failed
to confirm within a turn, **19 and 20** would have fit if only
probing counted. Generation used 174,791 and 167,927 choices across
these unsuccessful turns in productive families.

The first chronological confirmation cost 2,988 choices in A and
25,275 in B. Grid needed 15,144 and 18,237. For the actual ship in A
the chronological confirmation arrived after 39,989,322 choices
at rank **8,030** among confirmations. Cutoff reached it at rank
8,051 and grid at 8,070, both during the drain. Both passes chose
its eight-row family. Both spent 7,715 choices generating rows and
477 probing its first 123 trials. The first confirmation there
needed 10,956 probe choices alone. The complete family contained
24,454 confirmations. The known route ranked **7,100th within that
family** under all three orders. A larger allowance alone could
never reach it in a turn that stops at the first hit and keeps this
suffix order. Keeping one representative would be unsafe.

### Cost through the next chronological cut

Each run pays for the original job, saving its queue, reopening it,
then advancing every survivor to h = 1,923 at the same probe horizon.
These are three-run medians of whole-process elapsed seconds and
millions of choices. [All resource measurements](results/costs.md#archived-jobs-through-h--1923)
include the work of failed siblings. The reference here runs the
full pair test, as in the archived experiment.

| First traversal | A seconds | A choices M | B seconds | B choices M |
|---|---:|---:|---:|---:|
| Chronological | 79.58 | 165.00 | 53.07 | 115.77 |
| Cutoff | 78.92 | 165.00 | 53.54 | 115.77 |
| Grid | 78.90 | 165.00 | 53.62 | 115.77 |
| Projected | 79.14 | 165.21 | 54.04 | 116.70 |
| Scaled | 69.04 | 227.37 | 47.46 | 177.16 |
| Delayed | 77.79 | 310.95 | 55.60 | 269.43 |
| Selective | 73.79 | 222.71 | 50.51 | 173.17 |

**Scaled was fastest on both jobs.** More decisions were affordable
because the solver skipped expensive joins. Paired elapsed ratios
were 0.857–0.888 for A and 0.873–0.894 for B. Selective made fewer
choices than scaled and cost more on both. Grid and cutoff were
within 2.1% of chronological throughout. The largest observed
resident size for these jobs was 55.7 MB, under delayed joins on A.

Grid and cutoff reproduced every path, list and inclusive lower bound
in the chronological queues at both cuts. Chronological and selective
ended with 37,122 records on A and 16,595 on B. Those equal counts
hide four missing and four extra histories on A, two of each on B
and 19,184 changed records on common histories.

The [independent extension test](EXTENSIONS.md) checks **all 80,721
differences** across all seven policies at the two cuts in the first
repetition. No continuation to h = 1,980 distinguished the saved
ranges. Of the 59 histories present in only some later queues, 58
can satisfy the literal equations for the next 39 rows. Three can
continue 56 rows. None can reach 57. The known ship survived. These
results explain how local evidence and the eventual answer can differ.

### The wide bounded negative

O120 starts from blank at B36/S245, 4c/9, odd width 23. The first
seven runs all finished with no return through W = 120. The shared
window cache was off. Here are the [first measurements](results/scale.csv)
with eight workers and a fixed limit on private donations.

| Setting | Choices, billions | Elapsed s | CPU s | Peak MB | Peak queued prefixes |
|---|---:|---:|---:|---:|---:|
| Chronological | 42.39 | 487 | 3,814 | 333 | 415,451 |
| FIFO control | 42.39 | 598 | 3,780 | 310 | 415,451 |
| Cutoff | 42.51 | 653 | 4,001 | 307 | 415,451 |
| Grid | 42.63 | 651 | 4,021 | 314 | 415,451 |
| Scaled | 8.88 | 383 | 2,937 | 243 | 203,433 |
| Delayed | 13.41 | 381 | 2,940 | 244 | 284,994 |
| Selective | 7.41 | 352 | 2,788 | 244 | 202,748 |

**The extra work per choice matters.** Scaled used a third fewer
choices than delayed for almost the same CPU time. Selective used
4.54 billion immediate joins, 373 million delayed joins and
134 million ordinary fallbacks. Its peak queue payload fell from
95.5 MB to 36.0 MB relative to chronological.

**Pricing and waiting cost different things.** Cutoff and grid both
admitted 243,535 jobs. Cutoff priced 591 million rows and confirmed
18,878 prefixes during 7.21 million turns. Grid priced 941 million
rows and confirmed 25,825 during 19.60 million turns. Scoring alone
accounted for 133 and 174 worker-seconds respectively. The first
four settings in the table all rejected 644,780,264 trials and
retained the same 304,083 capped probes for further work.

An earlier eleven-worker pilot had no useful bound on the pending
queue. It stopped at the 4 GiB memory limit after 33,117,909
donations. The checkpoint still owned 380,665 records at depths
28 through 44. That incomplete run is excluded from the answer
and timing comparisons.

The scheduling-only control reduced the peak pending queue from
43,316 to 3,055 blocks. It also made the 28-to-44 round take 372 s
instead of 252 s. Workers could run out of work while the last
expensive block had reached its private limit. This motivated
transferring untried first-row ranges when another worker is idle.
The first-row values travel with their job, and no temporary turn
cursor can cross that handoff.

The [second series](results/relief.csv) gives the effect of handing
off those ranges. FIFO control took 485 s against 482 s for ordinary
chronological search. Cutoff fell to 550 s. Grid still took 652 s.
Both weighted passes reached 16,384 pending blocks in one burst.
A private batch can remain invisible to idle workers until a worker
finishes every expensive record in its input block. This motivated
publishing unopened neighbors with their original bounds and lists.

The [final grid run](results/forward.csv) forwarded 6,456 unopened
records. Time in the [28-to-44 round](results/rounds.csv) fell from
419 to 290 s. Wall time fell from 652 to 532 s and CPU time rose from
4,035 to 4,130 s. Dividing CPU by elapsed time gives an average of
6.19 versus 7.76 active cores. Peak pending work rose from 16,384
to 28,296 blocks. All three grid runs made exactly 42,632,452,346
choices, including the same 19,402 retries. They confirmed the
same number of prefixes and retained the same number of ordinary
caps. Publishing work earlier helped elapsed time here. It did
not reduce the amount of search.

Cutoff forwarded 6,310 records. Elapsed time fell from 550 to
507 s, CPU from 4,045 to 4,038 s and peak pending work from 16,384
to 8,001 blocks. All three cutoff runs made 42,506,128,308 choices
and confirmed 18,878 prefixes.

**What did priority buy at the same scheduling policy?** The final
FIFO control took 482.31 s and 3,851 CPU seconds. Cutoff added 5.1%
to wall time, grid 10.3%. They spent 133 and 176 worker-seconds on
pricing alone. All three had to drain their queues to certify the
same negative through W = 120. The extra confirmations from grid
did not shorten this search.

Ordinary chronological sharing took 486.24 s on the same build.
FIFO reduced donations from 7,500,206 to 81,335 and peak pending
blocks from 44,591 to 5,806. Both did exactly 42,387,883,819
choices. The reduction in elapsed time was less than 1% in this
pair. The smaller pending queue is a stronger reason to use the
control than the measured time difference.

Selective used about 27% less CPU than chronological search in all
three series.
The two settings took 369 and 482 s in the second series, with peaks
of 229 and 333 MB. Scaled took 370 s the second time. One run per
setting and build cannot resolve the small difference in wall time
between selective and scaled here. On the final build, selective
took 364 s against 486 s, with peaks of 236 and 332 MB. It spent
2,808 CPU seconds compared with 3,871. Its decision counts for all
three kinds of join were identical across builds.

**Compression in the running search.** Zstandard and plain storage
with automatic pairs made the same 42,387,883,819 choices. In the
second series the busiest cut had 415,451
prefixes at h = 28. Coding the blocks reduced its payload from
95.5 to 52.2 MB and the process peak from 333 to 258 MB. Wall time
rose from 482 to 491 s. Total CPU was 3,837 and 3,839 s respectively.
These measurements include encoding, restoring and expanding the queue.

The [final build](results/costs.md#wide-search-with-the-final-build)
allows a direct comparison of the two storage formats under both
join policies. Rows below are individual eight-worker runs.

| Join policy | Storage | Elapsed s | CPU s | Peak RSS MB | Peak block payload MB |
|---|---|---:|---:|---:|---:|
| Automatic | Plain | 486.24 | 3,870.83 | 332.16 | 95.46 |
| Automatic | Zstandard | 487.78 | 3,886.97 | 249.55 | 52.25 |
| Selective | Plain | 363.88 | 2,807.82 | 235.88 | 36.02 |
| Selective | Zstandard | 355.48 | 2,809.74 | 208.81 | 21.63 |

Combining compression and selective joins on the final build kept
all **7,405,738,091** choices, 126,449,759 rejections and 43,850 caps
of the plain selective run. The peak block payload fell from 36.02
to 21.63 MB. Peak RSS fell from 235.88 to 208.81 MB. CPU times
were 2,808 and 2,810 s. Elapsed times were 363.88 and 355.48 s.
One run per combination cannot establish that compression accelerated
selective joins. Compared with plain chronological search, the
combined setting saved 27% of CPU time and 37% of peak RSS.

### Positive, negative and cyclic controls

P422 and N421 use B36/S245 at 2c/5 odd-19. All 24 single-worker
runs of P422 returned the same 443-cell ship at W = 422. All 24
N421 runs finished without a return through W = 421. Grid admitted
25 jobs and made 331 early confirmations in **both** searches.
The [serial results](results/serial.csv) show how little this
difference in final outcome changed the cost.

| Search | Chronological s | Original solver s | Grid s | Selective s |
|---|---:|---:|---:|---:|
| P422 | 43.78 | 42.13 | 42.53 | 58.64 |
| N421 | 42.41 | 42.48 | 42.62 | 57.77 |
| E192 | 98.99 | 97.96 | 100.31 | 109.32 |
| H160 | 67.07 | 64.91 | 68.25 | 74.09 |

E192 used 3c/8 even-18 through W = 192. Automatic and scaled
joins took the same 367,579,416 choices. Delaying the join increased
this to 563,991,483 choices and the median time to 141.09 s.
H160 used asymmetric HighLife at 3c/7 with width 12 through
W = 160. Selective reduced choices from 511.34 million to 114.28
million and increased elapsed time in each paired run. The new
chronological control was also a little slower than the previous
solver on P422 and H160. The comparison with the old binary includes
all changes in the build. A small win against the new control alone
is weak evidence of a speedup.

C13 returned a ship after encountering repeated row windows. C11
and C3 reached exhaustion, corroborated by two separate literal graph
traversals. In C11 grid confirmed nine short continuations. A cycle
can satisfy a finite probe without ever completing a ship.

### Held-out searches

Both Life cases ended without a return through W = 128. The
[single-worker results](results/serial.csv) show why a smaller choice
count alone is a poor selector. On L7 (3c/7 odd-19), selective reduced
choices from 24.98 million to 5.75 million, yet median elapsed time
only moved from 3.36 to 3.32 s. On L8 (3c/8 even-18), selective
cut choices by 5% while the paired time ratio was 1.126. Delayed
joins reversed direction across these cases. Their time ratios were
0.927 and 1.573. The 3c/8 control already uses scaled immediate
joins at this width.

The product gate admitted 12 jobs for each priority pass on L7 and
199 on L8. Grid confirmed 3 and 56 prefixes. Neither search contained
a ship within the requested limit. Those confirmations measure local
survival and give no certificate of a complete return.

O19 (B36/S245, 4c/9 odd-19) exhausted the bound W = 120. Delayed
joins were fastest at 23.36 s against 31.21 s for chronological
search. Selective reduced the work to 68.28 million choices compared
with 124.31 million for delayed, yet took 25.54 s. In the held-out
cyclic positive C15, all single-worker settings returned the same
69-cell ship at W = 130. Chronological took 0.138 s and grid took
0.198 s. Each encountered four repeated row windows. The small
threshold in this control deliberately exercises priority. Decoding
all five phases shows that C13 and C15 returned the same physical
ship in different widths. The searches were held apart at the level
of configurations and share this witness.

### Eight workers

The [150 parallel searches](results/parallel.csv) used the same
limits and returned the same answers as their serial counterparts.
The [worker comparison](results/costs.md#changing-the-worker-count)
includes CPU ratios and memory. Median chronological time fell from
98.99 to 12.90 s for E192 and from 31.21 to 4.60 s for O19. Single
workers shared the machine with other runs. These ratios include
clock and scheduling effects.

P422 took 5.44 s in chronological order and 5.25 s with grid.
The scheduling-only control took 5.21 s. On held-out L7, grid
and control took 0.56 and 0.59 s against 0.62 s for chronological.
On held-out O19 the selective policy used 25.10 CPU seconds against
31.29 and took 4.30 s against 4.60. Its paired wall ratios were
0.859–0.952. On L8, selective took longer in all three pairs.

H160 exposed the cost of uneven work. Chronological, scheduling-only
and grid took 8.58, 8.60 and 12.28 s respectively. Total CPU barely
changed at 65.01, 64.98 and 66.40 s. The [round ending at h = 40](results/rounds.csv)
took median times of 4.33, 4.39 and 8.12 s, accounting for most of
the elapsed difference. The counters locate the delay but do not
identify a particular worker or prove its cause.

### Interruptions and ownership

On the 3c/8 even-16 restart at h = 26, reconstruction removed 4,102
domain values. With zero lookahead, the next cut had 9,230 records
with reconstruction and 9,270 without. At h = 42 with a 16-row
probe both controls left the same 8,862 records. Each of nine
injected stops reproduced the applicable control after a three-way
split and restart. That includes interrupting the replay itself,
stopping on the 50th confirmation with an untried sibling and
stopping immediately after a donation. The saved mix of depths
depends on thread scheduling. The final full-record comparison
is independent of that order. In the ninth test, a single input block
held 64 jobs and another worker was waiting. The stop left 196
finished records, 25 unopened records at the original depth and
101 intermediate jobs. The intermediate jobs included 64 explicit
ranges of untried first rows. Restarting all three parts without
a priority pass reproduced all 477 reference records. After converting
that mixed queue to plain, both the pre-change solver and a current
build without Zstandard independently recovered the same 477 records.
Both rejected direct use of the compressed file. The old solver
also needed `--frontier-pairs auto` on a plain file saved with
`selective`.

On A, a 30 MiB soft limit stopped a four-worker grid search with
374 pending jobs at depths 1,910–1,918 and 14,636 finished records
at depth 1,922. The original pair of 8 MiB save buffers took peak
RSS to 48,168,960 bytes in a pilot run. With 64 KiB buffers, the
final build peaked at **31,723,520 bytes**, 260 KiB over the
limit. Stop positions vary with scheduling. After
compression, partitioning and restart, all 30,632 final records,
142,730,536 committed choices and 119,520,058 probe choices agreed
with the uninterrupted grid, including its 329 capped probes.

A separate [differential test](differential.py) used 100 small
bounded cases across the four eligible speeds, three symmetry
settings and a mix of fixed and generated rules. The old solver
found four returns and 96 bounded negatives. Of these 100 cases,
63 reached the intermediate checkpoint. Each resumed with grid,
cutoff and a third traversal without priority. All 226 comparisons agreed on the
answer. Each returned pattern passed direct evolution. These
correctness checks are separate from the timed searches.

## What the switches change

| Setting | Work performed |
|---|---|
| `--frontier-storage zstd` | Code each complete queue block independently. Keep the full prefix, all owned lists and every inclusive bound recoverable. |
| `--frontier-rebuild intersect` | When activating an incoming job, force the previous p−k rows, replay necessary tests and intersect the results with the old lists. |
| `--frontier-pairs selective` | Use the existing list lengths to choose the scaled immediate join, an eligible delayed join on the earlier relation, or ordinary propagation. |
| `--frontier-pass control` | With work sharing, alternate old input and FIFO donations. Limit each batch and keep branches local while the shared queue is full. |
| `--frontier-pass cutoff` | Add an eight-row pass on high-product jobs, selecting intervals of length at least 2⁴⁴/Q. |
| `--frontier-pass grid` | Use the same scheduler, counts and turns. Select intervals containing a point of the shifted grid. |

The weighted passes require `--frontier-order chronological`. They use
[W](../representation/WEIGHTS.md) with Q = 1,024, shift
`0x9e3779b97f4` and C = 8,192. The gate is the product of the p−k
list sizes at the original depth of a round. Its default threshold
of 32,768 is an engineering choice. It is cheap to evaluate and does
not estimate the number of successful children. Tiny regression cases
use 1 to exercise routing. Scores include every eligible row at a
nontrivial visited split. A singleton inherits its interval. Rounding
leaves the unallocated tail vacant. A zero score has no proof value.

**One turn starts after the eighth row.** It pays for generation
and probe choices through the first uncapped confirmation, the
budget or exhaustion. A confirmation means a witness to the probe
horizon. A ship requires a complete return. Hitting the ordinary
8,192-choice probe cap queues the unresolved trial. Hitting the
turn limit inside a probe retries that trial during the drain, with
its full ordinary allowance. Both attempts are charged. A hit with
siblings left records the next untried choice.

The receipt stream is lexical. The second walk follows the input's
inclusive bound, skips finished prefixes and applies any stricter
temporary cursor. It cannot donate a prefix overlapping a pending
receipt. The queue never needs to store that cursor. Until commit the
original block owns the whole traversal. Interrupting it rolls back
its outputs and donations as well. The common breadth cut advances
only after all queued owners have drained. The pass can change the
order of completion, including which ship wins in a positive search.

## How to read the data

* [Cold I/O](results/cold.csv) measures real checkpoint commands.
  `save` reads the archive, normalizes the configuration and writes
  the requested format. `load` opens the resulting file with no
  expansion. Compressed blocks can remain encoded. `restore` reads
  compressed, decodes all frames and writes plain. The entire restored
  file must equal the normalized plain file byte for byte.
  `partition` and `previous` include materializing four children.
  The comparison reads every child block in order and checks exact
  bytes and multiplicity against the parent. These are local files
  with an uncontrolled OS page cache.
* [Reactivation](results/activate.csv) takes one unprobed chronological
  step on real inactive partitions. The parent files include different
  depths. Each selected part contains only blocks at its old goal.
  The E20 part includes the known ship, which must still be present
  through the new cut. Comparison uses the same part and pair mode
  without replay. `missing` and `extra` compare full paths.
  `states_missing` also checks each inclusive bound and all lists.
  Differences are allowed for short partials. Physical solutions must
  supply witnesses for all replayed equations. See the
  [reconstruction argument](../representation/REBUILD.md).
* [Recovery](results/interrupt.csv) uses a diagnostic build that
  raises SIGINT at a specified occurrence inside a real worker. It
  saves a compressed checkpoint, materializes three children, checks
  the middle child again with `--part 2` and resumes every child
  with the pass off. Comparison includes every physical row, bound
  and domain, with multiplicity. A separate one-byte memory limit
  must preserve the original input blocks.
* [Memory stop](results/spill.csv) limits a four-worker grid run on A.
  After the first owner commits, an actual RSS stop must leave both
  pending and finished work. Transcode the entire mixed queue, check
  all its bytes after restoration and split the compressed copy three
  ways. Finish each child without priority. Compare every resulting
  state against the chronological control and reconcile all committed
  counters against the uninterrupted grid. Rolled-back attempts can
  cost time without incrementing the committed choice count.
* [Active work](results/active.csv) starts from the exact late A and B
  jobs at h = 1,898, including their incoming bounds. The first cut
  takes 24 rows and probes another 40. Every variant then reloads
  the saved result and uses the same chronological step to h = 1,923
  with a 39-row probe. Both horizons are 1,962. The historical
  reference uses `--frontier-pairs 0`. The projected variant changes
  order alone. Comparisons of `missing`, `extra` and `changed` use
  the h-matched control. The first two count paths. The third counts
  common paths with a different bound or list. The known A route
  must survive both cuts. CPU and elapsed comparisons add the two
  stages before taking a median.
* [Range checks](results/ranges.csv) compare membership of physical
  continuations in every differing saved state. The [59 cases and
  control](results/resolve.csv) additionally include complete suffixes,
  local witnesses and the result of reopening each with widened lists
  in the original solver. See the [proof and controls](EXTENSIONS.md).
* [Trial totals](results/late.csv), [turns](results/turns.csv),
  [milestones](results/milestones.csv) and [concentration](results/concentration.csv)
  come from a separate **instrumented** run. Each trial records
  cumulative generation, probe work and pricing, its 24 actual rows,
  its probe cost, outcome and traversal. Each turn has entry and exit
  records. The checker merges the two lexical streams into the control
  order and compares every full path, verdict and probe cost. Every
  abandoned probe must have a matching later trial. The `full_*`
  columns for each turn count the entire eight-row family in the
  uninterrupted chronological run. `probes_to_first` counts probing
  up to and including its first confirmation or through exhaustion
  if there is none. At an equal
  choice budget, only trials finished by that budget count. Choices
  exclude pricing, which has separate row and time counters. The
  milestone columns `within` and `group_total` give the rank and
  population among confirmations sharing those first eight rows. The
  effective group count is (Σcᵢ)²/Σcᵢ² for confirmation counts cᵢ.
  Timing comparisons use the uninstrumented runs.
* [Serial](results/serial.csv), [parallel](results/parallel.csv)
  and the wide runs with [fixed batches](results/scale.csv),
  [idle workers taking ranges](results/relief.csv) and
  [the final build](results/forward.csv) start from blank.
  `off` uses chronological order and automatic pairs. `projected`
  is the normal frontier ordering. `original` uses the pre-change
  solver with the same options as `off`. The `zstd` and
  `selective-zstd` runs use compressed blocks with automatic and
  selective joins respectively. The fixed step and lookahead
  are 16 and 24 except in the small positive and cyclic controls.
  The [case definitions](search.py) fix all parameters.
  L7, L8, O19 and C15 were held out as complete searches. Related
  widths and adjacent limits share structure, so the rows are not
  independent samples of all rules. All variants within a case must
  reach the same answer. Every reported ship is independently evolved
  on the whole plane through all p phases and the final displacement.
  The [saved witnesses](results/ships) are deduplicated by file hash.
  C11 was selected by screening small 2c/5 searches for a repeated
  window and exhaustion with the cache off. Its priority passes
  each confirmed nine prefixes on short probes. The independent
  [rolling graph](../../boundary-relations/rolling_oracle.py) exhausts
  1,514,602 reachable windows in C11 and 135,394 in C3. It uses an
  ordinary scalar rule on whole rows, independent of the projected
  lists and the solver's loop check.
  An exhausted cyclic search is evidence for that instance only.
  Scheduling by itself gives no general termination proof.

### Resource accounting

The machine was an Intel Core i7-12700 running Linux x86-64. Builds
used GCC 16.2 in CMake Release mode with native CPU tuning. Each driver
runs one process at a time. The five sets of serial cases and the
two archived jobs run concurrently on seven distinct performance cores.
The partition activation runs used the eighth performance core
alongside the last two serial sets. Correctness checks on the
efficiency cores also overlapped some of those measurements.
Eight-worker measurements use one logical CPU on each of eight
performance cores. Those runs have no other timed suite alongside them.
Some wide runs overlapped builds, isolated block diagnostics and
correctness checks on the efficiency cores. Clock frequency and page cache were
uncontrolled. Repeated searches rotate the mode order.
Wall time includes startup, checkpoint I/O and shutdown. CPU
is user plus system time for all child work. A small shell forks
the solver to avoid inheriting the Python driver's high-water RSS
across exec. The solver records peak resident bytes. The launcher
cost is included. Peak queue payload excludes allocator overhead
and temporary objects. Worker nanosecond counters sum elapsed
intervals across workers and can overlap.

## Reproduce

Run from the repository root. Use Python 3.11 or later for the
archive checks. The diagnostic trial audit additionally uses NumPy.
Verifying the compact CSVs and ships needs only the Python standard
library. Add `--graphs` to recompute the two exhaustive graphs and
the 59 finite refutations with a C++20 compiler.
The live measurements here used Python 3.14 and NumPy 2.4.
Use an empty output directory for new measurements.

```sh
live=experiments/frontier/live
out=build/live-runs
python3 -B "$live/verify.py" --graphs

cmake -S . -B build/live -G Ninja -DCMAKE_BUILD_TYPE=Release -DRLIFE_ZSTD=ON
cmake --build build/live -j4
ctest --test-dir build/live --output-on-failure
exe=build/live/rlife
```

Zstandard is optional. Plain builds can run the scheduling and
selector experiments. For Make, a clean build with
`make -B -j4 ZSTD_LIBS=-lzstd` enables the codec. On a Linux machine
with just the runtime, use `ZSTD_LIBS=-l:libzstd.so.1`.
Rebuild when toggling the flag. To read a compressed restart on a
plain-only installation, first run the following with the codec build.

```sh
"$exe" llsss --load "$compressed" --frontier-storage plain \
  --frontier-until 1 --save pause --savedir build/restored
```

For timing comparisons, build commit `96413bd` with the same CMake
Release and native flags and point `original` at that binary. The
first two wide series predate forwarding unopened records. The
diagnostic flags select those earlier policies. The last wide series
repeats all three affected modes with the current build and checks
the combined cost of selective joins and compression.
The commands use the CPU numbering on the measurement machine.

```sh
original=build/original/rlife
python3 -B "$live/differential.py" "$exe" "$original"
export OMP_PROC_BIND=true OMP_PLACES=cores
cores=0,2,4,6,8,10,12,14
cmake -S . -B build/live-fixed -G Ninja -DCMAKE_BUILD_TYPE=Release \
  -DRLIFE_ZSTD=ON -DCMAKE_CXX_FLAGS=-DRLIFE_FRONTIER_FIXED_BATCH
cmake --build build/live-fixed --target rlife -j4
taskset -c "$cores" python3 -B "$live/search.py" build/live-fixed/rlife "$out/scale" \
  --workers 8 --cases O120 --modes grid control off cutoff scaled selective delayed --repeats 1
cmake -S . -B build/live-ranges -G Ninja -DCMAKE_BUILD_TYPE=Release \
  -DRLIFE_ZSTD=ON -DCMAKE_CXX_FLAGS=-DRLIFE_FRONTIER_KEEP_BLOCKS
cmake --build build/live-ranges --target rlife -j4
taskset -c "$cores" python3 -B "$live/search.py" build/live-ranges/rlife "$out/relief" \
  --workers 8 --cases O120 --modes grid control off cutoff delayed selective scaled zstd --repeats 1
taskset -c 6 python3 -B "$live/active.py" "$exe" "$out/active-a" --families A &
taskset -c 4 python3 -B "$live/active.py" "$exe" "$out/active-b" --families B &
serial_cases() {
  cpu=$1
  lane=$2
  shift 2
  taskset -c "$cpu" python3 -B "$live/search.py" "$exe" "$out/serial-$lane" \
    --original "$original" --cases "$@" \
    --modes off cutoff grid scaled delayed selective projected original
}
serial_cases 2 a P422 N421 P63 C13 C11 C3 &
serial_cases 10 b E192 &
serial_cases 14 c H160 &
serial_cases 0 d L7 L8 &
serial_cases 12 e O19 C15 &
wait
taskset -c 18 python3 -B "$live/resolve.py" "$original" "$out/resolve" --collect "$out"
taskset -c 18 python3 -B "$live/check_ranges.py" "$out" "$out/ranges"
taskset -c "$cores" python3 -B "$live/search.py" "$exe" "$out/parallel" \
  --workers 8 --modes off control cutoff grid selective \
  --cases P422 N421 E192 H160 C13 C11 L7 L8 O19 C15
taskset -c "$cores" python3 -B "$live/search.py" "$exe" "$out/forward" \
  --workers 8 --cases O120 --modes grid cutoff control off selective selective-zstd zstd --repeats 1
```

`--action resume` reuses completed commands with matching arguments
and executable digest. `--action check` rereads the raw runs. The
diagnostic builds exercise the same expansion and checkpoint code.
The range checks can use about 4 GiB to cache local rule tables.
For a smaller standalone reproduction of the 59 reopenings, omit
`--collect "$out"` from `resolve.py` to use the published suffixes.

```sh
for mode in TRIALS FAULTS
do
  cmake -S . -B "build/live-$mode" -G Ninja -DCMAKE_BUILD_TYPE=Release \
    -DRLIFE_ZSTD=ON -DCMAKE_CXX_FLAGS="-DRLIFE_FRONTIER_$mode -I$PWD/$live"
  cmake --build "build/live-$mode" --target rlife -j4
done
cmake -S . -B build/live-plain -G Ninja -DCMAKE_BUILD_TYPE=Release \
  -DRLIFE_ZSTD=OFF -DRLIFE_NATIVE=OFF
cmake --build build/live-plain --target rlife -j4
python3 -B "$live/interrupt.py" build/live-FAULTS/rlife "$out/recovery" \
  --original "$original" --portable build/live-plain/rlife
taskset -c 2 python3 -B "$live/late.py" build/live-TRIALS/rlife "$out/reference"
python3 -B "$live/ledger.py" "$out/reference"
taskset -c 16,17,18,19 python3 -B "$live/spill.py" "$exe" "$out/reference" "$out/spill" --mib 30
```

The memory check used the four efficiency cores. Adjust `--mib` on
other machines so the stop occurs after the first handoff and before
the end of the round. The script checks both conditions.

The two late jobs are reconstructible from the checked-in rows
and [small original records](../search-results/engine/late).
The following optional checks require the original local archives
identified by the [manifest](../fragments/INPUTS.sha256). The cold
and activation runs use four files from that collection.

```sh
python3 -B "$live/seeds.py" "$exe" "$out/source-check" \
  --check-source build/wave/newarm/build/pilot-a30/s1874-580103509020
python3 -B "$live/ledger.py" "$out/reference" --archive build/wave
taskset -c 2 python3 -B "$live/cold.py" "$exe" "$out/cold" \
  --original "$original" --cases E20-h1874 O25-h28 O21-h330 L27-h24
taskset -c 8 python3 -B "$live/activate.py" "$exe" "$out/activation" --pairs auto scaled selective
taskset -c 19 python3 -B "$live/check_ranges.py" "$out" "$out/reopened" --activation
python3 -B "$live/verify.py" --collect "$out" --results "$out/compact"
```
